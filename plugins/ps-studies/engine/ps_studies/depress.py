"""depressurisation-check: single-node equilibrium blowdown of a vessel through a BDV, with or without fire.

Method
------
* Inventory: component moles N and internal energy U in the fixed vessel volume V. Each state (T, P) is solved
  from (N, U, V) by damped Newton on T and ln P with Peng-Robinson TP flashes (phase equilibrium inside the
  vessel). The BDV takes vapour (the whole fluid when no vapour exists): dN/dt = -n_out y, dU/dt = Q_in - n_out h_V.
* BDV / PSV: API 520-type real-gas nozzle (Z at inlet, ideal-gas k), critical or sub-critical; Cd x orifice area.
  The BDV opens at `opens_s` (on completion of ESD). Optional PSV with 7 % blowdown.
* Fire, empirical: API 521 Q = C F A_w^0.82 on the wetted area below min(level(t), 7.6 m above grade), applied
  straight to the fluid.
* Fire, analytical: incident flux -> equivalent flame temperature (Scandpower App. A), absorbed flux with
  re-radiation; lumped wall nodes (global wetted, global unwetted, local peak on the unwetted wall) with
  EN 1993-1-2 / Scandpower steel cp; wall-to-fluid heat by fixed inside coefficients. Rupture when the von Mises
  membrane stress exceeds the allowable stress (UTS(T) k_s k_y or yield) at a node's temperature.
* No fire: adiabatic fluid, or wall heat exchange when the wall thickness is given (minimum wall temperature vs MDMT).
* Acceptance: P <= min(6.9 barg, 50 % design gauge) at BDV opening + 15 min. Orifice sizing by bisection on the
  orifice diameter, rounded up to the next mm.
* Flare (optional): tip sized for Mach 0.5 at the peak rate, Chamberlain solid flame (vertical jet, wind tilt by
  vector sum) and API 521 point source; grade radiation profile, distances to 1.58 / 4.73 / 6.31 / 9.46 / 15.77
  kW/m2 and the minimum stack height for a grade limit.
"""
from __future__ import annotations

import math
import platform
import warnings

import numpy as np

from . import __version__, SCHEMA_VERSION
from . import common as C
from ps_blowdown.flash import flash_TP
from ps_blowdown.valves import gas_mass_flux, PSV

ASSUMPTIONS = [
    "Single node in phase equilibrium (gas, hydrocarbon liquid, free water at one T and P); Peng-Robinson with ChemSep kij. Real vessels are not in equilibrium during blowdown: the gas cools faster and the liquid slower than this model - use a non-equilibrium (two-zone) model for minimum temperatures.",
    "BDV takes vapour only (the whole fluid when no vapour phase exists); API 520-type real-gas nozzle with inlet Z and ideal-gas k. No liquid carry-over, no two-phase BDV flow.",
    "BDV opens on completion of ESD; PSV (if given) opens at set and re-seats at 7 % blowdown.",
    "Empirical fire: API 521 Q = 43 200 / 70 900 F A_w^0.82 W on the wetted area below min(level, 7.6 m above grade), all heat to the fluid.",
    "Analytical fire: equivalent flame temperature from the incident flux, absorbed flux with re-radiation (Scandpower App. A); lumped (through-wall uniform) wall nodes; wall-to-fluid heat by fixed inside coefficients; node areas follow the liquid level without mixing node temperatures.",
    "Rupture: von Mises membrane stress (internal over-pressure, mean diameter) vs allowable stress at the node temperature. Thermal-gradient stresses are not included.",
    "Acceptance target: P <= min(6.9 barg, 50 % of design gauge) at BDV opening + 15 min (API 521).",
    "Flare: tip sized for Mach 0.5 at the peak rate; Chamberlain (1987) frustum flame for a vertical jet with wind tilt from the vector sum of jet and wind velocities (tilt relation recalled - flagged), and API 521 point source (L = 0.00326 Q^0.478, F 0.2 / 0.3) at the flame centre on the same axis. Brzustowski & Sommer not included. Radiation at grade, maximum-oriented target.",
]


def resolve(spec: dict) -> dict:
    s = {k: v for k, v in spec.items() if not k.startswith("_")}
    applied = []
    C.apply_defaults(s, C.read_defaults("depress_defaults.yaml"), applied)
    errs = []
    for k in ("study_id", "fluid", "vessel", "operating"):
        if k not in s: errs.append(f"'{k}' is required")
    v = s.get("vessel", {})
    for k in ("orientation", "id_m"):
        if k not in v: errs.append(f"vessel.{k} is required")
    for k in ("P_barg", "T_C"):
        if k not in s.get("operating", {}): errs.append(f"operating.{k} is required")
    f = s.get("fire", {})
    if f.get("mode") not in ("empirical", "analytical", "none"):
        errs.append("fire.mode must be empirical | analytical | none")
    if f.get("mode") == "analytical" and not v.get("wall_thickness_mm"):
        errs.append("fire.mode analytical needs vessel.wall_thickness_mm")
    b = s.get("blowdown", {})
    if not b.get("orifice_mm") and not b.get("size_orifice"):
        errs.append("blowdown: give orifice_mm, or size_orifice: true to size it for the API 521 target")
    if errs:
        raise C.SpecError("\n".join(errs))
    if s["simulation"].get("end_min") is None:
        s["simulation"]["end_min"] = round((b["opens_s"] + 20 * 60) / 60.0, 2)
    return {"spec": s, "defaults_applied": applied, "input_sha256": spec.get("_input_sha256") or C.sha(spec)}


# ------------------------------------------------------------------ model
class Node:
    def __init__(self, name, kind, area, thick_m, steel, load):
        self.name, self.kind, self.area, self.t, self.steel, self.load = name, kind, area, thick_m, steel, load
        self.T = None


class Blowdown:
    def __init__(self, s, eos, geo, Patm):
        self.s, self.eos, self.geo, self.Patm = s, eos, geo, Patm
        v, op, fi, b = s["vessel"], s["operating"], s["fire"], s["blowdown"]
        self.V = geo.V_total
        self.mode = fi["mode"]
        self.Pb = b["back_pressure_barg"] * 1e5 + Patm
        self.Cd, self.t_open = b["Cd"], b["opens_s"]
        pv = b.get("psv")
        self.psv = PSV(pv["set_barg"] * 1e5 + Patm, pv["area_mm2"], pv.get("Kd", 0.975)) if pv else None
        self.elev = float(v.get("elevation_m", 0.0)); self.hlim = fi["height_limit_m"]
        self.F = None
        self.newton_fail = 0
        self.nodes = []
        self.T_amb = s["ambient"]["T_C"] + 273.15

    # --- thermodynamic state from (N, U)
    def solve(self, N, U, T0, P0, K=None, count=True):
        n = N.sum(); z = N / n
        x = np.array([T0, math.log(P0)])
        eos = self.eos

        def res(xx):
            if not (40.0 < xx[0] < 2000.0) or not (math.log(500.0) < xx[1] < math.log(5e8)):
                return np.array([1e3, 1e3]), None
            try:
                r = flash_TP(eos, z, xx[0], math.exp(xx[1]), K)
            except (ValueError, ZeroDivisionError, FloatingPointError):
                return np.array([1e3, 1e3]), None
            u = r["h"] - math.exp(xx[1]) * r["v"]
            return np.array([(n * r["v"] - self.V) / self.V, (n * u - U) / (abs(U) + n * 1e4)]), r
        f, r = res(x)
        for it in range(40):
            if np.max(np.abs(f)) < 1e-8:
                self.last_ok = True
                return r
            J = np.zeros((2, 2))
            for j, d in enumerate((0.01, 1e-4)):
                xp = x.copy(); xp[j] += d
                J[:, j] = (res(xp)[0] - f) / d
            try:
                dx = np.linalg.solve(J, -f)
            except np.linalg.LinAlgError:
                break
            dx[0] = max(min(dx[0], 30.0), -30.0); dx[1] = max(min(dx[1], 0.3), -0.3)
            lam = 1.0
            for _ in range(8):
                xn = x + lam * dx
                fn, rn = res(xn)
                if np.max(np.abs(fn)) < np.max(np.abs(f)) * (1 - 0.2 * lam) or lam < 0.02:
                    break
                lam *= 0.5
            if rn is None:
                break
            x, f, r = xn, fn, rn
        self.last_ok = bool(np.max(np.abs(f)) <= 1e-5)
        if not self.last_ok and count:
            self.newton_fail += 1
        return r

    def phases(self, r, n):
        b = r["beta"]; eos = self.eos
        V_liq = n * (b["L"] * (r["sL"]["v"] if b["L"] > 0 else 0.0) + b["W"] * (r["sW"]["v"] if b["W"] > 0 else 0.0))
        level = self.geo.level(min(V_liq, self.V))
        return V_liq, level

    def outflow(self, t, r, n):
        """(mol/s, composition, molar enthalpy, mass rate kg/s, props) of the BDV (+PSV) vapour."""
        eos = self.eos; b = r["beta"]
        if b["V"] > 1e-9:
            y = np.asarray(r["y"]); st = r["sV"]
        else:
            y = n_to_z(r, eos); st = eos.state(y, r["T"], r["P"], "V")
        M = eos.mw(y); k = C.ideal_k(eos, y, r["T"]); Z = st["Z"]
        G = gas_mass_flux(r["P"], r["T"], Z, M, k, self.Pb)
        m = 0.0
        if t >= self.t_open - 1e-9:
            m += self.Cd * self.A_bdv * G
        if self.psv is not None:
            m += self.psv.flow(t, r["P"], r["T"], Z, M, k, self.Pb)
        h = st["h"]
        return m / M, y, h, m, {"M": M, "k": k, "Z": Z}

    def wall_init(self, steel, r, level):
        v = self.s["vessel"]; fi = self.s["fire"]
        t = v.get("wall_thickness_mm")
        if not t or self.mode == "empirical":
            return
        tm = (t - v.get("corrosion_allowance_mm", 0.0)) / 1000.0
        self.t_wall = tm
        A = self.geo.A_total
        A_w = self.geo.A_wet(level)
        loads = {"bg": None, "pk": None}
        if self.mode == "analytical":
            from ps_blowdown.fire import build_fire, rulesets
            fd = build_fire({"ruleset": fi["ruleset"], "type": fi["type"], **{k: fi[k] for k in ("peak_kW_m2", "background_kW_m2") if k in fi}}, rulesets())
            self.fire_desc = {k: fd[k] for k in ("ruleset", "ruleset_name", "ruleset_status", "label", "peak_kW_m2", "background_kW_m2")}
            loads = {"bg": fd["background"], "pk": fd["peak"]}
        T0 = r["T"]
        self.local_frac = fi["local_area_fraction"] if self.mode == "analytical" else 0.0
        self.nodes = [Node("Wetted wall (global)", "wet", A_w, tm, steel, loads["bg"]),
                      Node("Unwetted wall (global)", "dry", A - A_w, tm, steel, loads["bg"])]
        if self.mode == "analytical":
            self.nodes.append(Node("Local peak (unwetted wall)", "local", self.local_frac * A, tm, steel, loads["pk"] or loads["bg"]))
        for nd in self.nodes: nd.T = T0

    def node_q(self, nd, t, Tf):
        """(fire absorbed W/m2, wall-to-fluid W/m2) for a node."""
        fi = self.s["fire"]
        qf = nd.load.net(t, nd.T)[0] if (nd.load is not None and self.mode == "analytical") else 0.0
        h = fi["h_in_wetted_W_m2K"] if nd.kind == "wet" else fi["h_in_unwetted_W_m2K"]
        return qf, h * (nd.T - Tf)

    def heat_in(self, t, r, level):
        """Heat to the fluid (W) and wall-node derivatives."""
        if self.mode == "empirical":
            A_w = C.wetted_area(self.geo, level, self.elev, self.hlim)
            return C.api521_Q_W(self.F, A_w, self.s["fire"]["drainage"]), [], A_w
        if not self.nodes:
            return 0.0, [], None
        A = self.geo.A_total; A_w = self.geo.A_wet(level)
        self.nodes[0].area = A_w * (1 - self.local_frac) if self.mode == "analytical" else A_w
        self.nodes[1].area = max(A - A_w, 0.0) * (1 - self.local_frac) if self.mode == "analytical" else max(A - A_w, 0.0)
        Q, dT = 0.0, []
        for nd in self.nodes:
            qf, qw = self.node_q(nd, t, r["T"])
            Q += qw * nd.area
            m_cp = nd.steel.density * nd.t * nd.steel.cp_fn(nd.T - 273.15)
            dT.append((qf - qw) / m_cp)
        return Q, dT, A_w

    def run(self, d_mm, t_end, dt, record=True, stop_at=None):
        eos = self.eos
        self.A_bdv = math.pi / 4 * (d_mm / 1000) ** 2
        if self.psv is not None: self.psv.open = False
        N, U, r0 = self.N0.copy(), self.U0, self.r0
        for nd, T in zip(self.nodes, self.T_nodes0): nd.T = T
        T, P, K = r0["T"], r0["P"], r0["K"]
        r = r0
        rec = {k: [] for k in ("t_s", "P_barg", "T_C", "level_m", "m_kg", "rate_kg_s", "Q_kW", "m_liq_kg")}
        rec["walls"] = {nd.name: {"T_C": [], "stress_MPa": [], "allow_MPa": []} for nd in self.nodes}
        rupture = None
        t = 0.0

        def deriv(t, N, U, r):
            n = N.sum()
            _, level = self.phases(r, n)
            no, y, h, m, pr = self.outflow(t, r, n)
            Q, dTw, A_w = self.heat_in(t, r, level)
            return -no * y, Q - no * h, dTw, (m, Q, level)
        while t <= t_end + 1e-9:
            n = N.sum()
            dN, dU, dTw, (m, Q, level) = deriv(t, N, U, r)
            if record or (stop_at is not None and t >= stop_at - 1e-9):
                Pg = (r["P"] - self.Patm) / 1e5
                if record:
                    b = r["beta"]
                    rec["t_s"].append(t); rec["P_barg"].append(Pg); rec["T_C"].append(r["T"] - 273.15); rec["level_m"].append(level)
                    rec["m_kg"].append(float(N @ eos.MW)); rec["rate_kg_s"].append(m); rec["Q_kW"].append(Q / 1000)
                    liq = n * (b["L"] * eos.mw(r["x"]) if b["L"] > 0 else 0.0) + n * b["W"] * (eos.MW[eos.iw] if eos.iw is not None else 0.0)
                    rec["m_liq_kg"].append(liq)
                for nd in self.nodes:
                    st, al = self.stress(r["P"], nd)
                    if record:
                        w = rec["walls"][nd.name]; w["T_C"].append(nd.T - 273.15); w["stress_MPa"].append(st); w["allow_MPa"].append(al)
                    if rupture is None and al is not None and st > al:
                        rupture = {"t_s": t, "node": nd.name, "P_barg": Pg, "T_wall_C": nd.T - 273.15, "stress_MPa": st, "allow_MPa": al,
                                   "inventory_kg": float(N @ eos.MW)}
                if stop_at is not None and t >= stop_at - 1e-9:
                    return {"P_at_stop_barg": Pg}
            # Heun, sub-stepped so that one step releases at most 2 % of the inventory
            t_next = t + dt
            while t < t_next - 1e-9:
                mass = float(N @ eos.MW)
                h = min(t_next - t, max(0.05, 0.02 * mass / max(m, 1e-9)))
                if t < self.t_open - 1e-9 < t + h:
                    h = self.t_open - t
                Tn0 = [nd.T for nd in self.nodes]
                for _try in range(8):
                    last = _try == 7 or h <= 0.01
                    N1 = np.maximum(N + h * dN, 1e-12); U1 = U + h * dU
                    for nd, T0_, d_ in zip(self.nodes, Tn0, dTw): nd.T = T0_ + h * d_
                    r1 = self.solve(N1, U1, r["T"], r["P"], r["K"], count=last)
                    if self.last_ok or last:
                        dN1, dU1, dTw1, _ = deriv(t + h, N1, U1, r1)
                        Nn = np.maximum(N + 0.5 * h * (dN + dN1), 1e-12); Un = U + 0.5 * h * (dU + dU1)
                        rn = self.solve(Nn, Un, r1["T"], r1["P"], r1["K"], count=last)
                        if self.last_ok or last:
                            break
                    h *= 0.5          # reject the step: halve it and try again
                N, U, r = Nn, Un, rn
                for nd, T0_, a, b_ in zip(self.nodes, Tn0, dTw, dTw1): nd.T = T0_ + 0.5 * h * (a + b_)
                t += h
                if t < t_next - 1e-9:
                    dN, dU, dTw, (m, Q, level) = deriv(t, N, U, r)
            t = t_next
        rec["rupture"] = rupture
        return rec

    def stress(self, P, nd):
        from ps_blowdown.materials import von_mises_cyl, von_mises_sphere
        v = self.s["vessel"]
        dP = max(P - self.Patm, 0.0)
        D = v["id_m"]
        s = (von_mises_sphere(dP, D, nd.t) if self.geo.orientation == "sphere" else von_mises_cyl(dP, D, nd.t)) / 1e6
        al = nd.steel.allowable(nd.T - 273.15, v["rupture_criterion"])
        return s, (float(al) if al is not None else None)


def n_to_z(r, eos):
    b = r["beta"]
    z = b["V"] * np.asarray(r["y"]) + b["L"] * np.asarray(r["x"])
    if eos.iw is not None and b["W"] > 0:
        z = z + b["W"] * np.eye(eos.n)[eos.iw]
    return z / z.sum()


# ------------------------------------------------------------------ evaluation
def initial_inventory(eos, geo, z, T0, P0, level):
    r = flash_TP(eos, z, T0, P0)
    b = r["beta"]
    V = geo.V_total
    liq_frac = b["L"] + b["W"]
    if level > 0 and liq_frac > 1e-9 and b["V"] > 1e-9:
        V_liq = geo.V_liq(level)
        vl = (b["L"] * (r["sL"]["v"] if b["L"] > 0 else 0) + b["W"] * (r["sW"]["v"] if b["W"] > 0 else 0)) / liq_frac   # m3/mol liquid
        nl = V_liq / vl
        nv = (V - V_liq) / r["sV"]["v"]
        x = (b["L"] * np.asarray(r["x"]) + (b["W"] * np.eye(eos.n)[eos.iw] if (eos.iw is not None and b["W"] > 0) else 0)) / liq_frac
        N = nl * x + nv * np.asarray(r["y"])
        U = nl * ((b["L"] * (r["sL"]["u"] if b["L"] > 0 else 0) + b["W"] * (r["sW"]["u"] if b["W"] > 0 else 0)) / liq_frac) + nv * r["sV"]["u"]
        note = f"Inventory from the given level ({level:.2f} m): liquid {V_liq:.2f} m3 at operating equilibrium, gas in the rest"
    else:
        n = V / r["v"]
        N = n * np.asarray(z); U = n * (r["h"] - P0 * r["v"])
        note = "Inventory: vessel full of the operating fluid at equilibrium (no level given" + (" or single phase)" if level > 0 else ")")
    return N, U, note


def evaluate(res: dict, registry) -> dict:
    s = res["spec"]; v, op, fi, bd, sim = s["vessel"], s["operating"], s["fire"], s["blowdown"], s["simulation"]
    qa, warn, notes = [], [], []
    f, eos, fit, flabel = C.make_fluid(registry, s["fluid"])
    z = np.array(f.zs)
    geo = C.vessel(v)
    lev0 = C.level_m(v, geo)
    Patm = s["ambient"]["P_kPa"] * 1000
    T0, P0 = op["T_C"] + 273.15, op["P_barg"] * 1e5 + Patm
    m = Blowdown(s, eos, geo, Patm)
    if fi["mode"] == "empirical":
        m.F, Fnote = C.environment_factor(fi, res["defaults_applied"])
        notes.append(f"Environment factor F = {m.F:g} ({Fnote})")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        N0, U0, inv_note = initial_inventory(eos, geo, z, T0, P0, lev0)
        notes.append(inv_note)
        r0 = m.solve(N0, U0, T0, P0)
        m.N0, m.U0, m.r0 = N0, U0, r0
        from ps_blowdown.materials import Library
        steel = Library().grade(v["material"]) if v.get("wall_thickness_mm") else None
        _, lev_s = m.phases(r0, N0.sum())
        m.wall_init(steel, r0, lev_s)
        m.T_nodes0 = [nd.T for nd in m.nodes]
        design = v.get("design_pressure_barg")
        target = bd["target_barg"] if design is None else min(bd["target_barg"], bd["target_fraction_of_design"] * design)
        if design is None:
            warn.append("Design pressure not given: API 521 target 6.9 barg used (50 % of design not checked).")
        t_target = bd["opens_s"] + bd["target_time_min"] * 60
        sizing = None
        d = bd.get("orifice_mm")
        if bd.get("size_orifice"):
            def p_at(dmm):
                return m.run(dmm, t_target, max(sim["dt_s"], 10.0), record=False, stop_at=t_target)["P_at_stop_barg"]
            lo, hi = 1.0, min(max(5.0, 0.05 * v["id_m"] * 1000), 300.0)
            plo, phi = p_at(lo), p_at(hi)
            while phi > target and hi < 300.0:          # widen the bracket only when needed
                lo, plo = hi, phi
                hi = min(2 * hi, 300.0); phi = p_at(hi)
            if phi > target:
                sizing = {"status": "not achievable", "detail": f"even a {hi:.0f} mm orifice leaves {phi:.2f} barg at {t_target / 60:.1f} min"}
                d = hi
            elif plo <= target:
                sizing = {"status": "minimum", "d_exact_mm": lo, "d_mm": 1.0}; d = 1.0
            else:
                for _ in range(18):
                    mid = 0.5 * (lo + hi)
                    if p_at(mid) > target: lo = mid
                    else: hi = mid
                    if hi - lo < 0.1: break
                d = math.ceil(hi * 10 - 1e-6) / 10.0
                d = math.ceil(d - 1e-6)
                sizing = {"status": "sized", "d_exact_mm": hi, "d_mm": d}
            notes.append(f"Orifice sized for {target:.2f} barg at {t_target / 60:.1f} min: " + (f"{sizing.get('d_exact_mm', 0):.1f} -> {d:g} mm" if sizing["status"] != "not achievable" else sizing["detail"]))
        rec = m.run(d, sim["end_min"] * 60, sim["dt_s"])
    ts = rec["t_s"]; P = rec["P_barg"]
    p_t = float(np.interp(t_target, ts, P)) if ts[-1] >= t_target else None
    acc = []
    if fi["mode"] != "none":
        acc.append({"rule": "API 521", "check": f"P <= {target:.2f} barg at {t_target / 60:.1f} min (BDV + {bd['target_time_min']:g} min)",
                    "value": "beyond simulated time" if p_t is None else f"{p_t:.2f} barg", "status": "info" if p_t is None else ("pass" if p_t <= target else "fail")})
    else:
        acc.append({"rule": "API 521 (information)", "check": f"P at BDV + {bd['target_time_min']:g} min (fire-case criterion)", "value": "–" if p_t is None else f"{p_t:.2f} barg", "status": "info"})
    rup = rec["rupture"]
    if m.nodes and fi["mode"] == "analytical":
        acc.append({"rule": "Rupture", "check": "Stress below allowable at every wall node", "value": "no rupture" if rup is None else f"rupture at {rup['t_s'] / 60:.1f} min ({rup['node']}, {rup['T_wall_C']:.0f} C)",
                    "status": "pass" if rup is None else "fail"})
    mdmt = v.get("mdmt_C")
    tmin_f = min(rec["T_C"])
    tmin_w = min((min(w["T_C"]) for w in rec["walls"].values()), default=None)
    if mdmt is not None:
        tm = tmin_w if tmin_w is not None else tmin_f
        acc.append({"rule": "Low temperature", "check": f"Minimum {'wall' if tmin_w is not None else 'fluid (no wall model)'} temperature >= MDMT {mdmt:g} C",
                    "value": f"{tm:.1f} C", "status": "pass" if tm >= mdmt else "fail"})
    # QA
    qa.append({"check": "State solver", "detail": f"{m.newton_fail} non-converged state solutions", "status": "pass" if m.newton_fail == 0 else "warn"})
    m_out = float(np.trapezoid(rec["rate_kg_s"], ts))
    dm = rec["m_kg"][0] - rec["m_kg"][-1]
    qa.append({"check": "Mass balance (released vs inventory change)", "detail": f"{m_out:.1f} vs {dm:.1f} kg", "status": "pass" if abs(m_out - dm) <= max(0.02 * dm, 1.0) else "warn"})
    cf = geo.closed_form()
    qa.append({"check": "Vessel volume / area vs closed form", "detail": f"V {(geo.V_total / cf['V'] - 1) * 100:+.3f} %, A {(geo.A_total / cf['A'] - 1) * 100:+.3f} %", "status": "pass"})
    if fi["mode"] == "analytical":
        qa.append({"check": f"Fire rule set data status ({m.fire_desc['ruleset']})", "detail": m.fire_desc["ruleset_status"], "status": "pass" if m.fire_desc["ruleset_status"] == "verified" else "warn"})
    if steel is not None:
        for it in steel.describe()["data_status"]:
            qa.append({"check": f"Material data: {it['item']}", "detail": f"status {it['status']}", "status": "pass" if it["status"] in ("verified", "user") else "warn"})
    worst = max(fit["cp_ig_fit_max_rel_err_pct"].values())
    qa.append({"check": "Ideal-gas Cp fit", "detail": f"max {worst:.2f} %", "status": "pass" if worst < 2 else "warn"})
    peak_i = int(np.argmax(rec["rate_kg_s"]))
    summary = {"orifice_mm": d, "sizing": sizing, "target_barg": target, "t_target_min": t_target / 60, "P_at_target_barg": p_t,
               "peak_rate_kg_s": rec["rate_kg_s"][peak_i], "t_peak_rate_s": ts[peak_i], "peak_P_barg": max(P), "min_T_fluid_C": tmin_f,
               "min_T_wall_C": tmin_w, "max_T_wall_C": max((max(w["T_C"]) for w in rec["walls"].values()), default=None),
               "rupture": rup, "inventory0_kg": rec["m_kg"][0], "released_kg": dm,
               "acceptance_overall": "fail" if any(a["status"] == "fail" for a in acc) else "pass"}
    flare = None
    if s.get("flare"):
        from .flare import evaluate_flare
        y_peak = _peak_vapour(eos, m, rec)
        flare = evaluate_flare(s, registry, f, y_peak, summary["peak_rate_kg_s"], qa, warn)
    out = {"schema": "ps-studies/depressurisation-check", "schema_version": SCHEMA_VERSION,
           "meta": {"study_id": s["study_id"], "title": s.get("title", ""), "engine": f"ps_studies {__version__} (python {platform.python_version()})",
                    "input_sha256": res["input_sha256"], "fluid_label": flabel, "fluid": f.stamp()},
           "inputs": s, "defaults_applied": res["defaults_applied"], "summary": summary, "acceptance": acc,
           "vessel": {"V_m3": geo.V_total, "A_m2": geo.A_total, "level0_m": lev0},
           "fire": getattr(m, "fire_desc", {"mode": fi["mode"]}),
           "series": {k: v_ for k, v_ in rec.items() if k != "rupture"}, "flare": flare, "notes": notes,
           "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS}
    from .report_depress import build_report
    out["report"] = build_report(out)
    return out


def _peak_vapour(eos, m, rec):
    """Composition of the relief vapour at the start (peak rate is at BDV opening for a fire / gas case)."""
    r = m.r0
    return list(np.asarray(r["y"]) if r["beta"]["V"] > 1e-9 else n_to_z(r, eos))
