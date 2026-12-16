"""psv-fire-case: API 521 fire relief load and API 520 / 526 PSV sizing for a vessel exposed to a pool fire.

Method
------
* Wetted area: vessel wall below min(liquid level, 7.6 m above grade) by numerical integration of the head and
  shell geometry (spheres: up to the equator or 7.6 m, whichever is greater).
* Heat input: Q = 43 200 F A_w^0.82 W (adequate drainage and fire fighting) or 70 900 F A_w^0.82 W (otherwise);
  F = 1 bare, user value, or the API 521 insulation equation.
* Relieving pressure P1 = set + accumulation (21 % of MAWP) + atmospheric.
* Relief load (vessel with liquid):
  - liquid with a bubble point at P1: differential (batch) vaporisation of the vessel liquid at P1 - heat added in
    steps, the vapour formed removed each step; latent heat = heat added / vapour mass; W = Q / latent (latent not
    below 115 kJ/kg). The step with the largest required orifice area governs.
  - no bubble point at P1 (supercritical / above the cricondenbar): pseudo latent heat for a fixed-volume vessel
    relieving at constant P1, W = Q (d ln v / d h)_P, scanned along the heating path from the isochoric relief
    temperature; the largest required area governs. These states are flagged.
* Gas-filled vessel (no liquid): API 521 unwetted-wall equation W = 0.2772 sqrt(M P1) A' (T_w - T1)^1.25 / T1^1.1506
  (lb/h, psia, ft2, R), T1 = T_n P1 / P_n (ideal gas), T_w = 593 C default.
* Orifice: API 520 critical / sub-critical gas equations (Kd 0.975, ideal k default), API 526 letter; HEM
  direct-integration nozzle flux on the relief isentrope as a cross-check; back-pressure checks.
Thermodynamics: Peng-Robinson (ChemSep kij) - fast numpy EOS (ps_blowdown); HEM cross-check with the
ps_core thermo flashes.
"""
from __future__ import annotations

import math
import platform
import warnings

import numpy as np

from . import __version__, SCHEMA_VERSION
from . import common as C
from ps_blowdown.flash import flash_TP

ASSUMPTIONS = [
    "API 521 pool-fire heat input to the wetted surface; the wetted area counts wall up to the liquid level but not above 7.6 m above grade (spheres: equator or 7.6 m, whichever is greater). Jet-fire loads are not covered by this method (use depressurisation-check with the analytical fire).",
    "Relieving pressure = set pressure + 21 % of MAWP accumulation + atmospheric pressure.",
    "Multicomponent liquid: differential vaporisation at the relieving pressure, vapour removed as it forms; the step with the largest required orifice area governs. Latent heat not taken below 115 kJ/kg.",
    "No bubble point at the relieving pressure (supercritical / above the cricondenbar): the pseudo latent heat W = Q (d ln v / d h)_P of a fixed-volume vessel relieving at constant pressure is used and the result is flagged.",
    "Gas-filled vessel: API 521 unwetted-wall equation, ideal-gas relief temperature T1 = T_n P1 / P_n, wall temperature 593 C unless given.",
    "Orifice area: API 520 Part I gas / vapour equations with the effective coefficient of discharge 0.975 and API 526 effective areas. Two-phase relief (DIERS / omega), inlet pressure loss (3 % rule) and outlet piping hydraulics are not covered.",
    "Thermodynamics: Peng-Robinson with ChemSep binary interaction parameters (registry components).",
]


def resolve(spec: dict) -> dict:
    s = {k: v for k, v in spec.items() if not k.startswith("_")}
    applied = []
    C.apply_defaults(s, C.read_defaults("psv_defaults.yaml"), applied)
    errs = []
    for path in ("study_id", "fluid", "vessel", "operating"):
        if path not in s: errs.append(f"'{path}' is required")
    v = s.get("vessel", {})
    for k in ("orientation", "id_m", "mawp_barg"):
        if k not in v: errs.append(f"vessel.{k} is required")
    op = s.get("operating", {})
    for k in ("P_barg", "T_C"):
        if k not in op: errs.append(f"operating.{k} is required")
    if s.get("fire", {}).get("drainage") not in ("adequate", "inadequate"):
        errs.append("fire.drainage must be adequate | inadequate")
    if errs:
        raise C.SpecError("\n".join(errs))
    s.setdefault("relief", {}).setdefault("set_barg", None)
    if s["relief"]["set_barg"] is None:
        s["relief"]["set_barg"] = v["mawp_barg"]
        applied.append({"field": "relief.set_barg", "value": v["mawp_barg"], "source": "PSV set at MAWP"})
    return {"spec": s, "defaults_applied": applied, "input_sha256": spec.get("_input_sha256") or C.sha(spec)}


# ------------------------------------------------------------------ thermodynamic paths
def _two_phase(r) -> bool:
    b = r["beta"]
    return b["V"] > 1e-9 and (b["L"] + b["W"]) > 1e-9


def bubble_T(eos, x, P, T_lo=120.0, T_hi=900.0):
    """Bubble temperature of composition x at P, or None when no vapour-liquid split exists at P."""
    Ts = np.arange(T_lo, T_hi, 4.0)
    prev, Tb = None, None
    K = None
    for T in Ts:
        r = flash_TP(eos, x, float(T), P, K); K = r["K"]
        if _two_phase(r):
            Tb = float(T); break
        prev = float(T)
    if Tb is None:
        return None
    lo, hi = (prev if prev is not None else T_lo), Tb
    for _ in range(40):
        m = 0.5 * (lo + hi)
        if _two_phase(flash_TP(eos, x, m, P)): hi = m
        else: lo = m
    return 0.5 * (lo + hi)


def differential_vaporisation(eos, x0, P1, Tb, max_frac=0.9, target_step=0.02, T_cap=1100.0):
    """Batch vaporisation of 1 mol of liquid x0 at P1 starting at its bubble point. Returns step rows."""
    n, x, T = 1.0, np.asarray(x0, float) / np.sum(x0), Tb
    r0 = flash_TP(eos, x, T, P1)
    h_now = r0["h"]
    rows, dT, K = [], 1.0, r0["K"]
    while (1.0 - n) < max_frac and T < T_cap:
        T1 = T + dT
        r = flash_TP(eos, x, T1, P1, K); K = r["K"]
        bV = r["beta"]["V"]
        if bV <= 1e-9:
            T = T1; h_now = r["h"]; dT *= 2; continue
        if bV > 3 * target_step and dT > 0.02:
            dT *= 0.5; continue
        y = np.asarray(r["y"])
        MWv = eos.mw(y)
        dH = n * (r["h"] - h_now)                         # J for the n mol in the vessel
        mv = n * bV * MWv                                 # kg vapour formed
        latent = dH / mv
        sV = r.get("sV") or eos.state(y, T1, P1, "V")
        rows.append({"T_K": T1, "vaporised_frac": 1.0 - n * (1 - bV), "latent_J_kg": latent, "y": y.tolist(),
                     "MW": MWv * 1000, "Z": sV["Z"], "k_ideal": C.ideal_k(eos, y, T1),
                     "liquid_frac_remaining": n * (1 - bV)})
        # remove vapour; remaining liquid (HC liquid + free water)
        liq = r["beta"]["L"] * np.asarray(r["x"]) + (np.eye(eos.n)[eos.iw] * r["beta"]["W"] if (eos.iw is not None and r["beta"]["W"] > 0) else 0.0)
        nl = r["beta"]["L"] + r["beta"]["W"]
        if nl <= 1e-12: break
        x = liq / nl
        n *= nl
        T = T1
        rl = flash_TP(eos, x, T, P1)
        h_now = rl["h"]
        if bV < 0.5 * target_step: dT *= 1.5
    return rows


def isochoric_T(eos, z, v_target, P, T_guess):
    """T at which composition z occupies molar volume v_target at P (single-phase or equilibrium)."""
    lo, hi = 80.0, 1500.0
    for _ in range(80):
        m = 0.5 * (lo + hi)
        v = flash_TP(eos, z, m, P)["v"]
        if v > v_target: hi = m
        else: lo = m
    return 0.5 * (lo + hi)


def pseudo_latent(eos, z, P1, T_start, T_end, dT=2.0):
    """Scan W/Q = (d ln v / d h)_P along constant-P heating; rows with relief-state properties."""
    rows = []
    MW = eos.mw(z)
    T = T_start
    while T <= T_end:
        ra, rb = flash_TP(eos, z, T - 0.25, P1), flash_TP(eos, z, T + 0.25, P1)
        dlnv = math.log(rb["v"] / ra["v"]); dh = (rb["h"] - ra["h"]) / MW       # J/kg
        if dh > 0 and dlnv > 0:
            r = flash_TP(eos, z, T, P1)
            st = eos.state(z, T, P1, "V")
            rows.append({"T_K": T, "latent_J_kg": dh / dlnv, "MW": MW * 1000, "Z": st["Z"], "k_ideal": C.ideal_k(eos, z, T),
                         "two_phase": _two_phase(r), "y": list(z)})
        T += dT
    return rows


# ------------------------------------------------------------------ evaluation
def evaluate(res: dict, registry) -> dict:
    s = res["spec"]; v, op, fi, rl = s["vessel"], s["operating"], s["fire"], s["relief"]
    qa, warn = [], []
    f, eos, fit, flabel = C.make_fluid(registry, s["fluid"])
    z = np.array(f.zs)
    geo = C.vessel(v)
    lev = C.level_m(v, geo)
    elev = float(v.get("elevation_m", 0.0))
    hlim = C.fire_height_limit(geo, elev, fi["height_limit_m"])
    A_w = C.wetted_area(geo, lev, elev, fi["height_limit_m"])
    A_exposed = geo.A_wet(hlim)
    F, Fnote = C.environment_factor(fi, res["defaults_applied"])
    Q = C.api521_Q_W(F, A_w, fi["drainage"])
    Patm = s["ambient"]["P_kPa"] * 1000.0
    P_op = op["P_barg"] * 1e5 + Patm; T_op = op["T_C"] + 273.15
    P1 = (rl["set_barg"] + rl["overpressure_pct"] / 100.0 * v["mawp_barg"]) * 1e5 + Patm
    P2 = (rl["superimposed_back_pressure_barg"] + rl["built_up_back_pressure_barg"]) * 1e5 + Patm
    Kc = 0.9 if rl["rupture_disk"] else 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rop = flash_TP(eos, z, T_op, P_op)
    b = rop["beta"]
    basis, rows, govern, notes = None, [], None, []
    if lev > 0:
        if (b["L"] + b["W"]) > 1e-9:
            liq = b["L"] * np.asarray(rop["x"]) + (np.eye(eos.n)[eos.iw] * b["W"] if (eos.iw is not None and b["W"] > 0) else 0.0)
            x0 = liq / (b["L"] + b["W"]); src = "liquid phase at operating conditions"
        else:
            x0 = z.copy(); src = "whole fluid (no liquid phase at operating conditions although a level was given)"
            warn.append("A liquid level was given but the fluid is single-phase at operating conditions: the whole fluid composition is used as the vessel liquid.")
        Tb = bubble_T(eos, x0, P1)
        if Tb is not None:
            basis = "differential_vaporisation"
            rows = differential_vaporisation(eos, x0, P1, Tb, rl["max_vaporised_fraction"])
            notes.append(f"Relief fluid: {src}; bubble point at P1 {Tb - 273.15:.1f} C")
            if not rows:
                raise C.SpecError("Differential vaporisation produced no vapour - check the fluid and pressure")
        else:
            basis = "pseudo_latent"
            v_op = rop["v"] if (b["L"] + b["W"]) <= 1e-9 else flash_TP(eos, x0, T_op, P_op)["v"]
            Ts = isochoric_T(eos, x0, v_op, P1, T_op)
            T_end = max(Ts + 300.0, 0.0)
            rows = pseudo_latent(eos, x0, P1, Ts, min(T_end, fi["Tw_C"] + 273.15))
            notes.append(f"Relief fluid: {src}; no vapour-liquid split at P1 ({P1 / 1e5:.2f} bara) - supercritical relief, pseudo latent heat from T = {Ts - 273.15:.1f} C (isochoric heating from operating conditions)")
            warn.append("Relieving pressure is above the fluid's cricondenbar / near critical: supercritical (pseudo latent heat) relief. Confirm with a dynamic or process-simulator calculation.")
            if not rows:
                raise C.SpecError("Pseudo latent-heat scan found no expanding states - check inputs")
        res_rows = []
        for r in rows:
            lat = r["latent_J_kg"]
            lat_used = max(lat, rl["min_latent_kJ_kg"] * 1000.0)
            W = Q / lat_used * 3600.0
            k = r["k_ideal"]
            if rl["k_basis"] == "real":
                k = _real_k(f, r, P1) or k
            a = C.api520_area_mm2(W, P1 / 1000, P2 / 1000, r["T_K"], r["Z"], r["MW"], k, rl["Kd"], 1.0, Kc)
            res_rows.append(dict(r, latent_used_J_kg=lat_used, W_kg_h=W, k=k, A_mm2=a["A_mm2"], flow=a["flow"], min_latent_applied=lat < lat_used))
        govern = max(res_rows, key=lambda r: r["A_mm2"])
        rows = res_rows
    else:
        basis = "gas_filled_unwetted"
        if A_exposed <= 0:
            raise C.SpecError("No exposed wall below the fire height limit")
        y = z
        T1 = T_op * P1 / P_op
        MW = eos.mw(y) * 1000
        Tw = fi["Tw_C"] + 273.15
        if Tw <= T1:
            raise C.SpecError(f"Relief temperature {T1 - 273.15:.0f} C is above the wall temperature {fi['Tw_C']} C - the unwetted-wall equation does not apply")
        A_ft2 = A_exposed * 10.7639
        P1_psia = P1 / 6894.757
        T1_R, Tw_R = T1 * 1.8, Tw * 1.8
        W = 0.2772 * math.sqrt(MW * P1_psia) * A_ft2 * (Tw_R - T1_R) ** 1.25 / T1_R ** 1.1506 * 0.45359237     # kg/h
        st = eos.state(y, T1, P1, "V")
        k = C.ideal_k(eos, y, T1)
        a = C.api520_area_mm2(W, P1 / 1000, P2 / 1000, T1, st["Z"], MW, k, rl["Kd"], 1.0, Kc)
        govern = {"T_K": T1, "MW": MW, "Z": st["Z"], "k": k, "W_kg_h": W, "A_mm2": a["A_mm2"], "flow": a["flow"], "y": list(y)}
        rows = [govern]
        notes.append(f"Gas-filled: exposed area A' = {A_exposed:.2f} m2 (below the fire height limit), T1 = {T1 - 273.15:.1f} C, wall {fi['Tw_C']:g} C")
        Q = None
    sel = C.api526_select(govern["A_mm2"])
    # HEM cross-check on the governing relief state
    hem = None
    if rl["hem_check"]:
        hem = _hem_check(registry, f, govern, P1, P2, rl["Kd"] * Kc)
    # back pressure checks
    set_g = rl["set_barg"]
    bp_total = rl["superimposed_back_pressure_barg"] + rl["built_up_back_pressure_barg"]
    allow = rl["overpressure_pct"] / 100.0 * set_g
    if rl["valve_type"] == "conventional":
        qa.append({"check": "Back pressure, conventional valve", "detail": f"superimposed + built-up {bp_total:.2f} barg vs allowable overpressure {allow:.2f} barg (fire case)",
                   "status": "pass" if bp_total <= allow else "fail"})
    else:
        qa.append({"check": "Back pressure, balanced valve", "detail": f"{bp_total:.2f} barg = {bp_total / max(set_g, 1e-9) * 100:.0f} % of set; Kb = 1.0 used - apply the manufacturer's Kb curve above ~30 %",
                   "status": "pass" if bp_total <= 0.3 * set_g else "warn"})
    qa.append({"check": "Back pressure entered", "detail": "built-up back pressure is not computed; confirm with outlet hydraulics", "status": "info"})
    cf = geo.closed_form()
    qa.append({"check": "Vessel volume / area vs closed form", "detail": f"V {(geo.V_total / cf['V'] - 1) * 100:+.3f} %, A {(geo.A_total / cf['A'] - 1) * 100:+.3f} %",
               "status": "pass" if abs(geo.V_total / cf['V'] - 1) < 5e-3 and abs(geo.A_total / cf['A'] - 1) < 1e-2 else "warn"})
    if basis != "gas_filled_unwetted" and any(r.get("min_latent_applied") for r in rows):
        qa.append({"check": "Minimum latent heat", "detail": "115 kJ/kg minimum applied on some steps (near-critical)", "status": "warn"})
    if basis == "pseudo_latent":
        qa.append({"check": "Relief regime", "detail": "supercritical / near-critical (pseudo latent heat)", "status": "warn"})
    if hem and hem.get("A_mm2"):
        d = hem["A_mm2"] / govern["A_mm2"] - 1
        qa.append({"check": "HEM nozzle cross-check", "detail": f"HEM area {hem['A_mm2']:.1f} mm2 vs API 520 {govern['A_mm2']:.1f} mm2 ({d * 100:+.1f} %)",
                   "status": "pass" if abs(d) < 0.15 else "warn"})
    worst = max(fit["cp_ig_fit_max_rel_err_pct"].values())
    qa.append({"check": "Ideal-gas Cp fit", "detail": f"max {worst:.2f} %", "status": "pass" if worst < 2 else "warn"})
    if fi["drainage"] != "adequate":
        notes.append("Inadequate drainage / no prompt fire fighting: 70 900 F A^0.82 used")
    if hlim < lev:
        notes.append(f"Liquid level {lev:.2f} m is above the fire height limit ({hlim:.2f} m above the vessel bottom): wetted area limited")

    summary = {"basis": basis, "A_wetted_m2": A_w, "A_exposed_m2": A_exposed, "F": F, "Q_MW": (Q or 0) / 1e6 if Q else None,
               "P1_bara": P1 / 1e5, "P2_bara": P2 / 1e5, "W_kg_h": govern["W_kg_h"], "latent_kJ_kg": (govern.get("latent_used_J_kg") or 0) / 1000 or None,
               "T_relief_C": govern["T_K"] - 273.15, "MW": govern["MW"], "Z": govern["Z"], "k": govern["k"],
               "A_required_mm2": govern["A_mm2"], "flow": govern["flow"], "orifice": sel, "hem": hem}
    out = {"schema": "ps-studies/psv-fire-case", "schema_version": SCHEMA_VERSION,
           "meta": {"study_id": s["study_id"], "title": s.get("title", ""), "engine": f"ps_studies {__version__} (python {platform.python_version()})",
                    "input_sha256": res["input_sha256"], "fluid_label": flabel, "fluid": f.stamp()},
           "inputs": s, "defaults_applied": res["defaults_applied"], "summary": summary,
           "vessel": {"V_m3": geo.V_total, "A_m2": geo.A_total, "level_m": lev, "height_m": geo.H, "fire_height_limit_m": hlim, "F_note": Fnote},
           "operating_flash": {"V": float(b["V"]), "L": float(b["L"]), "W": float(b["W"])},
           "steps": [{k_: v_ for k_, v_ in r.items() if k_ != "y"} for r in rows], "notes": notes,
           "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS}
    from .report_psv import build_report
    out["report"] = build_report(out)
    return out


def _real_k(f, r, P1):
    try:
        from ps_core.fluid import Fluid
        g = Fluid(f.registry, {i: y for i, y in zip(f.ids, r["y"]) if y > 1e-12})
        ph = g.flash_TP(r["T_K"], P1).phase("gas")
        return ph.isentropic_exponent if ph else None
    except Exception:
        return None


def _hem_check(registry, f, gov, P1, P2, Kd):
    """HEM nozzle flux by direct integration along the isentrope of the relief vapour from (T_relief, P1)."""
    try:
        from ps_core.fluid import Fluid
        from ps_source.path import Isentrope
        g = Fluid(registry, {i: y for i, y in zip(f.ids, gov["y"]) if y > 1e-12})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            path = Isentrope(g, gov["T_K"], P1, max(P2, C.P_ATM) * 0.999 if P2 < P1 * 0.999 else C.P_ATM, n=60)
            G, Pt, ch = path._hem_direct(P1, P2)
        A = gov["W_kg_h"] / 3600.0 / (Kd * G) * 1e6
        return {"G_kg_m2_s": G, "P_throat_bara": Pt / 1e5, "choked": ch, "A_mm2": A}
    except Exception as e:  # noqa: BLE001
        return {"error": str(e)[:200]}
