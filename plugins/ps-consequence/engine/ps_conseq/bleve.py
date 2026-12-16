"""BLEVE / fireball (skill 'bleve-fireball'): CCPS fireball, burst overpressure and fragment-range screening.

Vessel contents from a fluid file stream / composition at the burst pressure and temperature, vessel volume and liquid fill.
Fireball (CCPS Guidelines for VCE, pressure vessel burst, BLEVE and flash fire hazards):
    D = 5.8 M^(1/3);  t = 0.45 M^(1/3) (M < 30 000 kg),  2.6 M^(1/6) (M >= 30 000 kg);  centre height H = 0.75 D
    F_s = 0.27 P^0.32 (P burst pressure, MPa; Roberts);  SEP = F_s M LHV / (pi D^2 t)
    flux at a ground receptor at horizontal distance x: q = SEP F tau,  F = (D/2)^2 / L^2 (sphere, target facing the centre),
    L = sqrt(H^2 + x^2), tau = min(1, 2.02 (P_w (L - D/2))^-0.09);  dose = q^(4/3) t; TNO and Eisenberg probits.
Burst overpressure: expansion energy E = m (u1 - u2), isentropic expansion of the vessel contents to 1 atm (PR EOS);
    hemispherical surface burst = free-air TNT charge 2 E / 4.68 MJ/kg; Kinney & Graham overpressure and duration;
    Brode energy of the vapour space (P - P0) V_v / (gamma - 1) reported as a cross-check.
Fragments (screening): initial velocity u = sqrt(2 f E / M_vessel) (f = fraction of E to fragments, default 0.2);
    maximum range without drag u^2 / g (upper bound).
"""
from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import numpy as np
import yaml
from jsonschema import Draft202012Validator

import ps_conseq
from ps_core.fluid import Fluid, P_ATM
from . import radiation as rad
from .common import G, apply_defaults, environment, read_json, sha, qa_section, inputs_section, assumptions_section, tau, level_lines, SERIES
from .firecharts import profile_chart, pct
from .vce import kinney_graham, E_TNT

HERE = Path(__file__).resolve().parents[2]
DEFAULTS = yaml.safe_load((HERE / "data" / "bleve_defaults.yaml").read_text(encoding="utf-8"))
_n = {"type": "number"}
SCHEMA = {"type": "object", "additionalProperties": False, "required": ["bleve_id", "vessel"], "properties": {
    "bleve_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"}, "title": {"type": "string"},
    "vessel": {"type": "object", "additionalProperties": False, "required": ["volume_m3"], "properties": {
        "file": {"type": "string"}, "stream": {"type": "string"}, "composition": {"type": "object", "additionalProperties": _n},
        "P_barg": {"type": "number", "exclusiveMinimum": 0}, "T_C": _n, "volume_m3": {"type": "number", "exclusiveMinimum": 0},
        "fill_fraction": {"type": "number", "minimum": 0, "maximum": 1}, "vessel_mass_kg": {"type": "number", "exclusiveMinimum": 0},
        "E": _n, "N": _n}},
    "fireball": {"type": "object"}, "fragments": {"type": "object"}, "ambient": {"type": "object"},
    "thresholds_kW_m2": {"type": "array", "items": _n}, "levels_kPa": {"type": "array", "items": _n}, "distances_m": {"type": "array", "items": _n, "maxItems": 5},
    "receptors": {"type": "array", "maxItems": 20, "items": {"type": "object", "required": ["name", "E", "N"], "properties": {"name": {"type": "string"}, "E": _n, "N": _n}}}}}
_V = Draft202012Validator(SCHEMA)
ASSUMPTIONS = [
    "Vessel contents in equilibrium at the burst pressure and temperature (PR EOS, three phases); liquid fill fraction by volume.",
    "Fireball: CCPS correlations for diameter, duration and height; mass in the fireball = all flammable contents (fraction adjustable); Roberts radiated fraction F_s = 0.27 P^0.32.",
    "Radiation: spherical emitter, target facing the fireball centre (maximum), transmissivity tau = min(1, 2.02 (P_w X)^-0.09) over the distance to the fireball surface.",
    "Dose = q^(4/3) x fireball duration (constant flux); TNO (Green Book) and Eisenberg lethality probits for unprotected people.",
    "Blast: isentropic expansion energy of the whole contents to 1 atm; TNT equivalence 4.68 MJ/kg, ground reflection factor 2, Kinney & Graham free-air curves (screening; CCPS curve methods for vessel bursts give lower near-field values).",
    "Fragments: kinetic energy fraction of the expansion energy shared over the vessel mass; drag-free ballistic range is an upper bound.",
]


def resolve(spec: dict, registry) -> dict:
    errs = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _V.iter_errors(spec)]
    if errs: raise ValueError("Schema errors:\n  " + "\n  ".join(errs))
    s = json.loads(json.dumps(spec)); applied = []
    apply_defaults(s, DEFAULTS, applied)
    v = s["vessel"]; flf = None
    if v.get("file"):
        flf = read_json(v["file"], "fluid", "fluid")
        sid = v.get("stream", "F0")
        stx = next((x for x in flf["streams"] if x["id"] == sid), None)
        if stx is None: raise ValueError(f"Stream {sid} not in fluid {flf['meta']['fluid_id']}")
        v.setdefault("composition", stx["composition_mol"])
        if "P_barg" not in v: v["P_barg"] = (stx["P_Pa"] - P_ATM) / 1e5; applied.append({"field": "vessel.P_barg", "value": v["P_barg"], "source": f"fluid stream {sid}"})
        if "T_C" not in v: v["T_C"] = stx["T_K"] - 273.15; applied.append({"field": "vessel.T_C", "value": v["T_C"], "source": f"fluid stream {sid}"})
    if not v.get("composition") or "P_barg" not in v or "T_C" not in v:
        raise ValueError("vessel needs composition (or a fluid file), P_barg and T_C (burst conditions)")
    return {"spec": s, "flf": flf, "defaults_applied": applied, "input_sha256": sha([s, flf and flf["meta"].get("results_sha256")])}


def evaluate(res: dict, registry) -> dict:
    s = res["spec"]; v = s["vessel"]; fbs = s["fireball"]; frg = s["fragments"]
    env = environment(s["ambient"]); warn, qa = [], []
    fl = Fluid(registry, {k: x for k, x in v["composition"].items() if x > 0})
    from ps_source.path import state_point, _sat_pure
    T1, P1 = v["T_C"] + 273.15, v["P_barg"] * 1e5 + P_ATM
    V = v["volume_m3"]; fill = v["fill_fraction"]; MWk = fl.MW / 1000
    gas = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if len(fl.ids) == 1:                                    # pure component: saturated liquid + vapour at P1
            try:
                Ts, lo, hi = _sat_pure(fl, P1)
            except Exception:
                Ts = None
            if Ts is not None:
                if abs(Ts - T1) > 1.0:
                    warn.append(f"Pure component: contents taken saturated at the burst pressure ({Ts - 273.15:.1f} C, not {v['T_C']:g} C)")
                T1 = Ts
                rhoL = fl._wrap(lo).phases[0].rho; gas = fl._wrap(hi).phase("gas") or fl._wrap(hi).phases[0]; rhoV = hi.rho_mass()
                mL, mV = fill * V * rhoL, (1 - fill) * V * rhoV
                S1 = (mL * lo.S() + mV * hi.S()) / (mL + mV); H1 = (mL * lo.H() + mV * hi.H()) / (mL + mV)
                state = "two-phase (saturated liquid + vapour)"; wl1 = mL / (mL + mV)
            else:
                r1 = fl._tp(T1, P1); st1 = fl._wrap(r1); gas = st1.phase("gas"); rhoV = gas.rho if gas else None
                mL, mV = 0.0, V * st1.phases[0].rho; S1, H1 = r1.S(), r1.H(); state = "single phase (above critical pressure)"; wl1 = 0.0
        else:
            st1 = fl.flash_TP(T1, P1); r1 = fl._tp(T1, P1); S1, H1 = r1.S(), r1.H()
            liq = [p_ for p_ in st1.phases if p_.kind != "gas"]; gas = st1.phase("gas")
            if liq:
                rhoL = sum(p_.fraction_mol * p_.MW for p_ in liq) / sum(p_.fraction_mol * p_.MW / p_.rho for p_ in liq)
            if liq and gas:
                mL, mV = fill * V * rhoL, (1 - fill) * V * gas.rho; state = "two-phase (liquid + vapour)"
            elif liq:
                mL, mV = V * rhoL, 0.0; state = "liquid-full (subcooled at burst)"
                warn.append("Contents are all liquid at the burst conditions - a BLEVE needs a superheated liquid; check P and T")
            else:
                mL, mV = 0.0, V * gas.rho; state = "gas only"
                warn.append("Contents are all vapour at the burst conditions - fireball and burst of a gas vessel (no BLEVE flash)")
            wl1 = mL / (mL + mV)
        M = mL + mV
        rho1 = M / V
        d2 = state_point(fl, P_ATM, "S", S1, T1)
    u1 = H1 / MWk - P1 / rho1; u2 = d2["h"] - P_ATM / d2["rho"]
    e_spec = max(u1 - u2, 0.0); E = M * e_spec; wl2 = d2["w_liq"]
    liq = mL > 0
    gamma = next((g_ for g_ in ((gas.gamma_real if gas else None), (gas.isentropic_exponent if gas else None)) if g_ and g_ > 1.01), 1.3)
    E_brode = (P1 - P_ATM) * ((1 - fill) if liq else 1.0) * V / (gamma - 1)
    flash_frac = 1 - wl2
    # fireball
    comb = fl.combustion(); LHV = comb.get("LHV_MJ_kg_mixture", 0.0) * 1e6
    Mf = M * fbs["mass_fraction"]
    D = 5.8 * Mf ** (1 / 3); t = 0.45 * Mf ** (1 / 3) if Mf < 30000 else 2.6 * Mf ** (1 / 6); H = 0.75 * D
    Fs = min(0.27 * (P1 / 1e6) ** 0.32, fbs["F_s_max"])
    SEP = Fs * Mf * LHV / (math.pi * D * D * t) if t > 0 else 0.0
    if fbs.get("sep_cap_kW_m2") and SEP > fbs["sep_cap_kW_m2"] * 1000:
        SEP = fbs["sep_cap_kW_m2"] * 1000; warn.append(f"SEP capped at {fbs['sep_cap_kW_m2']:g} kW/m2")
    x = np.concatenate((np.linspace(0, 2 * D, 60), np.geomspace(2 * D + 1, max(20 * D, 500), 240)))
    L = np.sqrt(H * H + x * x)
    q = SEP * (D / 2) ** 2 / L ** 2 * tau(env["Pw"], np.maximum(L - D / 2, 0.1)) / 1000
    dose = (q * 1000) ** (4 / 3) * t
    lt = [rad.lethality(d_) for d_ in dose]
    levels = sorted(s["thresholds_kW_m2"])

    def reach(arr, lv):
        idx = np.where(arr >= lv)[0]
        return float(x[idx[-1]]) if idx.size else None
    d_q = {f"{lv:g}": reach(q, lv) for lv in levels}
    P_tno = np.array([a["P_tno"] for a in lt]); P_eis = np.array([a["P_eisenberg"] for a in lt])
    d_leth = {"1% (TNO)": reach(P_tno, 0.01), "50% (TNO)": reach(P_tno, 0.5), "1% (Eisenberg)": reach(P_eis, 0.01), "50% (Eisenberg)": reach(P_eis, 0.5)}
    # blast
    W = E / E_TNT
    rb = np.geomspace(1, 3000, 300)
    pk, td = kinney_graham(rb / (2 * W) ** (1 / 3)) if W > 0 else (np.zeros_like(rb), np.zeros_like(rb))
    Pb = pk * env["P"] / 1000; Ib = 0.5 * Pb * 1000 * td * (2 * W) ** (1 / 3) / 1000
    blev = sorted(s["levels_kPa"])
    d_b = {f"{lv:g}": (float(rb[np.where(Pb >= lv)[0][-1]]) if (Pb >= lv).any() else None) for lv in blev}
    # fragments
    Mv = v.get("vessel_mass_kg") or _vessel_mass(V)
    if not v.get("vessel_mass_kg"):
        res["defaults_applied"].append({"field": "vessel.vessel_mass_kg", "value": round(Mv), "source": "estimate: steel cylinder L/D = 3, 15 mm wall"})
    u_f = math.sqrt(2 * frg["energy_fraction"] * E / Mv) if Mv > 0 else 0.0
    R_frag = u_f ** 2 / G
    # receptors / distances
    cE, cN = v.get("E", 0.0), v.get("N", 0.0)
    recs = s.get("receptors", [])

    def at(dist):
        Lr = math.sqrt(H * H + dist * dist)
        qq = SEP * (D / 2) ** 2 / Lr ** 2 * float(tau(env["Pw"], max(Lr - D / 2, 0.1))) / 1000 if Lr > D / 2 else SEP / 1000
        pb = float(kinney_graham([max(dist, 1.0) / (2 * W) ** (1 / 3)])[0][0] * env["P"] / 1000) if W > 0 else 0.0
        return qq, rad.lethality((qq * 1000) ** (4 / 3) * t), pb
    rows_d, rows_r = [], []
    for dd in s["distances_m"]:
        qq, le, pb = at(dd); rows_d.append([dd, qq, le["tdu"], pct(le["P_tno"]), pct(le["P_eisenberg"]), pb])
    for rc in recs:
        dd = math.hypot(rc["E"] - cE, rc["N"] - cN); qq, le, pb = at(dd)
        rows_r.append([rc["name"], dd, qq, le["tdu"], pct(le["P_tno"]), pct(le["P_eisenberg"]), pb])
    qa.append({"status": "info", "check": "Expansion energy", "detail": f"isentropic {E / 1e6:.2f} MJ ({e_spec / 1e3:.1f} kJ/kg); Brode (vapour space) {E_brode / 1e6:.2f} MJ; flash fraction to 1 atm {flash_frac:.3f}"})
    qa.append({"status": "pass" if 0.05 < Fs <= 0.4 else "warn", "check": "Radiated fraction", "detail": f"F_s = {Fs:.3f} (Roberts 0.27 P^0.32, P = {P1 / 1e6:.2f} MPa)"})
    out_d = {"contents": {"state": state, "liquid_kg": mL, "vapour_kg": mV, "total_kg": M, "liquid_fraction_mass": wl1, "density_kg_m3": rho1,
                          "flash_fraction_1atm": flash_frac, "LHV_MJ_kg": LHV / 1e6},
             "fireball": {"mass_kg": Mf, "diameter_m": D, "duration_s": t, "centre_height_m": H, "F_s": Fs, "SEP_kW_m2": SEP / 1000,
                          "distance_to_flux_m": d_q, "distance_to_lethality_m": d_leth},
             "blast": {"expansion_energy_MJ": E / 1e6, "brode_energy_MJ": E_brode / 1e6, "tnt_kg": W, "distance_to_level_m": d_b},
             "fragments": {"vessel_mass_kg": Mv, "energy_fraction": frg["energy_fraction"], "initial_velocity_m_s": u_f, "max_range_no_drag_m": R_frag},
             "profiles": {"x_m": x.tolist(), "q_kW_m2": q.tolist(), "lethality_tno": P_tno.tolist(), "lethality_eisenberg": P_eis.tolist(),
                          "blast_R_m": rb.tolist(), "blast_P_kPa": Pb.tolist(), "blast_impulse_Pa_s": Ib.tolist()}}
    shapes, ann = level_lines(levels, "kW/m²")
    sh_b, an_b = level_lines(blev, "kPa")
    kp = [{"k": "Fireball diameter", "v": D, "u": "m", "n": f"centre height {H:.0f} m"}, {"k": "Duration", "v": t, "u": "s", "n": f"fireball mass {Mf:,.0f} kg"},
          {"k": "SEP", "v": SEP / 1000, "u": "kW/m²", "n": f"F_s {Fs:.2f}"}, {"k": "Distance to 50% lethality", "v": d_leth["50% (TNO)"] or "–", "u": "m", "n": "TNO probit, ground level"},
          {"k": f"Blast {14 if 14 in blev else blev[0]:g} kPa", "v": d_b.get(f"{14 if 14 in blev else blev[0]:g}") or "–", "u": "m", "n": f"TNT {W:,.0f} kg (x2 ground)"}]
    secs = [
        {"type": "table", "title": "Distances", "full": True, "desc": "Horizontal distance from the vessel at ground level.",
         "cols": ["Criterion", "Distance (m)"], "num": [False, True],
         "rows": [[f"Flux {lv:g} kW/m²", d_q[f"{lv:g}"]] for lv in levels] + [[f"Lethality {k}", v_] for k, v_ in d_leth.items()] +
                 [[f"Overpressure {lv:g} kPa", d_b[f"{lv:g}"]] for lv in blev] + [["Fragment range (drag-free upper bound)", R_frag]]},
        {"type": "chart", "title": "Fireball radiation vs distance", "desc": "Incident flux at ground level (target facing the fireball).",
         "traces": [{"type": "scatter", "mode": "lines", "x": x.tolist(), "y": q.tolist(), "name": "Flux", "line": {"color": "--s2", "width": 2.4}}],
         "shapes": shapes, "annotations": ann, "layout": {"x": {"title": "Distance (m)", "rangemode": "tozero"}, "y": {"title": "Flux (kW/m²)", "log_toggle": True, "floor": 0.01}}},
        {"type": "chart", "title": "Lethality vs distance", "desc": f"Dose over the fireball duration ({t:.1f} s).",
         "traces": [{"type": "scatter", "mode": "lines", "x": x.tolist(), "y": (100 * P_tno).tolist(), "name": "TNO probit", "line": {"color": "--crit", "width": 2.2}},
                    {"type": "scatter", "mode": "lines", "x": x.tolist(), "y": (100 * P_eis).tolist(), "name": "Eisenberg probit", "line": {"color": "--s1", "width": 2, "dash": "dash"}}],
         "layout": {"x": {"title": "Distance (m)", "rangemode": "tozero"}, "y": {"title": "Lethality (%)", "range": [0, 100]}}},
        {"type": "chart", "title": "Burst overpressure vs distance", "desc": "TNT equivalence of the expansion energy (Kinney & Graham, ground reflection x2).",
         "traces": [{"type": "scatter", "mode": "lines", "x": rb.tolist(), "y": Pb.tolist(), "name": "Overpressure", "line": {"color": "--s1", "width": 2.4}}],
         "shapes": sh_b, "annotations": an_b, "layout": {"x": {"title": "Distance (m)", "type": "log"}, "y": {"title": "Overpressure (kPa)", "log_toggle": True, "floor": 0.01}}},
        {"type": "table", "title": "Vessel and fireball", "cols": ["Quantity", "Value"], "num": [False, True], "rows": [
            ["Contents at burst", state], ["Burst pressure (barg)", v["P_barg"]], ["Temperature (°C)", v["T_C"]], ["Volume (m³)", V], ["Liquid fill", fill],
            ["Liquid mass (kg)", mL], ["Vapour mass (kg)", mV], ["Flash fraction to 1 atm", flash_frac], ["LHV (MJ/kg)", LHV / 1e6],
            ["Fireball mass (kg)", Mf], ["Fireball diameter (m)", D], ["Duration (s)", t], ["Centre height (m)", H], ["F_s", Fs], ["SEP (kW/m²)", SEP / 1000]]},
        {"type": "table", "title": "Blast and fragments", "cols": ["Quantity", "Value"], "num": [False, True], "rows": [
            ["Expansion energy, isentropic (MJ)", E / 1e6], ["Brode energy, vapour space (MJ)", E_brode / 1e6], ["TNT equivalent (kg)", W],
            ["Vessel mass (kg)", Mv], ["Energy fraction to fragments", frg["energy_fraction"]], ["Fragment initial velocity (m/s)", u_f], ["Max range, no drag (m)", R_frag]]},
        {"type": "table", "title": "At the reporting distances", "cols": ["Distance (m)", "Flux (kW/m²)", "Dose (tdu)", "Lethality TNO", "Lethality Eisenberg", "Overpressure (kPa)"],
         "num": [True] * 6, "rows": rows_d},
        {"type": "table", "title": "Receptors", "desc": "" if recs else "No receptors given.", "cols": ["Receptor", "Distance (m)", "Flux (kW/m²)", "Dose (tdu)", "Lethality TNO", "Lethality Eisenberg", "Overpressure (kPa)"],
         "num": [False] + [True] * 6, "rows": rows_r},
    ]
    out = {"schema": "bleve", "schema_version": "1.0",
           "meta": {"engine": f"ps_conseq {ps_conseq.__version__}", "bleve_id": s["bleve_id"], "title": s.get("title", ""), "input_sha256": res["input_sha256"],
                    "registry": registry.stamp(), "upstream": {k: x_ for k, x_ in (("fluid", res["flf"] and res["flf"]["meta"].get("results_sha256")),) if x_}},
           "inputs": s, "defaults_applied": res["defaults_applied"], **out_d, "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS}
    out["summary"] = {"fireball_D_m": round(D, 1), "duration_s": round(t, 2), "SEP_kW_m2": round(SEP / 1000, 1), "TNT_kg": round(W, 1)}
    out["report"] = {"eyebrow": "Process Safety · BLEVE / Fireball", "title": f"BLEVE {s['bleve_id']}", "subtitle": s.get("title", ""), "file_stem": f"{s['bleve_id']}_bleve",
                     "badges": [["Contents", f"{M:,.0f} kg, {state}"], ["Burst", f"{v['P_barg']:g} barg, {v['T_C']:g} °C"], ["Ambient", f"{s['ambient']['T_C']:g} °C, RH {s['ambient']['RH_pct']:g}%"],
                                ["Engine", out["meta"]["engine"]]],
                     "views": [{"label": "BLEVE", "kpis": kp, "sections": secs}],
                     "common": [qa_section(out), inputs_section(out, [(d["field"], d["value"], d["field"]) for d in res["defaults_applied"]]), assumptions_section(out)]}
    return out


def _vessel_mass(V, LD=3.0, t=0.015):
    D = (4 * V / (math.pi * LD)) ** (1 / 3); L = LD * D
    A = math.pi * D * L + 2 * math.pi * D * D / 4
    return 7850 * A * t
