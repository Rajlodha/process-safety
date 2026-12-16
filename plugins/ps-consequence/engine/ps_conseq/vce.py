"""Vapour cloud explosion (skill 'vce-overpressure'): TNO Multi-Energy, Baker-Strehlow-Tang and TNT cross-check.

Congested regions (volume, confinement 2D / 2.5D / 3D, congestion low / medium / high, centre E/N) are the blast sources.
Energy: E = 3.5 MJ/m3 x V_eff (stoichiometric hydrocarbon-air); V_eff = region volume, limited in total to the
stoichiometric volume of the flammable mass when a dispersion result is given (shared in proportion to region volume).
  TNO ME : curve n (user, or default from the BST flame Mach number via equal near-field overpressure);
           Sachs scaling R' = R / (E / P0)^(1/3), P = P' P0.
  BST    : flame Mach number Mf from the flame-speed table (confinement x fuel reactivity x congestion), E_BST = 2 E
           (ground reflection); P' from the BST curve for Mf.
  TNT    : W = eta M_flam LHV / 4.68 MJ/kg (eta default 0.03), Kinney & Graham (1985) free-air overpressure and duration,
           hemispherical ground burst (2 W).
Impulse: TNT - triangular pulse i = 1/2 dP t_d (Kinney & Graham duration). ME / BST - screening estimate for a
deflagration i = 1/2 dP t+ with t+ = R_charge / (Mf c0) (burn time of the hemispherical charge); detonation-level curves
use the TNT impulse. Overpressure at a point = maximum over the regions.
The ME / BST curve tables in data/vce_curves.yaml are approximate (status flag) - every result says so until replaced.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import yaml
from jsonschema import Draft202012Validator

import ps_conseq
from ps_core import mixture as mx
from ps_core.fluid import Fluid
from .common import (R_GAS, M_AIR, apply_defaults, environment, read_json, sha, qa_section, inputs_section, assumptions_section,
                     SERIES, LEVEL_COLOURS, level_lines)

HERE = Path(__file__).resolve().parents[2]
DEFAULTS = yaml.safe_load((HERE / "data" / "vce_defaults.yaml").read_text(encoding="utf-8"))
CURVES = yaml.safe_load((HERE / "data" / "vce_curves.yaml").read_text(encoding="utf-8"))
E_TNT = 4.68e6
E_V = 3.5e6
_n = {"type": "number"}
SCHEMA = {"type": "object", "additionalProperties": False, "required": ["vce_id", "regions"], "properties": {
    "vce_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"}, "title": {"type": "string"},
    "dispersion": {"type": "string"}, "hole_mm": _n,
    "fuel": {"type": "object", "additionalProperties": False, "properties": {"composition": {"type": "object", "additionalProperties": _n},
                                                                              "reactivity": {"enum": ["low", "medium", "high"]}}},
    "flammable_mass_kg": {"type": "number", "minimum": 0},
    "regions": {"type": "array", "minItems": 1, "maxItems": 10, "items": {"type": "object", "additionalProperties": False,
                "required": ["name", "volume_m3", "confinement", "congestion"], "properties": {
                    "name": {"type": "string"}, "E": _n, "N": _n, "volume_m3": {"type": "number", "exclusiveMinimum": 0},
                    "confinement": {"enum": ["2D", "2.5D", "3D"]}, "congestion": {"enum": ["low", "medium", "high"]},
                    "me_curve": {"type": "integer", "minimum": 1, "maximum": 10}, "flame_mach": {"type": "number", "exclusiveMinimum": 0}}}},
    "methods": {"type": "array", "items": {"enum": ["me", "bst", "tnt"]}, "minItems": 1},
    "tnt": {"type": "object"}, "ambient": {"type": "object"},
    "levels_kPa": {"type": "array", "items": _n, "minItems": 1, "maxItems": 8}, "distances_m": {"type": "array", "items": _n, "maxItems": 5},
    "receptors": {"type": "array", "maxItems": 20, "items": {"type": "object", "required": ["name", "E", "N"], "properties": {"name": {"type": "string"}, "E": _n, "N": _n}}}}}
_V = Draft202012Validator(SCHEMA)
ASSUMPTIONS = [
    "Explosion energy 3.5 MJ per m3 of congested volume filled with a stoichiometric hydrocarbon-air mixture; the total congested volume is capped by the stoichiometric volume of the flammable mass when a dispersion result is used.",
    "TNO Multi-Energy: Sachs-scaled blast curves for hemispherical ground-level charges; curve from the user, otherwise chosen to give the same near-field overpressure as the BST flame Mach number.",
    "Baker-Strehlow-Tang: flame Mach number from the confinement / reactivity / congestion table; energy doubled for ground reflection.",
    "TNT equivalence: yield factor applied to the flammable mass x LHV; Kinney & Graham free-air overpressure and duration for a hemispherical surface burst (2 W).",
    "Impulse: triangular pulse; for deflagrations the positive-phase duration is estimated as the flame travel time across the charge radius (screening estimate).",
    "Overpressure at a receptor is the maximum over the congested regions (no superposition); no shielding, reflection from buildings or blast focusing.",
    "ME / BST curve tables are APPROXIMATE (see data/vce_curves.yaml) until replaced by verified digitisations.",
]


def kinney_graham(Z):
    """Free-air TNT side-on overpressure ratio dP/P0 and positive duration (ms per kg^1/3) vs Z (m/kg^1/3)."""
    Z = np.maximum(np.asarray(Z, float), 1e-3)
    p = 808 * (1 + (Z / 4.5) ** 2) / np.sqrt((1 + (Z / 0.048) ** 2) * (1 + (Z / 0.32) ** 2) * (1 + (Z / 1.35) ** 2))
    td = 980 * (1 + (Z / 0.54) ** 10) / ((1 + (Z / 0.02) ** 3) * (1 + (Z / 0.74) ** 6) * np.sqrt(1 + (Z / 6.9) ** 2))
    return p, td


def detonation_curve(Rp):
    """Scaled overpressure vs Sachs-scaled distance for a hemispherical detonation (curve-10 limit)."""
    # E = W * 4.68e6, hemispherical ground burst -> equivalent free-air charge 2W
    Z = np.asarray(Rp, float) * (E_TNT / 101325.0) ** (1 / 3) / 2 ** (1 / 3)
    return kinney_graham(Z)[0]


def me_curve(n, Rp):
    c = CURVES["me"]; i = n - 1
    P0, R0, b = c["plateau"][i], c["plateau_end"][i], c["decay_exponent"][i]
    Rp = np.maximum(np.asarray(Rp, float), 1e-3)
    p = np.where(Rp <= R0, P0, P0 * (R0 / Rp) ** b)
    if n == 10:
        return np.minimum(P0, detonation_curve(Rp))
    if n >= 7:
        p = np.minimum(p, detonation_curve(Rp))
    return p


def bst_peak(Mf):
    return 2.4 * Mf ** 2 / (1 + Mf)


def bst_curve(Mf, Rp):
    P0 = bst_peak(Mf); R0 = CURVES["bst"]["plateau_end"]
    Rp = np.maximum(np.asarray(Rp, float), 1e-3)
    p = np.where(Rp <= R0, P0, P0 * (R0 / Rp) ** (1.0 if P0 < 1 else 1.2))
    return np.minimum(p, detonation_curve(Rp)) if Mf >= 1.0 else p


def me_from_mf(Mf):
    pk = bst_peak(Mf)
    pl = CURVES["me"]["plateau"]
    return int(1 + np.argmin([abs(math.log(pk / x)) for x in pl]))


def resolve(spec: dict, registry) -> dict:
    errs = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _V.iter_errors(spec)]
    if errs: raise ValueError("Schema errors:\n  " + "\n  ".join(errs))
    s = json.loads(json.dumps(spec)); applied = []
    apply_defaults(s, DEFAULTS, applied)
    disp = read_json(s["dispersion"], "dispersion", "dispersion") if s.get("dispersion") else None
    if not disp and not s.get("fuel", {}).get("composition"):
        raise ValueError("Give a dispersion result (dispersion: <file>) or fuel.composition (+ flammable_mass_kg for TNT)")
    if disp:
        hs = [h["hole_mm"] for h in disp["holes"]]
        if "hole_mm" not in s:
            s["hole_mm"] = max(hs); applied.append({"field": "hole_mm", "value": s["hole_mm"], "source": "default: largest hole in the dispersion result"})
        if s["hole_mm"] not in hs:
            raise ValueError(f"hole_mm must be one of {hs}")
    return {"spec": s, "disp": disp, "defaults_applied": applied, "input_sha256": sha([s, disp and disp["meta"].get("results_sha256"), CURVES])}


def evaluate(res: dict, registry) -> dict:
    s, disp = res["spec"], res["disp"]
    env = environment(s["ambient"]); P0 = env["P"]; c0 = math.sqrt(1.4 * R_GAS * env["T"] / M_AIR)
    warn, qa = [], []
    comp = disp["fuel"]["composition"] if disp else s["fuel"]["composition"]
    fl = Fluid(registry, {k: v for k, v in comp.items() if v > 0})
    LHV = fl.combustion().get("LHV_MJ_kg_mixture", 0) * 1e6
    flam = mx.flammability(registry, comp)
    reac = s.get("fuel", {}).get("reactivity") or mx.vce_reactivity(registry, comp).get("class") or "low"
    M_flam = None; hole = None
    if disp:
        hole = next(h for h in disp["holes"] if h["hole_mm"] == s["hole_mm"])
        M_flam = hole["flammable_mass_kg"]
    if s.get("flammable_mass_kg") is not None:
        M_flam = s["flammable_mass_kg"]
    # stoichiometric volume of the flammable mass
    X_st = fl.combustion().get("stoich_conc_vol_pct", 4.0) / 100
    rho_f = P0 * fl.MW / 1000 / (R_GAS * env["T"])
    V_st = M_flam / (rho_f * X_st) if M_flam is not None else None
    regs = s["regions"]
    V_tot = sum(r["volume_m3"] for r in regs)
    scale = min(1.0, V_st / V_tot) if (V_st is not None and V_tot > 0) else 1.0
    if scale < 1.0:
        warn.append(f"Congested volume {V_tot:.0f} m3 exceeds the stoichiometric cloud volume {V_st:.0f} m3: region volumes scaled by {scale:.3f}")
    if CURVES["status"] != "verified":
        warn.append("ME / BST blast curves are APPROXIMATE (data/vce_curves.yaml status: approximate) - verify against the Yellow Book / BST curves before design use")
    R_list = []
    for r in regs:
        V = r["volume_m3"] * scale
        E = E_V * V
        Mf = r.get("flame_mach") or CURVES["bst"]["flame_mach"][r["confinement"]][reac][r["congestion"]]
        n = r.get("me_curve") or me_from_mf(Mf)
        R_list.append({"name": r["name"], "E": r.get("E", 0.0), "N": r.get("N", 0.0), "volume_m3": r["volume_m3"], "V_eff_m3": V, "energy_MJ": E / 1e6,
                       "confinement": r["confinement"], "congestion": r["congestion"], "flame_mach": Mf, "me_curve": n,
                       "me_curve_source": "user" if r.get("me_curve") else "from BST Mf (equal near-field overpressure)",
                       "mf_source": "user" if r.get("flame_mach") else "BST flame-speed table", "R_charge_m": (3 * V / (2 * math.pi)) ** (1 / 3)})
    W = s["tnt"]["yield_fraction"] * M_flam * LHV / E_TNT if (M_flam is not None and "tnt" in s["methods"]) else None
    tnt_centre = (sum(r["E"] * r["V_eff_m3"] for r in R_list) / max(sum(r["V_eff_m3"] for r in R_list), 1e-9),
                  sum(r["N"] * r["V_eff_m3"] for r in R_list) / max(sum(r["V_eff_m3"] for r in R_list), 1e-9))

    def press(method, r, R):
        R = np.maximum(np.asarray(R, float), 0.1)
        if method == "me":
            Rp = R / (r["energy_MJ"] * 1e6 / P0) ** (1 / 3)
            return me_curve(r["me_curve"], Rp) * P0
        if method == "bst":
            Rp = R / (2 * r["energy_MJ"] * 1e6 / P0) ** (1 / 3)
            return bst_curve(r["flame_mach"], Rp) * P0
        Z = R / (2 * W) ** (1 / 3)
        return kinney_graham(Z)[0] * P0

    def impulse(method, r, R, dP):
        R = np.maximum(np.asarray(R, float), 0.1)
        if method == "tnt" or (method == "bst" and r["flame_mach"] >= 5.0) or (method == "me" and r["me_curve"] >= 10):
            Ww = W if method == "tnt" else r["energy_MJ"] * 1e6 / E_TNT
            Z = R / (2 * Ww) ** (1 / 3)
            td = kinney_graham(Z)[1] * (2 * Ww) ** (1 / 3) / 1000
            return np.atleast_1d(0.5 * dP * td)
        Mf = r["flame_mach"] if method == "bst" else _mf_for_curve(r["me_curve"])
        tp = r["R_charge_m"] / (Mf * c0)
        return np.atleast_1d(0.5 * np.asarray(dP, float) * tp * np.ones_like(R))

    methods = [m for m in s["methods"] if not (m == "tnt" and W is None)]
    if "tnt" in s["methods"] and W is None:
        warn.append("TNT method skipped: no flammable mass (give a dispersion result or flammable_mass_kg)")
    levels = sorted(s["levels_kPa"])
    recs = s.get("receptors", [])
    views, out_m = [], {}
    xs = np.geomspace(1, 5000, 400)
    for m in methods:
        srcs = [{"name": "TNT equivalent", "E": tnt_centre[0], "N": tnt_centre[1]}] if m == "tnt" else R_list
        prof, dist_rows, curves = [], [], []
        for i, r in enumerate(srcs):
            P = press(m, r, xs) / 1000.0
            I = impulse(m, r, xs, P * 1000)
            dl = {}
            for L in levels:
                idx = np.where(P >= L)[0]
                dl[f"{L:g}"] = float(xs[idx[-1]]) if idx.size else None
            curves.append({"source": r["name"], "R_m": xs.tolist(), "P_kPa": P.tolist(), "impulse_Pa_s": I.tolist(), "distance_to_level_m": dl})
            dist_rows.append([r["name"]] + [dl[f"{L:g}"] for L in levels])
        # plan grid of max overpressure
        allE = [r["E"] for r in srcs]; allN = [r["N"] for r in srcs]
        far = max([v for c_ in curves for v in c_["distance_to_level_m"].values() if v] + [50.0])
        half = 1.15 * far
        ge = np.linspace(min(allE) - half, max(allE) + half, 91); gn = np.linspace(min(allN) - half, max(allN) + half, 91)
        GE, GN = np.meshgrid(ge, gn)
        Pg = np.zeros_like(GE)
        for r in srcs:
            Pg = np.maximum(Pg, press(m, r, np.hypot(GE - r["E"], GN - r["N"])) / 1000.0)
        rec_out = []
        for rc in recs:
            best = max(((float(press(m, r, [math.hypot(rc["E"] - r["E"], rc["N"] - r["N"])])[0]) / 1000.0, r) for r in srcs), key=lambda a: a[0])
            dist_ = math.hypot(rc["E"] - best[1]["E"], rc["N"] - best[1]["N"])
            rec_out.append({"name": rc["name"], "P_kPa": best[0], "governing_source": best[1]["name"], "distance_m": dist_,
                            "impulse_Pa_s": float(impulse(m, best[1], [dist_], best[0] * 1000)[0])})
        at_d = []
        for d in s["distances_m"]:
            vals = [(float(press(m, r, [d])[0]) / 1000.0, r) for r in srcs]
            pmax, rr = max(vals, key=lambda a: a[0])
            at_d.append({"distance_m": d, "P_kPa": pmax, "impulse_Pa_s": float(impulse(m, rr, [d], pmax * 1000)[0]), "source": rr["name"]})
        out_m[m] = {"curves": curves, "receptors": rec_out, "at_distances": at_d,
                    "grid": {"E": ge.tolist(), "N": gn.tolist(), "P_kPa": np.round(Pg, 4).tolist()}}
        name = {"me": "TNO Multi-Energy", "bst": "Baker-Strehlow-Tang", "tnt": "TNT equivalence"}[m]
        peak = max(max(c_["P_kPa"]) for c_ in curves)
        key_level = 14 if 14 in levels else levels[len(levels) // 2]
        far_k = max([c_["distance_to_level_m"].get(f"{key_level:g}") or 0 for c_ in curves])
        kp = [{"k": "Method", "v": name, "n": "approximate curves" if m != "tnt" and CURVES["status"] != "verified" else ("Kinney & Graham" if m == "tnt" else "")},
              {"k": "Explosion energy", "v": (W * E_TNT / 1e6 if m == "tnt" else sum(r["energy_MJ"] for r in R_list) * (2 if m == "bst" else 1)), "u": "MJ",
               "n": f"TNT {W:.1f} kg" if m == "tnt" else f"{sum(r['V_eff_m3'] for r in R_list):.0f} m³ congested" + (" x 2 (ground)" if m == "bst" else "")},
              {"k": "Peak overpressure", "v": peak, "u": "kPa", "n": "near field (charge)"},
              {"k": f"Distance to {key_level:g} kPa", "v": far_k or "–", "u": "m", "n": "from the governing source centre"},
              {"k": "Fuel reactivity", "v": reac, "n": f"LFL {flam.get('LFL_vol_pct', 0):.2f} vol%"}]
        tr = []
        for i, c_ in enumerate(curves):
            tr.append({"type": "scatter", "mode": "lines", "x": c_["R_m"], "y": c_["P_kPa"], "name": c_["source"], "line": {"color": SERIES[i % 6], "width": 2.2}})
        shapes, ann = level_lines(levels, "kPa")
        tri = [{"type": "scatter", "mode": "lines", "x": c_["R_m"], "y": c_["impulse_Pa_s"], "name": c_["source"], "line": {"color": SERIES[i % 6], "width": 2.2}} for i, c_ in enumerate(curves)]
        plan = [{"type": "heatmap", "x": ge.tolist(), "y": gn.tolist(), "z": np.log10(np.maximum(Pg, 0.1)).round(4).tolist(), "zmin": -1, "zmax": float(np.log10(max(Pg.max(), 1))),
                 "colorscale": [[0, "--surface"], [0.4, "#dbe7f7"], [0.7, "#7aa7e0"], [1, "#1d3550"]], "colorbar": {"title": {"text": "kPa"}, "tickvals": [0, 1, 2, 3], "ticktext": ["1", "10", "100", "1000"], "thickness": 10}, "hoverinfo": "skip"}]
        for i, L in enumerate(levels):
            plan.append({"type": "contour", "x": ge.tolist(), "y": gn.tolist(), "z": np.round(Pg, 4).tolist(), "showscale": False, "name": f"{L:g} kPa",
                         "contours": {"start": L, "end": L, "size": 1, "coloring": "none", "showlabels": True}, "line": {"color": LEVEL_COLOURS[i % 8], "width": 2}, "hoverinfo": "skip", "showlegend": True})
        plan.append({"type": "scatter", "mode": "markers+text", "x": allE, "y": allN, "text": [r["name"] for r in srcs], "textposition": "bottom center", "name": "Sources",
                     "marker": {"symbol": "circle-open", "size": 12, "color": "--s2", "line": {"width": 2}}})
        if recs:
            plan.append({"type": "scatter", "mode": "markers+text", "x": [r["E"] for r in recs], "y": [r["N"] for r in recs], "text": [r["name"] for r in recs],
                         "textposition": "top center", "name": "Receptors", "marker": {"size": 10, "color": "--s1", "symbol": "square"}})
        secs = [
            {"type": "table", "title": "Distances to overpressure levels", "full": True, "desc": "From each source centre (m).",
             "cols": ["Source"] + [f"{L:g} kPa ({L / 100:g} bar)" for L in levels], "num": [False] + [True] * len(levels), "rows": dist_rows},
            {"type": "chart", "title": "Overpressure vs distance", "desc": "Side-on peak overpressure for each source; dotted lines = levels.", "traces": tr, "shapes": shapes, "annotations": ann,
             "layout": {"x": {"title": "Distance from source centre (m)", "type": "log"}, "y": {"title": "Overpressure (kPa)", "log_toggle": True, "floor": 0.01}}},
            {"type": "chart", "title": "Impulse vs distance", "desc": "Positive-phase impulse (triangular pulse; deflagration duration = flame travel time across the charge).", "traces": tri,
             "layout": {"x": {"title": "Distance from source centre (m)", "type": "log"}, "y": {"title": "Impulse (Pa·s)", "log_toggle": True, "floor": 0.01}}},
            {"type": "table", "title": "Overpressure at the reporting distances", "desc": "Maximum over the sources, distance from each source centre.",
             "cols": ["Distance (m)", "Overpressure (kPa)", "Impulse (Pa·s)", "Governing source"], "num": [True, True, True, False],
             "rows": [[a["distance_m"], a["P_kPa"], a["impulse_Pa_s"], a["source"]] for a in at_d]},
            {"type": "chart", "title": "Plan view - maximum overpressure", "desc": "Maximum over the sources (local E/N, m).", "traces": plan, "square": True, "full": True,
             "layout": {"x": {"title": "East (m)"}, "y": {"title": "North (m)"}}},
            {"type": "table", "title": "Receptors", "desc": "Maximum overpressure at each receptor." if recs else "No receptors given.",
             "cols": ["Receptor", "Overpressure (kPa)", "Impulse (Pa·s)", "Governing source", "Distance (m)"], "num": [False, True, True, False, True],
             "rows": [[x["name"], x["P_kPa"], x["impulse_Pa_s"], x["governing_source"], x["distance_m"]] for x in rec_out]},
        ]
        views.append({"label": name, "kpis": kp, "sections": secs})
    qa.append({"status": "warn" if CURVES["status"] != "verified" else "pass", "check": "Blast curve data", "detail": f"status: {CURVES['status']} (data/vce_curves.yaml)"})
    zt = 10.0
    qa.append({"status": "pass" if abs(kinney_graham([zt])[0][0] * 101.325 - 9.98) < 0.3 else "warn", "check": "Kinney & Graham check",
               "detail": f"TNT free air Z = 10 m/kg^1/3: {kinney_graham([zt])[0][0] * 101.325:.2f} kPa (about 10 kPa expected)"})
    out = {"schema": "vce", "schema_version": "1.0",
           "meta": {"engine": f"ps_conseq {ps_conseq.__version__}", "vce_id": s["vce_id"], "title": s.get("title", ""), "input_sha256": res["input_sha256"],
                    "registry": registry.stamp(), "curve_data_status": CURVES["status"],
                    "upstream": {k: v for k, v in (("dispersion", disp and disp["meta"].get("results_sha256")),) if v}},
           "inputs": s, "defaults_applied": res["defaults_applied"], "fuel": {"reactivity": reac, "LHV_MJ_kg": LHV / 1e6, "MW": fl.MW, "LFL_vol_pct": flam.get("LFL_vol_pct")},
           "flammable_mass_kg": M_flam, "stoichiometric_volume_m3": V_st, "tnt_kg": W, "regions": R_list, "methods": out_m,
           "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS}
    out["summary"] = {m: {c_["source"]: c_["distance_to_level_m"] for c_ in v["curves"]} for m, v in out_m.items()}
    common = [{"type": "table", "title": "Congested regions and energy", "full": True,
               "cols": ["Region", "E (m)", "N (m)", "Volume (m³)", "Effective volume (m³)", "Energy (MJ)", "Confinement", "Congestion", "Flame Mach (BST)", "ME curve", "ME curve basis"],
               "num": [False, True, True, True, True, True, False, False, True, True, False],
               "rows": [[r["name"], r["E"], r["N"], r["volume_m3"], r["V_eff_m3"], r["energy_MJ"], r["confinement"], r["congestion"], r["flame_mach"], r["me_curve"], r["me_curve_source"]] for r in R_list]},
              qa_section(out), inputs_section(out, [(d["field"], d["value"], d["field"]) for d in res["defaults_applied"]]), assumptions_section(out)]
    out["report"] = {"eyebrow": "Process Safety · Vapour Cloud Explosion", "title": f"VCE {s['vce_id']}", "subtitle": s.get("title", ""),
                     "file_stem": f"{s['vce_id']}_vce", "view_label": "Method", "default_view": 0,
                     "banners": ["ME / BST blast-curve tables are approximate (not a verified digitisation) - results for screening and workflow testing until data/vce_curves.yaml is verified."] if CURVES["status"] != "verified" else [],
                     "badges": [["Fuel reactivity", reac], ["Flammable mass", f"{M_flam:.1f} kg" if M_flam is not None else "n/a"],
                                ["Stoichiometric volume", f"{V_st:.0f} m³" if V_st else "n/a"], ["TNT yield", f"{s['tnt']['yield_fraction']:g}"], ["Engine", out["meta"]["engine"]]],
                     "views": views, "common": common}
    return out


def _mf_for_curve(n):
    """Flame Mach number giving the ME curve's near-field overpressure through the BST peak relation (inverse of 2.4 Mf^2 / (1 + Mf))."""
    P = CURVES["me"]["plateau"][n - 1]
    return (P + math.sqrt(P * P + 9.6 * P)) / 4.8
