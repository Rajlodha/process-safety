"""Pool fire (skill 'pool-fire'): pool size, burning rate, flame height and tilt, SEP and radiation.

Pool feed: rainout file (rained-out rate vs time, pool temperature, composition, pool centre), or a fluid-file liquid
stream (default F5 weathered liquid) or a user composition, with a user spill rate, bund area or fixed diameter.
  burning rate m'' : Babrauskas tabulated (registry) or Burgess  m'' = 1e-3 dHc / (dHv + int cp dT)   (ps_core Fluid.burning_rate)
  pool diameter    : spill  D = sqrt(4 m_spill / (pi m''))   (steady burning pool: burning = spill)
                     bund   D = sqrt(4 A / pi)  (and min(spill, bund) when both are given);  fixed D
  flame length     : Thomas (1963)  still air  L/D = 42 (m'' / (rho_a sqrt(g D)))^0.61
                                    wind       L/D = 55 (m'' / (rho_a sqrt(g D)))^0.67 u*^-0.21,  u* = u_w / (g m'' D / rho_v)^(1/3) (u* >= 1)
  tilt             : AGA   cos(theta) = 1 (u* < 1),  1 / sqrt(u*) (u* >= 1)
  SEP              : Mudan & Croce  E = E_max exp(-s D) + E_s (1 - exp(-s D)),  E_max 140, E_s 20 kW/m2, s 0.12 1/m (smoky hydrocarbons)
  radiation        : tilted cylinder (numerical view factor, transmissivity per patch); point-source cross-check
                     q = F m'' A dHc tau / (4 pi d^2),  F = 0.35 (Mudan), from the flame centre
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
from .common import (G, apply_defaults, environment, read_json, sha, qa_section, inputs_section, assumptions_section, tau)
from .source import Source, dose_window
from .jetfire import q_at, axis_profile, contour_grid, contour_lines
from .firecharts import profile_chart, plan_chart, time_chart, pct

HERE = Path(__file__).resolve().parents[2]
DEFAULTS = yaml.safe_load((HERE / "data" / "poolfire_defaults.yaml").read_text(encoding="utf-8"))
_n = {"type": "number"}
SCHEMA = {"type": "object", "additionalProperties": False, "required": ["poolfire_id"], "properties": {
    "poolfire_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"}, "title": {"type": "string"},
    "source_term": {"type": "string"}, "rainout": {"type": "string"}, "holes_mm": {"type": "array", "items": _n},
    "fluid": {"type": "object", "additionalProperties": False, "properties": {"file": {"type": "string"}, "stream": {"type": "string"},
              "composition": {"type": "object", "additionalProperties": _n}, "T_C": _n}},
    "pool": {"type": "object", "additionalProperties": False, "properties": {
        "mode": {"enum": ["auto", "spill", "bund", "fixed"]}, "spill_rate_kg_s": {"type": "number", "exclusiveMinimum": 0},
        "bund_area_m2": {"type": "number", "exclusiveMinimum": 0}, "diameter_m": {"type": "number", "exclusiveMinimum": 0},
        "duration_s": {"type": "number", "exclusiveMinimum": 0}, "burning_rate_kg_m2s": {"type": "number", "exclusiveMinimum": 0},
        "centre": {"type": "object", "properties": {"E": _n, "N": _n}, "required": ["E", "N"]}}},
    "location": {"type": "object", "additionalProperties": False, "properties": {"E": _n, "N": _n, "bearing_deg": _n}},
    "ambient": {"type": "object"}, "wind": {"type": "object"}, "model": {"type": "object"}, "receptor": {"type": "object"},
    "thresholds_kW_m2": {"type": "array", "items": _n, "minItems": 1, "maxItems": 8},
    "distances_m": {"type": "array", "items": _n, "minItems": 1, "maxItems": 5},
    "receptors": {"type": "array", "maxItems": 20, "items": {"type": "object", "required": ["name", "E", "N"], "properties": {"name": {"type": "string"}, "E": _n, "N": _n, "z": _n}}},
    "exposure": {"type": "object"}, "time_series": {"type": "object"}}}
_V = Draft202012Validator(SCHEMA)
ASSUMPTIONS = [
    "Burning rate: Babrauskas tabulated values where the registry has them for every component, otherwise Burgess (heat of combustion over heat of vaporisation plus sensible heat).",
    "Pool diameter: steady burning pool for a continuous spill (burning rate x area = spill rate), limited by a bund if given, or a fixed diameter; no spreading dynamics, no pool on water.",
    "Flame: Thomas (1963) flame length (still air, or the wind form when the wind speed is non-zero) and AGA tilt; cylinder of the pool diameter (no flame drag).",
    "SEP: Mudan & Croce correlation for smoky hydrocarbon flames (E_max 140, E_s 20 kW/m2, s 0.12 1/m) unless a fixed SEP is given.",
    "Radiation: numerical view factor of the tilted cylinder with per-patch transmissivity tau = min(1, 2.02 (P_w X)^-0.09); point-source cross-check with F = 0.35.",
    "Time-varying fire follows the pool feed (rainout rate) with a quasi-steady pool; burn-out of the accumulated pool after the feed stops is not modelled.",
    "Dose = integral of q^(4/3) over the exposure window; TNO (Green Book) and Eisenberg lethality probits for unprotected people.",
]


def resolve(spec: dict, registry) -> dict:
    errs = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _V.iter_errors(spec)]
    if errs: raise ValueError("Schema errors:\n  " + "\n  ".join(errs))
    s = json.loads(json.dumps(spec)); applied = []
    apply_defaults(s, DEFAULTS, applied)
    st = read_json(s["source_term"], "source_term", "source-term") if s.get("source_term") else None
    ro = read_json(s["rainout"], "rainout", "rainout") if s.get("rainout") else None
    if ro and not st:
        raise ValueError("A rainout file needs its source_term file too")
    fl_file = None
    if s.get("fluid", {}).get("file"):
        fl_file = read_json(s["fluid"]["file"], "fluid", "fluid")
    if not ro and not fl_file and not s.get("fluid", {}).get("composition"):
        raise ValueError("Give the pool liquid: a rainout file, a fluid file stream (default F5) or a composition")
    if not ro and s["pool"].get("mode") in ("auto", "spill") and "spill_rate_kg_s" not in s["pool"] and "diameter_m" not in s["pool"] and "bund_area_m2" not in s["pool"]:
        raise ValueError("Without a rainout file give pool.spill_rate_kg_s, pool.bund_area_m2 or pool.diameter_m")
    up = {"source_term": st["meta"].get("results_sha256") if st else None, "rainout": ro["meta"].get("results_sha256") if ro else None,
          "fluid": fl_file["meta"].get("results_sha256") if fl_file else None}
    return {"spec": s, "st": st, "ro": ro, "fl": fl_file, "defaults_applied": applied, "input_sha256": sha([s, up])}


def pool_flame(m_sp, D_fixed, bund_A, mode, mpp, rho_v, fuel_LHV, env, model, centre, w_hat):
    """Returns flame dict (keys compatible with jetfire.q_at) or None."""
    if mode == "fixed" or (mode == "auto" and D_fixed):
        D = D_fixed
    else:
        D = math.sqrt(4 * m_sp / (math.pi * mpp)) if m_sp and m_sp > 0 else None
        if bund_A:
            Db = math.sqrt(4 * bund_A / math.pi)
            D = Db if D is None else min(D, Db)
    if not D or D <= 0:
        return None
    rho_a, uw = env["rho_air"], env["u_w"]
    fr = mpp / (rho_a * math.sqrt(G * D))
    ustar = uw / (G * mpp * D / rho_v) ** (1 / 3) if uw > 0 else 0.0
    if uw > 0:
        L = 55 * D * fr ** 0.67 * max(ustar, 1.0) ** -0.21; corr = "Thomas (wind)"
    else:
        L = 42 * D * fr ** 0.61; corr = "Thomas (still air)"
    cos_t = 1.0 if ustar < 1 else 1 / math.sqrt(ustar)
    theta = math.acos(cos_t)
    axis = np.array([w_hat[0] * math.sin(theta), w_hat[1] * math.sin(theta), math.cos(theta)])
    if model["sep"] == "fixed":
        SEP = model["sep_kW_m2"] * 1000
    else:
        SEP = (model["E_max_kW_m2"] * math.exp(-model["s_per_m"] * D) + model["E_s_kW_m2"] * (1 - math.exp(-model["s_per_m"] * D))) * 1000
    A = math.pi / 4 * D * D
    Q = mpp * A * fuel_LHV
    base = np.array([centre[0], centre[1], 1e-6])
    return {"D_m": D, "area_m2": A, "burning_rate_kg_m2s": mpp, "burn_mass_kg_s": mpp * A, "u_star": ustar, "L_m": L, "L_over_D": L / D,
            "tilt_deg": math.degrees(theta), "SEP_kW_m2": SEP / 1000, "Q_MW": Q / 1e6, "F_s_implied": SEP * (math.pi * D * L + A) / Q if Q > 0 else None,
            "flame_length_correlation": corr, "spill_limited": bool(m_sp and bund_A and D < math.sqrt(4 * bund_A / math.pi) - 1e-9) if bund_A else bool(m_sp),
            "base": base.tolist(), "axis": axis.tolist(), "tip": (base + L * axis).tolist(), "R_L_m": L, "W1_m": D, "W2_m": D, "L_B_m": L}


def point_source(fl, pts, env, F=0.35):
    c = np.array(fl["base"]) + 0.5 * fl["L_m"] * np.array(fl["axis"])
    d = np.linalg.norm(np.atleast_2d(pts) - c, axis=1)
    return F * fl["Q_MW"] * 1e6 * tau(env["Pw"], d) / (4 * math.pi * d * d) / 1000.0


def evaluate(res: dict, registry) -> dict:
    s, st, ro, flf = res["spec"], res["st"], res["ro"], res["fl"]
    env = environment(s["ambient"], s["wind"])
    pool, model = s["pool"], s["model"]
    warn, qa = [], []
    src = Source(st, registry, ro) if st else None
    loc = s.setdefault("location", {})
    rel = st["inputs"]["release"] if st else {}
    pos = rel.get("position") or {}
    loc.setdefault("E", pos.get("E", 0.0)); loc.setdefault("N", pos.get("N", 0.0)); loc.setdefault("bearing_deg", rel.get("bearing_deg", 90.0))
    b = math.radians(loc["bearing_deg"]); jet_h = np.array([math.sin(b), math.cos(b), 0.0])
    frm = s["wind"].get("from_deg")
    w_hat = jet_h if frm is None else -np.array([math.sin(math.radians(frm)), math.cos(math.radians(frm)), 0.0])
    wind_txt = "blowing along the release direction (default)" if frm is None else f"from {frm:g} deg"
    # ---- liquid ----
    if ro:
        hole_list = [h["hole_mm"] for h in ro["holes"] if ("holes_mm" not in s or h["hole_mm"] in s["holes_mm"])]
    else:
        hole_list = [None]
    views, holes_out = [], []
    for hm in hole_list:
        if ro:
            rh = next(h for h in ro["holes"] if h["hole_mm"] == hm)
            comp = rh["t0"].get("pool_composition_mol")
            T_pool = rh["t0"].get("pool_T_K")
            if not comp:
                warn.append(f"{hm:g} mm: no rainout at t = 0 - no pool fire"); continue
            dist_c = rh["t0"].get("pool_centre_m") or 0.0
            centre = pool.get("centre") and [pool["centre"]["E"], pool["centre"]["N"]] or [loc["E"] + dist_c * jet_h[0], loc["N"] + dist_c * jet_h[1]]
            liq_src = f"rainout {ro['meta']['rainout_id']} ({hm:g} mm hole), t = 0 pool feed"
        else:
            if flf:
                sid = s["fluid"].get("stream", "F5")
                stx = next((x for x in flf["streams"] if x["id"] == sid), None)
                if stx is None or stx["phase"] != "liquid":
                    raise ValueError(f"Fluid stream {sid} is not a hydrocarbon liquid stream")
                comp = stx["composition_mol"]; T_pool = stx["T_K"]; liq_src = f"fluid {flf['meta']['fluid_id']} stream {sid}"
            else:
                comp = s["fluid"]["composition"]; T_pool = None; liq_src = "user composition"
            centre = [pool["centre"]["E"], pool["centre"]["N"]] if pool.get("centre") else [loc["E"], loc["N"]]
        liq = Fluid(registry, {k: v for k, v in comp.items() if v > 0})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            br = liq.burning_rate()
            Tb, _, _ = liq.bubble_point_T(P_ATM)
        mpp = pool.get("burning_rate_kg_m2s") or br["m_inf_kg_m2s"]
        c = liq.combustion()
        if not c.get("combustible"):
            warn.append(f"{liq_src}: liquid not combustible"); continue
        LHV = c["LHV_MJ_kg_mixture"] * 1e6
        rho_v = P_ATM * liq.MW / 1000 / (8.314462618 * Tb)
        # ---- spill rate over time ----
        if ro:
            rs = rh["series"]; tl_t = rs["t_s"]; spill_t = rs["rainout_rate_kg_s"]
            m0 = rh["evaluations"][0]["rainout_fraction"] * rh["evaluations"][0]["rate_kg_s"]
        else:
            m0 = pool.get("spill_rate_kg_s"); dur = pool.get("duration_s", 3600.0)
            tl_t = [0.0, dur]; spill_t = [m0 or 0.0, m0 or 0.0]
        fl0 = pool_flame(m0, pool.get("diameter_m"), pool.get("bund_area_m2"), pool["mode"], mpp, rho_v, LHV, env, model, centre, w_hat)
        if fl0 is None:
            warn.append(f"{liq_src}: no pool (zero feed)"); continue
        levels = sorted(s["thresholds_kW_m2"]); zr = s["receptor"]["height_m"]; orient = s["receptor"]["orientation"]
        origin = np.array([centre[0], centre[1], 0.0])
        hdir = w_hat if fl0["tilt_deg"] > 0 else jet_h
        prof = axis_profile(fl0, env, orient, origin, hdir, zr, levels)
        reach = [v for v in list(prof["down"].values()) + list(prof["up"].values()) if v]
        half = 1.15 * max(reach + [fl0["L_m"] + fl0["D_m"], 10.0])
        xs, ys, qg = contour_grid(fl0, env, orient, origin, zr, levels, half)
        lines = contour_lines(xs, ys, qg, levels)
        perp = np.array([-hdir[1], hdir[0]])
        lat = {}
        for T, ls in lines.items():
            w_ = 0.0
            for ln in ls:
                a = np.asarray(ln) - origin[:2]
                if a.size: w_ = max(w_, float(np.max(np.abs(a @ perp))))
            lat[T] = w_ if ls else None
        pts_d = np.array([[origin[0] + d * hdir[0], origin[1] + d * hdir[1], zr] for d in s["distances_m"]])
        q_d = q_at(pts_d, fl0, env, orient); q_d_ps = point_source(fl0, pts_d, env)
        recs = s.get("receptors", [])
        pts_r = np.array([[r["E"], r["N"], r.get("z", zr)] for r in recs]) if recs else np.zeros((0, 3))
        q_r = q_at(pts_r, fl0, env, orient) if recs else []
        # ---- time series ----
        grid_t = sorted(set([float(x) for x in np.linspace(tl_t[0], tl_t[-1], min(s["time_series"]["max_points"], max(2, int((tl_t[-1] - tl_t[0]) // 10) + 1)))]))
        ts = {"t_s": [], "spill_kg_s": [], "D_m": [], "L_m": [], "SEP_kW_m2": [], "Q_MW": [], "q_d": [[] for _ in s["distances_m"]], "q_r": [[] for _ in recs]}
        for t in grid_t:
            m_t = float(np.interp(t, tl_t, spill_t))
            f_t = pool_flame(m_t, pool.get("diameter_m"), pool.get("bund_area_m2"), pool["mode"], mpp, rho_v, LHV, env, model, centre, w_hat) if m_t > 0 or pool.get("diameter_m") else None
            ts["t_s"].append(t); ts["spill_kg_s"].append(m_t)
            if f_t is None:
                for k in ("D_m", "L_m", "SEP_kW_m2", "Q_MW"): ts[k].append(0.0)
                for l_ in ts["q_d"] + ts["q_r"]: l_.append(0.0)
                continue
            for k, kk in (("D_m", "D_m"), ("L_m", "L_m"), ("SEP_kW_m2", "SEP_kW_m2"), ("Q_MW", "Q_MW")): ts[k].append(f_t[kk])
            allp = np.vstack([pts_d, pts_r]) if recs else pts_d
            qq = q_at(allp, f_t, env, orient, coarse=True)
            for i in range(len(s["distances_m"])): ts["q_d"][i].append(float(qq[i]))
            for i in range(len(recs)): ts["q_r"][i].append(float(qq[len(s["distances_m"]) + i]))
        t_i, t_e = s["exposure"]["t_ignition_s"], s["exposure"]["t_exposure_s"]
        dose_d = [rad.lethality(dose_window(ts["t_s"], ts["q_d"][i], t_i, t_e)) for i in range(len(s["distances_m"]))]
        dose_r = [rad.lethality(dose_window(ts["t_s"], ts["q_r"][i], t_i, t_e)) for i in range(len(recs))]
        Lth = 42 * fl0["D_m"] * (mpp / (env["rho_air"] * math.sqrt(G * fl0["D_m"]))) ** 0.61
        qa.append({"status": "info", "check": f"{liq_src}: burning rate", "detail": f"{mpp:.4f} kg/m2.s ({'user' if pool.get('burning_rate_kg_m2s') else br['method']})"})
        qa.append({"status": "info", "check": f"{liq_src}: flame length", "detail": f"{fl0['flame_length_correlation']} {fl0['L_m']:.1f} m; still-air Thomas {Lth:.1f} m; L/D {fl0['L_over_D']:.2f}"})
        if fl0["F_s_implied"] and not (0.1 <= fl0["F_s_implied"] <= 0.5):
            qa.append({"status": "warn", "check": f"{liq_src}: implied radiated fraction", "detail": f"SEP x flame area / heat release = {fl0['F_s_implied']:.2f} (outside 0.1-0.5)"})
        lab = f"{hm:g} mm hole" if hm is not None else "Pool"
        holes_out.append({"hole_mm": hm, "liquid_source": liq_src, "pool_T_K": T_pool, "liquid_composition_mol": comp, "liquid_LHV_MJ_kg": LHV / 1e6,
                          "flame": fl0, "profile": prof, "lateral_halfwidth_m": lat, "contours": lines,
                          "grid": {"x": xs.tolist(), "y": ys.tolist(), "q": np.round(qg, 4).tolist()},
                          "q_at_distances": [{"distance_m": d, "q_kW_m2": float(q), "q_point_source_kW_m2": float(p), "dose": dd}
                                             for d, q, p, dd in zip(s["distances_m"], q_d, q_d_ps, dose_d)],
                          "receptors": [{"name": r["name"], "q_kW_m2": float(q), "dose": dd} for r, q, dd in zip(recs, q_r, dose_r)],
                          "time_series": ts})
        # ---- report view ----
        names = {k: registry.resolve(k).name for k in comp}
        D_ = fl0
        th = [lab_ for lab_ in levels]
        kp = [{"k": "Pool diameter", "v": D_["D_m"], "u": "m", "n": f"{'spill / burning balance' if pool['mode'] in ('auto', 'spill') and not pool.get('diameter_m') else pool['mode']}"},
              {"k": "Burning rate", "v": mpp, "u": "kg/m²s", "n": "Babrauskas / Burgess" if not pool.get("burning_rate_kg_m2s") else "user"},
              {"k": "Flame length", "v": D_["L_m"], "u": "m", "n": f"tilt {D_['tilt_deg']:.0f}° · {D_['flame_length_correlation']}"},
              {"k": "SEP", "v": D_["SEP_kW_m2"], "u": "kW/m²", "n": f"heat release {D_['Q_MW']:.1f} MW"},
              {"k": f"Distance to {12.5 if 12.5 in levels else levels[0]:g} kW/m²", "v": prof["down"].get(f"{12.5 if 12.5 in levels else levels[0]:g}") or "–", "u": "m", "n": "downwind from pool centre"}]
        secs = [
            {"type": "table", "title": "Distances to radiation levels", "full": True, "desc": f"From the pool centre at {zr:g} m receptor height: downwind (flame tilt direction), upwind and largest half-width of each contour.",
             "cols": ["Level (kW/m²)", "Downwind (m)", "Upwind (m)", "Max half-width (m)"], "num": [True] * 4,
             "rows": [[t, prof["down"].get(f"{t:g}"), prof["up"].get(f"{t:g}"), lat.get(f"{t:g}")] for t in levels]},
            profile_chart(prof["x_m"], prof["q_down"], prof["q_up"], levels, [(d["distance_m"], d["q_kW_m2"]) for d in holes_out[-1]["q_at_distances"]],
                          tip=None, desc="Incident flux downwind and upwind of the pool centre; dashed lines = radiation levels.", down_label="Downwind", up_label="Upwind"),
            {"type": "table", "title": "Pool and flame", "cols": ["Quantity", "Value"], "num": [False, True], "rows": [
                ["Liquid source", liq_src], ["Pool temperature (°C)", None if T_pool is None else T_pool - 273.15], ["Liquid LHV (MJ/kg)", LHV / 1e6],
                ["Feed / spill rate at t = 0 (kg/s)", m0], ["Pool diameter (m)", D_["D_m"]], ["Pool area (m²)", D_["area_m2"]],
                ["Burning rate (kg/m²s)", mpp], ["Mass burning (kg/s)", D_["burn_mass_kg_s"]], ["Dimensionless wind speed u*", D_["u_star"]],
                ["Flame length (m)", D_["L_m"]], ["Tilt from vertical (deg)", D_["tilt_deg"]], ["SEP (kW/m²)", D_["SEP_kW_m2"]], ["Heat release (MW)", D_["Q_MW"]],
                ["Implied radiated fraction", D_["F_s_implied"]]]},
            plan_chart(holes_out[-1]["grid"], levels, outline=_footprint(D_), receptors=[(r["name"], r["E"], r["N"]) for r in recs], origin=origin,
                       title="Plan view - radiation contours", desc=f"Incident flux at {zr:g} m height (local E/N, m); orange = flame footprint (pool + tilted flame).",
                       zmax=D_["SEP_kW_m2"]),
            {"type": "table", "title": "Radiation at the reporting distances", "desc": f"Downwind from the pool centre; dose over {t_e:g} s from {t_i:g} s.",
             "cols": ["Distance (m)", "Flux (kW/m²)", "Point source (kW/m²)", "Dose (tdu)", "Lethality TNO", "Lethality Eisenberg"], "num": [True] * 6,
             "rows": [[d["distance_m"], d["q_kW_m2"], d["q_point_source_kW_m2"], d["dose"]["tdu"], pct(d["dose"]["P_tno"]), pct(d["dose"]["P_eisenberg"])] for d in holes_out[-1]["q_at_distances"]]},
            {"type": "table", "title": "Receptors", "desc": "Flux at t = 0 and dose over the exposure window." if recs else "No receptors given.",
             "cols": ["Receptor", "E (m)", "N (m)", "Flux (kW/m²)", "Dose (tdu)", "Lethality TNO", "Lethality Eisenberg"], "num": [False] + [True] * 6,
             "rows": [[r["name"], r["E"], r["N"], x["q_kW_m2"], x["dose"]["tdu"], pct(x["dose"]["P_tno"]), pct(x["dose"]["P_eisenberg"])] for r, x in zip(recs, holes_out[-1]["receptors"])]},
            time_chart(ts["t_s"], [("Pool diameter (m)", ts["D_m"]), ("Flame length (m)", ts["L_m"])], "Fire over time",
                       "Quasi-steady pool following the feed rate.", "m", log=False, y2=("SEP (kW/m²)", ts["SEP_kW_m2"])),
            time_chart(ts["t_s"], [(f"{d:g} m", ts["q_d"][i]) for i, d in enumerate(s["distances_m"])] + [(r["name"], ts["q_r"][i]) for i, r in enumerate(recs)],
                       "Radiation over time", "Flux at the reporting distances and receptors; band = exposure window.", "kW/m²", band=(t_i, t_i + t_e)),
            {"type": "table", "title": "Pool liquid composition", "cols": ["Component", "mol%"], "num": [False, True],
             "rows": [[names[k], 100 * v] for k, v in sorted(comp.items(), key=lambda kv: -kv[1]) if v > 1e-6]},
        ]
        views.append({"label": lab, "kpis": kp, "sections": secs})
    if not holes_out:
        raise ValueError("No pool fire could be formed (no rainout / zero feed). " + "; ".join(warn))
    if s["wind"]["speed_m_s"] == 0:
        warn.append("Wind speed 0: still-air flame (vertical)")
    res_out = {"schema": "pool_fire", "schema_version": "1.0",
               "meta": {"engine": f"ps_conseq {ps_conseq.__version__}", "poolfire_id": s["poolfire_id"], "title": s.get("title", ""), "input_sha256": res["input_sha256"],
                        "registry": registry.stamp(), "upstream": {k: v for k, v in (("source term", st and st["meta"].get("results_sha256")),
                                                                                      ("rainout", ro and ro["meta"].get("results_sha256")),
                                                                                      ("fluid", flf and flf["meta"].get("results_sha256"))) if v}},
               "inputs": s, "defaults_applied": res["defaults_applied"], "environment": {**{k: env[k] for k in ("rho_air", "Pw")}, "wind": wind_txt},
               "pools": holes_out, "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS}
    res_out["report"] = {"eyebrow": "Process Safety · Pool Fire", "title": f"Pool fire {s['poolfire_id']}", "subtitle": s.get("title", ""),
                         "file_stem": f"{s['poolfire_id']}_poolfire", "view_label": "Pool", "default_view": min(1, len(views) - 1),
                         "badges": [["Wind", f"{s['wind']['speed_m_s']:g} m/s, {wind_txt}"], ["Ambient", f"{s['ambient']['T_C']:g} °C, RH {s['ambient']['RH_pct']:g}%"],
                                    ["SEP model", model["sep"]], ["Receptor", f"{s['receptor']['height_m']:g} m, {s['receptor']['orientation']}"], ["Engine", res_out["meta"]["engine"]]],
                         "views": views,
                         "common": [qa_section(res_out), inputs_section(res_out, [(d["field"], d["value"], d["field"]) for d in res["defaults_applied"]]), assumptions_section(res_out)]}
    return res_out


def _footprint(fl):
    c = np.array(fl["base"][:2]); r = fl["D_m"] / 2
    a = np.array(fl["axis"][:2]); tip = c + fl["L_m"] * a
    ang = np.linspace(0, 2 * math.pi, 49)
    xs = list(c[0] + r * np.cos(ang)) + [None] + list(tip[0] + r * np.cos(ang))
    ys = list(c[1] + r * np.sin(ang)) + [None] + list(tip[1] + r * np.sin(ang))
    return [[None if v is None else float(v) for v in xs], [None if v is None else float(v) for v in ys]]
