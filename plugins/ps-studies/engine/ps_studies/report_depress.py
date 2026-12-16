"""Report spec for depressurisation-check (rendered by templates/generic.html)."""
from __future__ import annotations

import json

import numpy as np

S = ["--s1", "--s2", "--s3", "--s4", "--s5", "--s6"]


def _f(v, d=1):
    return "–" if v is None else f"{v:,.{d}f}"


def _line(x, y, name, c, dash=None, yaxis=None):
    t = {"type": "scatter", "mode": "lines", "x": x, "y": y, "name": name, "line": {"color": c, "width": 2}}
    if dash: t["line"]["dash"] = dash
    if yaxis: t["yaxis"] = yaxis
    return t


def build_report(out: dict) -> dict:
    s, m, sm, se = out["inputs"], out["meta"], out["summary"], out["series"]
    v, bd = s["vessel"], s["blowdown"]
    t = [x / 60 for x in se["t_s"]]
    tt = sm["t_target_min"]
    vline = [{"type": "line", "xref": "x", "yref": "paper", "x0": tt, "x1": tt, "y0": 0, "y1": 1, "line": {"color": "--crit", "width": 1.5, "dash": "dot"}}]
    kpis = [{"k": "BDV orifice", "v": sm["orifice_mm"], "u": "mm"},
            {"k": f"P at {tt:.1f} min", "v": None if sm["P_at_target_barg"] is None else round(sm["P_at_target_barg"], 2), "u": f"barg (target {sm['target_barg']:.2f})"},
            {"k": "Peak rate", "v": round(sm["peak_rate_kg_s"], 2), "u": "kg/s"},
            {"k": "Min fluid T", "v": round(sm["min_T_fluid_C"], 1), "u": "C"}]
    if sm["max_T_wall_C"] is not None:
        kpis.append({"k": "Max wall T", "v": round(sm["max_T_wall_C"]), "u": "C"})
    if sm["rupture"]:
        kpis.append({"k": "Rupture", "v": round(sm["rupture"]["t_s"] / 60, 1), "u": f"min ({sm['rupture']['node']})"})
    sec = [{"type": "table", "title": "Acceptance", "cols": ["Rule", "Check", "Value", "Status"],
            "rows": [[a["rule"], a["check"], a["value"], a["status"].upper()] for a in out["acceptance"]]},
           {"type": "chart", "title": "Vessel pressure", "traces": [_line(t, se["P_barg"], "Pressure", S[0])] +
            [{"type": "scatter", "mode": "markers", "x": [tt], "y": [sm["target_barg"]], "name": "Target", "marker": {"color": "--crit", "size": 10, "symbol": "x"}}],
            "layout": {"x": {"title": "Time (min)"}, "y": {"title": "Pressure (barg)"}}, "shapes": vline},
           {"type": "chart", "title": "Release rate and heat input", "traces": [_line(t, se["rate_kg_s"], "Rate (kg/s)", S[1]), _line(t, se["Q_kW"], "Heat to fluid (kW)", S[2], "dash", "y2")],
            "layout": {"x": {"title": "Time (min)"}, "y": {"title": "Rate (kg/s)"}, "y2": {"title": "Heat (kW)"}}},
           {"type": "chart", "title": "Fluid temperature and liquid level", "traces": [_line(t, se["T_C"], "Fluid T (C)", S[3]), _line(t, se["level_m"], "Level (m)", S[4], "dot", "y2")],
            "layout": {"x": {"title": "Time (min)"}, "y": {"title": "Temperature (C)"}, "y2": {"title": "Level (m)"}}},
           {"type": "chart", "title": "Inventory", "traces": [_line(t, se["m_kg"], "Total (kg)", S[0]), _line(t, se["m_liq_kg"], "Liquid (kg)", S[1], "dash")],
            "layout": {"x": {"title": "Time (min)"}, "y": {"title": "Mass (kg)"}}}]
    if se["walls"]:
        tr, tr2 = [], []
        for i, (k, w) in enumerate(se["walls"].items()):
            tr.append(_line(t, w["T_C"], k, S[i % 6]))
            tr2.append(_line(t, w["stress_MPa"], f"Stress - {k}", S[i % 6]))
            if any(a is not None for a in w["allow_MPa"]):
                tr2.append(_line(t, w["allow_MPa"], f"Allowable - {k}", S[i % 6], "dash"))
        sec.append({"type": "chart", "title": "Wall temperatures", "traces": tr, "layout": {"x": {"title": "Time (min)"}, "y": {"title": "Wall T (C)"}}})
        sec.append({"type": "chart", "title": "Wall stress vs allowable", "traces": tr2, "layout": {"x": {"title": "Time (min)"}, "y": {"title": "MPa"}}})
    fl = out.get("flare")
    if fl:
        c, a = fl["chamberlain"], fl["api521"]
        sec.append({"type": "chart", "title": f"Flare radiation at grade (stack {fl['stack_height_m']:g} m, wind {fl['wind_m_s']:g} m/s, peak {fl['peak_rate_kg_s']:.2f} kg/s)",
                    "traces": [_line(c["x_m"], c["q_kW_m2"], "Chamberlain", S[0]), _line(a["x_m"], a["q_kW_m2"], "API 521 point source", S[1], "dash")],
                    "layout": {"x": {"title": "Downwind distance from stack (m)"}, "y": {"title": "Flux at grade (kW/m2)"}}})
        if c.get("plan"):
            g = c["plan"]; qg = np.asarray(g["q"], float)
            tr = [{"type": "heatmap", "x": g["x"], "y": g["y"], "z": np.log10(np.maximum(qg, 1e-2)).round(4).tolist(), "zmin": -1,
                   "zmax": float(np.log10(max(qg.max(), 1.0))),
                   "colorscale": [[0, "--surface"], [0.35, "#fde3c8"], [0.6, "#f6a364"], [0.8, "#e0582c"], [1, "#8e1e10"]],
                   "colorbar": {"title": {"text": "kW/m2"}, "tickvals": [-1, 0, 1, 2], "ticktext": ["0.1", "1", "10", "100"], "thickness": 10}, "hoverinfo": "skip"}]
            for i, L in enumerate(sorted(c["distances_m"], key=float)):
                if float(L) < qg.max():
                    tr.append({"type": "contour", "x": g["x"], "y": g["y"], "z": g["q"], "showscale": False, "name": f"{L} kW/m2",
                               "contours": {"start": float(L), "end": float(L), "size": 1, "coloring": "none", "showlabels": True},
                               "line": {"color": S[i % 6], "width": 2}, "hoverinfo": "skip", "showlegend": True})
            tr.append({"type": "scatter", "mode": "markers", "x": [0], "y": [0], "name": "Flare stack", "marker": {"symbol": "x", "size": 11, "color": "--ink"}})
            sec.append({"type": "chart", "title": f"Flare radiation at grade - plan view (Chamberlain, wind along +x)", "traces": tr, "square": True, "full": True,
                        "desc": "Thresholds above the maximum flux at grade are not drawn.",
                        "layout": {"x": {"title": "Downwind (m)"}, "y": {"title": "Crosswind (m)"}}})
        lv = sorted(c["distances_m"], key=float)
        sec.append({"type": "table", "title": "Flare: distances at grade and minimum stack height", "cols": ["Item", "Chamberlain", "API 521"],
                    "rows": [["Max flux at grade (kW/m2)", round(c["max_grade_kW_m2"], 2), round(a["max_grade_kW_m2"], 2)]] +
                            [[f"Distance to {L} kW/m2 (m)", _f(c["distances_m"][L]), _f(a["distances_m"].get(L))] for L in lv] +
                            [[f"Min stack height for {fl['grade_limit_kW_m2']:g} kW/m2 at grade (m)", _f(fl["min_stack_height_m"]["chamberlain"], 0), _f(fl["min_stack_height_m"]["api521"], 0)],
                             ["Flame length (m)", round(c["flame"]["L_B_m"], 1), round(a["L_m"], 1)],
                             ["Tip diameter / velocity", f"{fl['tip']['d_m'] * 1000:.0f} mm, {fl['tip']['u_m_s']:.0f} m/s (Mach {fl['tip']['mach']:.2f})", ""]]})
    ds = {d["field"] for d in out["defaults_applied"]}
    flat = []

    def walk(d, p=()):
        for k, val in d.items():
            if isinstance(val, dict) and k != "composition":
                walk(val, p + (k,))
            else:
                f = ".".join(p + (k,))
                flat.append([f, val if not isinstance(val, (list, dict)) else json.dumps(val), "default" if f in ds else "user"])
    walk(s)
    common = [{"type": "qa", "title": "Quality checks", "items": out["qa"], "warnings": out["warnings"]},
              {"type": "list", "title": "Notes", "items": out["notes"] or ["–"]},
              {"type": "table", "title": "Inputs and defaults", "cols": ["Field", "Value", "Tag"], "rows": flat},
              {"type": "list", "title": "Method and assumptions", "items": out["assumptions"], "full": True}]
    banners = [f"Fluid: {m['fluid_label']}"] if "PRESET" in m["fluid_label"] else []
    mode = {"empirical": "API 521 empirical fire", "analytical": "Analytical fire (Stefan-Boltzmann)", "none": "No fire"}[s["fire"]["mode"]]
    return {"eyebrow": "Process Safety · Depressurisation check", "title": f"Depressurisation {m['study_id']}", "subtitle": m.get("title", ""),
            "badges": [["Vessel", v.get("tag", "–")], ["Fire", mode], ["BDV", f"{sm['orifice_mm']:g} mm, opens {bd['opens_s']:g} s"],
                       ["Result", sm["acceptance_overall"].upper()], ["Engine", m["engine"]]],
            "banners": banners, "file_stem": f"{m['study_id']}_depress", "view_label": "Case", "default_view": 0,
            "views": [{"label": m["study_id"], "kpis": kpis, "sections": sec}], "common": common}
