"""Report sections shared by the radiation skills (pool fire, fireball, jet fire API 521)."""
from __future__ import annotations

import numpy as np

from .common import SERIES, level_lines, LEVEL_COLOURS


def profile_chart(x, q_down, q_up, levels, marks=None, tip=None, title="Radiation vs distance", desc="", unit="kW/m²",
                  down_label="Downstream", up_label="Upstream"):
    tr = [{"type": "scatter", "mode": "lines", "x": x, "y": q_down, "name": down_label, "line": {"color": "--s2", "width": 2.4}}]
    if q_up is not None:
        tr.append({"type": "scatter", "mode": "lines", "x": x, "y": q_up, "name": up_label, "line": {"color": "--s1", "width": 1.8, "dash": "dash"}})
    if marks:
        tr.append({"type": "scatter", "mode": "markers", "x": [m[0] for m in marks], "y": [max(m[1], 1e-3) for m in marks], "name": "Reporting distances",
                   "marker": {"symbol": "diamond", "size": 9, "color": "--ink"}})
    shapes, ann = level_lines(levels, unit)
    if tip:
        shapes.append({"type": "line", "x0": tip, "x1": tip, "yref": "paper", "y0": 0, "y1": 1, "line": {"color": "--muted", "width": 1, "dash": "dash"}})
    return {"type": "chart", "title": title, "desc": desc, "traces": tr, "shapes": shapes, "annotations": ann,
            "layout": {"x": {"title": "Distance (m)", "rangemode": "tozero"}, "y": {"title": f"Incident flux ({unit})", "log_toggle": True, "floor": 1e-2}}}


def plan_chart(grid, levels, outline=None, receptors=None, origin=None, title="Plan view", desc="", unit="kW/m²", zmax=None):
    q = np.asarray(grid["q"], float)
    z = np.log10(np.maximum(q, 1e-2)).round(4).tolist()
    tr = [{"type": "heatmap", "x": grid["x"], "y": grid["y"], "z": z, "zmin": -1, "zmax": float(np.log10(max(zmax or q.max(), 1.0))),
           "colorscale": [[0, "--surface"], [0.35, "#fde3c8"], [0.6, "#f6a364"], [0.8, "#e0582c"], [1, "#8e1e10"]],
           "colorbar": {"title": {"text": unit}, "tickvals": [-1, 0, 1, 2, 3], "ticktext": ["0.1", "1", "10", "100", "1000"], "thickness": 10},
           "hoverinfo": "skip"}]
    for i, t in enumerate(levels):
        c = LEVEL_COLOURS[i % len(LEVEL_COLOURS)]
        tr.append({"type": "contour", "x": grid["x"], "y": grid["y"], "z": grid["q"], "showscale": False, "name": f"{t:g} {unit}",
                   "contours": {"start": t, "end": t, "size": 1, "coloring": "none", "showlabels": True}, "line": {"color": c, "width": 2},
                   "hoverinfo": "skip", "showlegend": True})
    if outline:
        tr.append({"type": "scatter", "mode": "lines", "x": outline[0], "y": outline[1], "name": "Flame footprint", "line": {"color": "--s2", "width": 2}})
    if origin is not None:
        tr.append({"type": "scatter", "mode": "markers", "x": [origin[0]], "y": [origin[1]], "name": "Source", "marker": {"symbol": "x", "size": 11, "color": "--ink"}})
    if receptors:
        tr.append({"type": "scatter", "mode": "markers+text", "x": [r[1] for r in receptors], "y": [r[2] for r in receptors],
                   "text": [r[0] for r in receptors], "textposition": "top center", "name": "Receptors", "marker": {"size": 10, "color": "--s1", "symbol": "square"}})
    return {"type": "chart", "title": title, "desc": desc, "traces": tr, "square": True, "full": True,
            "layout": {"x": {"title": "East (m)"}, "y": {"title": "North (m)"}}}


def time_chart(t, series, title, desc, ytitle, log=True, band=None, y2=None):
    tr = []
    for i, (name, ys) in enumerate(series):
        tr.append({"type": "scatter", "mode": "lines", "x": t, "y": ys, "name": name, "line": {"color": SERIES[i % 6], "width": 2}})
    if y2:
        tr.append({"type": "scatter", "mode": "lines", "x": t, "y": y2[1], "name": y2[0], "yaxis": "y2", "line": {"color": "--s2", "width": 2, "dash": "dash"}})
    shapes = []
    if band:
        shapes.append({"type": "rect", "yref": "paper", "y0": 0, "y1": 1, "x0": band[0], "x1": band[1], "fillcolor": "--band", "line": {"width": 0}, "layer": "below"})
    lay = {"x": {"title": "Time (s)"}, "y": {"title": ytitle, "log_toggle": log, "rangemode": "tozero", "floor": 1e-3}, "hovermode": "x unified"}
    if y2: lay["y2"] = {"title": y2[0]}
    return {"type": "chart", "title": title, "desc": desc, "traces": tr, "shapes": shapes, "layout": lay}


def pct(p):
    return None if p is None else ("<0.1%" if p < 0.001 else f"{100 * p:.1f}%")
