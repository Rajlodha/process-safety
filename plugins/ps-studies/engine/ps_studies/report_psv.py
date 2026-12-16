"""Report spec for psv-fire-case (rendered by templates/generic.html through ps_conseq.common.write_generic)."""
from __future__ import annotations

import json


def _f(v, d=1):
    return "–" if v is None else f"{v:,.{d}f}"


def build_report(out: dict) -> dict:
    s, m, sm = out["inputs"], out["meta"], out["summary"]
    v = s["vessel"]
    basis_label = {"differential_vaporisation": "Differential vaporisation of the vessel liquid",
                   "pseudo_latent": "Supercritical relief - pseudo latent heat",
                   "gas_filled_unwetted": "Gas-filled vessel - API 521 unwetted-wall equation"}[sm["basis"]]
    kpis = [{"k": "Relief load", "v": round(sm["W_kg_h"]), "u": "kg/h"},
            {"k": "Required area", "v": round(sm["A_required_mm2"], 1), "u": "mm2"},
            {"k": "API 526 orifice", "v": sm["orifice"]["label"], "u": f"{sm['orifice']['A_mm2']:.0f} mm2 each"},
            {"k": "Relieving pressure", "v": round(sm["P1_bara"], 2), "u": "bara"}]
    if sm["Q_MW"] is not None:
        kpis += [{"k": "Wetted area", "v": round(sm["A_wetted_m2"], 2), "u": "m2"}, {"k": "Fire heat input", "v": round(sm["Q_MW"], 3), "u": "MW"}]
    if sm.get("latent_kJ_kg"):
        kpis.append({"k": "Latent heat (governing)", "v": round(sm["latent_kJ_kg"], 1), "u": "kJ/kg"})
    res_rows = [["Basis", basis_label, ""],
                ["Vessel", f"{v['orientation']}, ID {v['id_m']:g} m" + (f" x {v.get('length_tt_m', 0):g} m T-T" if v['orientation'] != 'sphere' else "") + f", {v.get('head', '')}", ""],
                ["Liquid level", _f(out["vessel"]["level_m"], 2), "m"], ["Fire height limit above vessel bottom", _f(out["vessel"]["fire_height_limit_m"], 2), "m"],
                ["Wetted area A_w", _f(sm["A_wetted_m2"], 2), "m2"], ["Exposed area (gas-filled basis)", _f(sm["A_exposed_m2"], 2), "m2"],
                ["Environment factor F", _f(sm["F"], 3), out["vessel"]["F_note"]],
                ["Heat input Q", _f(sm["Q_MW"], 3) if sm["Q_MW"] is not None else "–", "MW"],
                ["Relieving pressure P1", _f(sm["P1_bara"], 2), "bara"], ["Back pressure P2", _f(sm["P2_bara"], 2), "bara"],
                ["Relief temperature", _f(sm["T_relief_C"], 1), "C"], ["Relief vapour MW", _f(sm["MW"], 2), "g/mol"],
                ["Z", _f(sm["Z"], 3), ""], ["k (Cp/Cv)", _f(sm["k"], 3), s["relief"]["k_basis"]],
                ["Latent heat used", _f(sm["latent_kJ_kg"], 1) if sm.get("latent_kJ_kg") else "–", "kJ/kg"],
                ["Relief load W", _f(sm["W_kg_h"], 0), "kg/h"], ["Flow regime", sm["flow"], ""],
                ["Required effective area", _f(sm["A_required_mm2"], 1), "mm2"],
                ["Selected orifice (API 526)", sm["orifice"]["label"], f"{sm['orifice']['A_mm2']:.1f} mm2"]]
    if sm.get("hem") and sm["hem"].get("A_mm2"):
        res_rows.append(["HEM cross-check area", _f(sm["hem"]["A_mm2"], 1), f"mm2 (G {sm['hem']['G_kg_m2_s']:.0f} kg/m2 s)"])
    sections = [{"type": "table", "title": "Relief load and orifice", "cols": ["Item", "Value", "Unit / note"], "rows": res_rows}]
    st = out["steps"]
    if sm["basis"] != "gas_filled_unwetted" and len(st) > 1:
        x = [r["T_K"] - 273.15 for r in st]
        xt = "Relief temperature (C)"
        if sm["basis"] == "differential_vaporisation":
            x = [r["vaporised_frac"] * 100 for r in st]; xt = "Liquid vaporised (mol %)"
        sections.append({"type": "chart", "title": "Required orifice area and relief load along the relief path",
                         "traces": [{"type": "scatter", "mode": "lines", "x": x, "y": [r["A_mm2"] for r in st], "name": "Area (mm2)", "line": {"color": "--s1", "width": 2}},
                                    {"type": "scatter", "mode": "lines", "x": x, "y": [r["W_kg_h"] for r in st], "name": "Load (kg/h)", "yaxis": "y2", "line": {"color": "--s2", "width": 2, "dash": "dash"}}],
                         "layout": {"x": {"title": xt}, "y": {"title": "Required area (mm2)"}, "y2": {"title": "Relief load (kg/h)"}}})
        sections.append({"type": "chart", "title": "Latent heat and vapour molar mass",
                         "traces": [{"type": "scatter", "mode": "lines", "x": x, "y": [r["latent_J_kg"] / 1000 for r in st], "name": "Latent (kJ/kg)", "line": {"color": "--s3", "width": 2}},
                                    {"type": "scatter", "mode": "lines", "x": x, "y": [r["MW"] for r in st], "name": "MW (g/mol)", "yaxis": "y2", "line": {"color": "--s4", "width": 2, "dash": "dot"}}],
                         "layout": {"x": {"title": xt}, "y": {"title": "Latent heat (kJ/kg)"}, "y2": {"title": "MW (g/mol)"}}})
        n = len(st); gi = max(range(n), key=lambda i: st[i]["A_mm2"])
        keep = sorted(set(range(0, n, max(1, n // 24))) | {n - 1, gi})
        sections.append({"type": "table", "title": f"Relief path steps ({len(keep)} of {n}; governing step = largest area; all steps in the JSON)", "cols": [xt, "T (C)", "Latent (kJ/kg)", "MW", "Z", "k", "W (kg/h)", "Area (mm2)"],
                         "rows": [[round(a, 2), round(r["T_K"] - 273.15, 1), round(r["latent_J_kg"] / 1000, 1), round(r["MW"], 2), round(r["Z"], 3), round(r["k"], 3),
                                   round(r["W_kg_h"]), round(r["A_mm2"], 1)] for a, r in ((x[i], st[i]) for i in keep)], "num": True})
    ds = {d["field"] for d in out["defaults_applied"]}
    flat = []

    def walk(d, p=()):
        for k, val in d.items():
            if isinstance(val, dict) and k not in ("composition",):
                walk(val, p + (k,))
            else:
                f = ".".join(p + (k,))
                flat.append([f, val if not isinstance(val, (list, dict)) else json.dumps(val), "default" if f in ds else "user"])
    walk(s)
    common = [{"type": "qa", "title": "Quality checks", "items": out["qa"], "warnings": out["warnings"]},
              {"type": "list", "title": "Notes", "items": out["notes"] or ["–"]},
              {"type": "table", "title": "Inputs and defaults", "cols": ["Field", "Value", "Tag"], "rows": flat},
              {"type": "list", "title": "Method and assumptions", "items": out["assumptions"], "full": True}]
    banners = []
    if "PRESET" in m["fluid_label"]:
        banners.append(f"Fluid: {m['fluid_label']}")
    if sm["basis"] == "pseudo_latent":
        banners.append("Supercritical / near-critical relief - pseudo latent heat method; confirm with a dynamic calculation.")
    return {"eyebrow": "Process Safety · PSV fire case", "title": f"PSV fire case {m['study_id']}", "subtitle": m.get("title", ""),
            "badges": [["Vessel", v.get("tag", "–")], ["MAWP", f"{v['mawp_barg']:g} barg"], ["Set", f"{s['relief']['set_barg']:g} barg"],
                       ["Basis", basis_label], ["Engine", m["engine"]]],
            "banners": banners, "file_stem": f"{m['study_id']}_psv_fire", "view_label": "Case", "default_view": 0,
            "views": [{"label": m["study_id"], "kpis": kpis, "sections": sections}], "common": common}
