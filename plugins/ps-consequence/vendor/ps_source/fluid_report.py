"""Fluid definition outputs: <id>_fluid.json (master), interactive HTML, Excel (H&MB layout), PDF."""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill

from .report import TPL, _clean, _pdf, _plotly_js, _table, HDR, BODY, MUTED, F, LINE

P_ATM = 101325.0
GRP = PatternFill("solid", fgColor="DCE6F1")


def _css() -> str:
    t = (TPL / "report.html").read_text(encoding="utf-8")
    return re.search(r"<style>(.*?)</style>", t, re.S).group(1)


def write_fluid_outputs(res: dict, folder: Path, formats: list[str]) -> list[Path]:
    folder.mkdir(parents=True, exist_ok=True)
    res = _clean(res)
    fid = res["meta"]["fluid_id"]
    res["meta"]["results_sha256"] = hashlib.sha256(json.dumps(res, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    out = []
    if "json" in formats:
        p = folder / f"{fid}_fluid.json"; p.write_text(json.dumps(res, indent=1, sort_keys=True), encoding="utf-8"); out.append(p)
    html_path = None
    if "html" in formats or "pdf" in formats:
        html = (TPL / "fluid.html").read_text(encoding="utf-8")
        data = json.dumps(res, separators=(",", ":")).replace("</", "<\\/")
        html = html.replace("/*__CSS__*/", _css(), 1).replace("/*__PLOTLY__*/", _plotly_js(), 1).replace("/*__DATA__*/", data, 1)
        html_path = folder / f"{fid}_fluid_report.html"; html_path.write_text(html, encoding="utf-8")
        if "html" in formats: out.append(html_path)
    if "xlsx" in formats:
        p = folder / f"{fid}_fluid.xlsx"; _xlsx(res, p); out.append(p)
    if "pdf" in formats:
        p = folder / f"{fid}_fluid_report.pdf"
        if _pdf(html_path, p): out.append(p)
    return out


def _name_map(res):
    return {r["id"]: r["name"] for r in res["check_table"] if r.get("id")}


def _xlsx(res: dict, path: Path):
    wb = Workbook(); m = res["meta"]; S = res["streams"]; nm = _name_map(res)
    ws = wb.active; ws.title = "Summary"
    ws.cell(1, 1, f"Fluid definition - {m['fluid_id']}").font = Font(name=F, bold=True, size=14)
    c0 = res["conditions"]; fl = res.get("flash_1atm") or {}; f0 = S[0]
    rows = [("Title", m.get("title", "")), ("Status", m["status"]), ("Preset", m.get("preset") or "-"), ("Source", m.get("source") or "-"),
            ("Pressure (barg)", (c0["P_Pa"] - P_ATM) / 1e5), ("Temperature (C)", c0["T_K"] - 273.15), ("Phase at P, T", c0["phase"]),
            ("Liquid at P, T (wt%)", 100 * c0["liquid_mass_fraction"]),
            ("Dew point at P (C)", f0["dew_point_K"] - 273.15 if f0.get("dew_point_K") else "-"),
            ("Bubble point at P (C)", f0["bubble_point_K"] - 273.15 if f0.get("bubble_point_K") else "-"),
            ("Flash to 1 atm: temperature (C)", fl["T_K"] - 273.15 if fl.get("T_K") else "-"),
            ("Flash to 1 atm: liquid remaining (mol%)", 100 * (1 - fl["vapour_mole_fraction"]) if fl.get("T_K") else "-"),
            ("Engine", m["engine"]), ("Registry", f"{m['registry']['version']} ({m['registry']['fingerprint_sha256'][:12]})"),
            ("Input SHA-256", m["input_sha256"]), ("Results SHA-256", m.get("results_sha256", ""))]
    for i, (a, b) in enumerate(rows, 3):
        ws.cell(i, 1, a).font = Font(name=F, bold=True, size=10); c = ws.cell(i, 2, b); c.font = BODY
        if isinstance(b, float): c.number_format = "0.00"
    ws.column_dimensions["A"].width = 40; ws.column_dimensions["B"].width = 70
    # Streams (H&MB layout)
    sh = wb.create_sheet("Streams")
    hdr = ["Property"] + [f"{s['id']}  {s['name']}" for s in S]
    for j, h in enumerate(hdr, 1):
        c = sh.cell(1, j, h); c.fill, c.font = HDR; c.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    sh.row_dimensions[1].height = 48
    r = 2

    def grp(t):
        nonlocal r
        for j in range(1, len(hdr) + 1):
            sh.cell(r, j).fill = GRP
        sh.cell(r, 1, t).font = Font(name=F, bold=True, size=10); r += 1

    def row(lab, fn, fmt="0.000"):
        nonlocal r
        sh.cell(r, 1, lab).font = BODY
        for j, s in enumerate(S, 2):
            v = fn(s)
            c = sh.cell(r, j, v if v is not None else "-"); c.font = BODY; c.border = LINE
            if isinstance(v, (int, float)): c.number_format = fmt
            c.alignment = Alignment(horizontal="right")
        r += 1
    grp("Conditions")
    row("Phase", lambda s: s["phase"]); row("Pressure (barg)", lambda s: (s["P_Pa"] - P_ATM) / 1e5, "0.00")
    row("Temperature (C)", lambda s: s["T_K"] - 273.15, "0.0")
    row("Fraction of feed (mol%)", lambda s: 100 * s["fraction_mol_of_feed"], "0.000")
    row("Fraction of feed (wt%)", lambda s: 100 * s["fraction_mass_of_feed"], "0.000")
    grp("Properties")
    row("Molecular weight (g/mol)", lambda s: s["MW_g_mol"], "0.00"); row("Density (kg/m3)", lambda s: s["density_kg_m3"], "0.00")
    row("Z factor", lambda s: s.get("Z"), "0.0000"); row("Cp (kJ/kg.K)", lambda s: s["Cp_J_kgK"] / 1000 if s.get("Cp_J_kgK") else None, "0.000")
    row("Viscosity (cP)", lambda s: s["viscosity_Pa_s"] * 1000 if s.get("viscosity_Pa_s") else None, "0.0000")
    row("Bubble point at 1 atm (C)", lambda s: s["bubble_point_1atm_K"] - 273.15 if s.get("bubble_point_1atm_K") else None, "0.0")
    ids = list(S[0]["composition_mol"])
    for key, lab in (("composition_mol", "Composition (mol%)"), ("composition_mass", "Composition (wt%)")):
        grp(lab)
        for cid in ids:
            row(nm.get(cid, cid), lambda s, cid=cid, key=key: 100 * s[key].get(cid, 0.0), "0.0000")
        row("Total", lambda s, key=key: 100 * sum(s[key].values()), "0.000")
    sh.column_dimensions["A"].width = 30
    for j in range(2, len(hdr) + 1):
        sh.column_dimensions[sh.cell(1, j).column_letter].width = 22
    sh.freeze_panes = "B2"
    # Hazards
    hz = wb.create_sheet("Hazards"); t = res["aegl_t_min"]
    rows = []
    for s in S:
        h = s["hazards"]; p = h.get("probit") or {}
        rows.append([s["id"], s["name"], s["phase"], "yes" if h.get("flammable") else "no", h.get("LFL_vol_pct"), h.get("UFL_vol_pct"),
                     h.get("LHV_MJ_kg"), h.get("vce_reactivity") or "-",
                     ", ".join(f"{nm.get(k, k)} {v:.4g}" for k, v in (h.get("toxic_mol_pct") or {}).items()) or "-",
                     f"{nm.get(p['governing_component'], p['governing_component'])} ({p['set']})" if p else "-",
                     p.get("LC50_60min_ppm_of_stream"), h.get("AEGL2_ppm"), h.get("AEGL3_ppm"), h.get("burning_rate_kg_m2s")])
    _table(hz, ["Stream", "Name", "Phase", "Flammable", "LFL (vol%)", "UFL (vol%)", "LHV (MJ/kg)", "VCE reactivity", "Toxic components (mol%)",
                "Governing probit", "LC50 60 min (ppm of stream)", f"AEGL-2 {t:g} min (ppm)", f"AEGL-3 {t:g} min (ppm)", "Burning rate (kg/m2.s)"],
           rows, [8, 30, 18, 10, 10, 10, 10, 12, 34, 26, 16, 14, 14, 14])
    hz.cell(len(rows) + 3, 1, "Hazard data are for each stream as vapour (liquid streams fully vaporised). Probit concentrations in ppm of the stream.").font = MUTED
    # Probit coefficients
    pr = wb.create_sheet("Probits")
    _table(pr, ["Stream", "Governing component", "Set", "a", "b", "n", "Form"],
           [[s["id"], nm.get(s["hazards"]["probit"]["governing_component"]), s["hazards"]["probit"]["set"], s["hazards"]["probit"]["a"],
             s["hazards"]["probit"]["b"], s["hazards"]["probit"]["n"], "Pr = a + b ln(C^n t), C ppm of stream, t min"]
            for s in S if s["hazards"].get("probit")], [8, 22, 12, 12, 10, 10, 44])
    # Check
    ck = wb.create_sheet("Composition check")
    _table(ck, ["Typed", "Matched component", "Value", "Normalised (%)", "Flags"],
           [[r_["typed"], r_.get("name") or "-", r_["value"], r_.get("normalised_pct"), r_.get("flags") or "-"] for r_ in res["check_table"]],
           [16, 26, 12, 14, 24])
    # Envelope
    E = res.get("phase_envelope")
    if E:
        ev = wb.create_sheet("Phase envelope")
        n = max(len(E["dew"]), len(E["bubble"]))
        rows = [[(E["dew"][i][0] - P_ATM) / 1e5 if i < len(E["dew"]) else None, E["dew"][i][1] - 273.15 if i < len(E["dew"]) else None,
                 (E["bubble"][i][0] - P_ATM) / 1e5 if i < len(E["bubble"]) else None, E["bubble"][i][1] - 273.15 if i < len(E["bubble"]) else None]
                for i in range(n)]
        _table(ev, ["Dew P (barg)", "Dew T (C)", "Bubble P (barg)", "Bubble T (C)"], rows, [14, 12, 14, 12])
        for i, note in enumerate(E.get("notes", []), n + 3):
            ev.cell(i, 1, note).font = MUTED
    # QA, warnings, assumptions, inputs
    q = wb.create_sheet("QA")
    _table(q, ["Status", "Check", "Detail"], [[x["status"].upper(), x["check"], x["detail"]] for x in res["qa"]] +
           [["WARN", "Warning", w] for w in res["warnings"]], [10, 44, 90])
    a = wb.create_sheet("Assumptions")
    for i, t_ in enumerate(res["assumptions"], 1):
        a.cell(i, 1, t_).font = BODY
    a.column_dimensions["A"].width = 150
    ip = wb.create_sheet("Inputs")
    ip.cell(1, 1, "Fluid definition input (YAML-equivalent JSON)").font = Font(name=F, bold=True, size=11)
    for i, line in enumerate(json.dumps(res["inputs"], indent=1).splitlines(), 3):
        ip.cell(i, 1, line).font = Font(name="Consolas", size=9)
    ip.column_dimensions["A"].width = 100
    wb.save(path)
