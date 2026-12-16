"""Output writers: results JSON (master), interactive HTML, Excel workbook, PDF (headless Chromium, optional)."""
from __future__ import annotations

import datetime
import hashlib
import json
import math
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

TPL = Path(__file__).resolve().parents[2] / "templates"


def _clean(o):
    if isinstance(o, float):
        return None if (math.isnan(o) or math.isinf(o)) else float(f"{o:.10g}")
    if isinstance(o, dict): return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_clean(v) for v in o]
    if hasattr(o, "item"): return _clean(o.item())
    return o


def _plotly_js() -> str:
    p = TPL / "vendor" / "plotly.min.js"
    if not p.exists():
        import plotly, os
        p = Path(os.path.dirname(plotly.__file__)) / "package_data" / "plotly.min.js"
    js = p.read_text(encoding="utf-8")
    assert "</script" not in js.lower()
    return js


def write_outputs(res: dict, folder: Path, formats: list[str]) -> list[Path]:
    folder.mkdir(parents=True, exist_ok=True)
    res = _clean(res)
    cid = res["meta"]["case_id"]
    out = []
    js = json.dumps(res, sort_keys=True, separators=(",", ":"))
    res["meta"]["results_sha256"] = hashlib.sha256(js.encode()).hexdigest()
    if "json" in formats:
        p = folder / f"{cid}_source_term.json"; p.write_text(json.dumps(res, indent=1, sort_keys=True), encoding="utf-8"); out.append(p)
    html_path = None
    if "html" in formats or "pdf" in formats:
        html = (TPL / "report.html").read_text(encoding="utf-8")
        data = json.dumps(res, separators=(",", ":")).replace("</", "<\\/")
        html = html.replace("/*__PLOTLY__*/", _plotly_js(), 1).replace("/*__DATA__*/", data, 1)
        html_path = folder / f"{cid}_report.html"; html_path.write_text(html, encoding="utf-8")
        if "html" in formats: out.append(html_path)
    if "xlsx" in formats:
        p = folder / f"{cid}_source_term.xlsx"; _xlsx(res, p); out.append(p)
    if "pdf" in formats:
        p = folder / f"{cid}_report.pdf"
        if _pdf(html_path, p): out.append(p)
    return out


def _pdf(html: Path, pdf: Path) -> bool:
    try:
        from playwright.sync_api import sync_playwright
    except Exception:
        print("PDF skipped: playwright not available (open the HTML report and use Print / PDF)"); return False
    with sync_playwright() as pw:
        b = pw.chromium.launch(); pg = b.new_page(viewport={"width": 1280, "height": 900})
        pg.goto(html.resolve().as_uri()); pg.wait_for_timeout(1500); pg.emulate_media(media="print")
        pg.evaluate("window.dispatchEvent(new Event('beforeprint'))"); pg.wait_for_timeout(800)
        pg.pdf(path=str(pdf), format="A4", print_background=True, margin={"top": "10mm", "bottom": "10mm", "left": "8mm", "right": "8mm"})
        b.close()
    return True


F = "Arial"
HDR = (PatternFill("solid", fgColor="1D3550"), Font(name=F, bold=True, color="FFFFFF", size=10))
BODY, MUTED = Font(name=F, size=10), Font(name=F, size=9, italic=True, color="6B6B6B")
LINE = Border(bottom=Side(style="thin", color="D9D9D9"))
YEL = PatternFill("solid", fgColor="FFFF00")


def _table(ws, headers, rows, widths, r0=1):
    for j, h in enumerate(headers, 1):
        c = ws.cell(r0, j, h); c.fill, c.font = HDR; c.alignment = Alignment(wrap_text=True, vertical="center")
    for i, row in enumerate(rows, r0 + 1):
        for j, v in enumerate(row, 1):
            c = ws.cell(i, j, v); c.font, c.border = BODY, LINE
            if isinstance(v, float): c.number_format = "0.000" if abs(v) < 1000 else "#,##0"
    for j, w in enumerate(widths, 1): ws.column_dimensions[get_column_letter(j)].width = w
    ws.freeze_panes = ws.cell(r0 + 1, 2)


def _xlsx(res: dict, path: Path):
    wb = Workbook(); m = res["meta"]
    ws = wb.active; ws.title = "Summary"
    ws.cell(1, 1, "Source term results").font = Font(name=F, bold=True, size=14)
    for i, (a, b) in enumerate([("Case", m["case_id"]), ("Title", m.get("title", "")), ("Engine", m["engine"]),
                                ("Registry", f"{m['registry']['version']} ({m['registry']['fingerprint_sha256'][:12]})"),
                                ("Input SHA-256", m["input_sha256"]), ("Results SHA-256", m.get("results_sha256", "")),
                                ("Release location", res["fluid"]["location"])], 3):
        ws.cell(i, 1, a).font = Font(name=F, bold=True, size=10); ws.cell(i, 2, b).font = BODY
    labels = [a["label"] for a in res["holes"][0]["representative_rates"]]
    rows = []
    for h in res["holes"]:
        rows.append([h["hole_mm"], h["initial"]["regime"], h["initial"]["rate_kg_s"], *[a["rate_kg_s"] for a in h["representative_rates"]],
                     "yes" if h["initial"]["choked"] else "no", h["totals"]["mass_released_hole_kg"], h["totals"]["mass_released_bdv_kg"], h["totals"]["duration_s"],
                     h["totals"]["stop_reason"], h["expanded"]["velocity_m_s"], h["expanded"]["temperature_K"] - 273.15,
                     100 * h["expanded"]["liquid_mass_fraction"], h["expanded"]["diameter_m"], h["min_inventory_T_K"] - 273.15])
    _table(ws, ["Hole (mm)", "Regime", "Initial rate (kg/s)", *[f"{l} (kg/s)" for l in labels], "Choked", "To atmosphere (kg)", "To flare (kg)",
                "Duration (s)", "Stop reason", "Jet velocity (m/s)", "Jet T (C)", "Jet liquid (wt%)", "Jet diameter (m)", "Min inventory T (C)"],
           rows, [10, 11, 13, *[16] * len(labels), 8, 14, 12, 11, 26, 13, 10, 12, 12, 14], r0=11)
    ws = wb.create_sheet("Inputs")
    _table(ws, ["Field", "Value", "Tag"], [[r["field"], json.dumps(r["value"]) if isinstance(r["value"], (dict, list)) else r["value"], r["tag"]]
                                          for r in res["input_table"]], [32, 60, 10])
    r = ws.max_row + 2
    ws.cell(r, 1, "Defaults applied").font = Font(name=F, bold=True)
    for k, d in enumerate(res["defaults_applied"], r + 1):
        ws.cell(k, 1, d["field"]).font = BODY; ws.cell(k, 2, json.dumps(d["value"])).font = BODY; ws.cell(k, 3, d["source"]).font = MUTED
    ws = wb.create_sheet("Fluid")
    _table(ws, ["Component", "Mole fraction"], sorted([[k, v] for k, v in res["fluid"]["released_composition"].items()], key=lambda x: -x[1]), [22, 14])
    s = res["fluid"]["stagnation"]; r = ws.max_row + 2
    for k, (a, b) in enumerate([("MW (g/mol)", res["fluid"]["MW_g_mol"]), ("Initial density (kg/m3)", s["density_kg_m3"]),
                                ("Liquid mass fraction", s["liquid_mass_fraction"]), ("Z", s["Z"]), ("Isentropic exponent", s["isentropic_exponent"]),
                                ("EOS / kij", f"{res['fluid']['stamp']['eos']} / {res['fluid']['stamp']['kij_pairs_with_data']}")], r):
        ws.cell(k, 1, a).font = BODY; ws.cell(k, 2, b).font = BODY
    if res.get("pool_basis") and res["pool_basis"].get("forms"):
        r = ws.max_row + 2; ws.cell(r, 1, "Pool basis (weathered liquid after flash)").font = Font(name=F, bold=True)
        ws.cell(r + 1, 1, "Flash fraction (mol)").font = BODY; ws.cell(r + 1, 2, res["pool_basis"]["flash_vapour_fraction_mol"]).font = BODY
        ws.cell(r + 2, 1, "Pool temperature (C)").font = BODY; ws.cell(r + 2, 2, res["pool_basis"]["T_pool_K"] - 273.15).font = BODY
        for k, (a, b) in enumerate(sorted(res["pool_basis"]["liquid_composition"].items(), key=lambda x: -x[1]), r + 3):
            ws.cell(k, 1, a).font = BODY; ws.cell(k, 2, b).font = BODY
    ws = wb.create_sheet("Time series")
    rows = []
    for h in res["holes"]:
        sr = h["series"]
        for k in range(len(sr["t_s"])):
            rows.append([h["hole_mm"], sr["t_s"][k], (sr["P_Pa"][k] - 101325) / 1e5, sr["T_K"][k] - 273.15, sr["inventory_kg"][k],
                         sr["rate_kg_s"][k], sr["bdv_rate_kg_s"][k], sr["released_atm_kg"][k], sr["released_flare_kg"][k],
                         sr["regime"][k], "yes" if sr["choked"][k] else "no"])
    _table(ws, ["Hole (mm)", "t (s)", "P (barg)", "T (C)", "Inventory remaining (kg)", "Leak rate (kg/s)", "BDV rate (kg/s)",
                "Released to atmosphere (kg)", "Sent to flare (kg)", "Regime", "Choked"], rows,
           [10, 10, 10, 10, 15, 14, 13, 16, 14, 11, 8])
    r = ws.max_row + 2
    ws.cell(r, 1, f"Output every {res['inputs']['options']['output_interval_s']:g} s; event times (ESD, BDV) added exactly - a repeated time shows the value just before and just after the event.").font = MUTED
    ws = wb.create_sheet("QA")
    _table(ws, ["Status", "Check", "Detail"], [[q["status"].upper(), q["check"], q["detail"]] for q in res["qa"]], [9, 50, 50])
    ws = wb.create_sheet("Assumptions")
    _table(ws, ["#", "Assumption / warning"], [[i + 1, a] for i, a in enumerate(res["warnings"] + res["assumptions"])], [5, 120])
    ws = wb.create_sheet("Sign-off")
    ws.cell(1, 1, "Fill the yellow cells.").font = MUTED
    for i, a in enumerate(["Prepared by", "Checked by", "Approved by", "Date", "Comments"], 3):
        ws.cell(i, 1, a).font = Font(name=F, bold=True); c = ws.cell(i, 2); c.fill = YEL
    ws.column_dimensions["A"].width = 16; ws.column_dimensions["B"].width = 60
    wb.properties.created = wb.properties.modified = datetime.datetime(2000, 1, 1)
    wb.save(path)
