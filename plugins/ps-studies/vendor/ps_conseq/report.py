"""Jet fire outputs: <id>_jetfire.json (master), interactive HTML, Excel, PDF, contours GeoJSON / KML."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

TPL = Path(__file__).resolve().parents[2] / "templates"
F = "Arial"
HDR = (PatternFill("solid", fgColor="1D3550"), Font(name=F, bold=True, color="FFFFFF", size=10))
BODY, MUTED = Font(name=F, size=10), Font(name=F, size=9, italic=True, color="6B6B6B")
LINE = Border(bottom=Side(style="thin", color="D9D9D9"))


def _clean(o):
    if isinstance(o, float):
        return None if (math.isnan(o) or math.isinf(o)) else float(f"{o:.10g}")
    if isinstance(o, dict): return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_clean(v) for v in o]
    if hasattr(o, "item"): return _clean(o.item())
    return o


def _plotly_js() -> str:
    js = (TPL / "vendor" / "plotly.min.js").read_text(encoding="utf-8")
    assert "</script" not in js.lower()
    return js


def _pdf(html: Path, pdf: Path) -> bool:
    try:
        from playwright.sync_api import sync_playwright
    except Exception:
        print("PDF skipped: playwright not available (open the HTML report and use Print / PDF)"); return False
    with sync_playwright() as pw:
        b = pw.chromium.launch(); pg = b.new_page(viewport={"width": 1280, "height": 900})
        pg.goto(html.resolve().as_uri()); pg.wait_for_timeout(2000); pg.emulate_media(media="print")
        pg.evaluate("window.dispatchEvent(new Event('beforeprint'))"); pg.wait_for_timeout(800)
        pg.pdf(path=str(pdf), format="A4", print_background=True, margin={"top": "10mm", "bottom": "10mm", "left": "8mm", "right": "8mm"})
        b.close()
    return True


def _table(ws, headers, rows, widths, r0=1):
    for j, h in enumerate(headers, 1):
        c = ws.cell(r0, j, h); c.fill, c.font = HDR; c.alignment = Alignment(wrap_text=True, vertical="center")
    for i, row in enumerate(rows, r0 + 1):
        for j, v in enumerate(row, 1):
            c = ws.cell(i, j, v); c.font, c.border = BODY, LINE
            if isinstance(v, float): c.number_format = "0.000" if abs(v) < 1000 else "#,##0"
    for j, w in enumerate(widths, 1): ws.column_dimensions[get_column_letter(j)].width = w
    ws.freeze_panes = ws.cell(r0 + 1, 2)


def write_outputs(res: dict, folder: Path, formats: list[str]) -> list[Path]:
    folder.mkdir(parents=True, exist_ok=True)
    res = _clean(res)
    jid = res["meta"]["jetfire_id"]
    res["meta"]["results_sha256"] = hashlib.sha256(json.dumps(res, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    out = []
    if "json" in formats:
        p = folder / f"{jid}_jetfire.json"; p.write_text(json.dumps(res, indent=1, sort_keys=True), encoding="utf-8"); out.append(p)
        g = folder / f"{jid}_contours.geojson"; g.write_text(json.dumps(res["geo"]["geojson"]), encoding="utf-8"); out.append(g)
        if res["geo"]["kml"]:
            k = folder / f"{jid}_contours.kml"; k.write_text(res["geo"]["kml"], encoding="utf-8"); out.append(k)
    html_path = None
    if "html" in formats or "pdf" in formats:
        html = (TPL / "jetfire.html").read_text(encoding="utf-8")
        data = json.dumps(res, separators=(",", ":")).replace("</", "<\\/")
        html = html.replace("/*__CSS__*/", (TPL / "theme.css").read_text(encoding="utf-8"), 1).replace("/*__PLOTLY__*/", _plotly_js(), 1).replace("/*__DATA__*/", data, 1)
        html_path = folder / f"{jid}_jetfire_report.html"; html_path.write_text(html, encoding="utf-8")
        if "html" in formats: out.append(html_path)
    if "xlsx" in formats:
        p = folder / f"{jid}_jetfire.xlsx"; _xlsx(res, p); out.append(p)
    if "pdf" in formats:
        p = folder / f"{jid}_jetfire_report.pdf"
        if _pdf(html_path, p): out.append(p)
    return out


def _xlsx(res: dict, path: Path):
    wb = Workbook(); m = res["meta"]; H = res["holes"]; I = res["inputs"]; TH = sorted(I["thresholds_kW_m2"])
    ws = wb.active; ws.title = "Summary"
    ws.cell(1, 1, f"Jet fire - {m['jetfire_id']}").font = Font(name=F, bold=True, size=14)
    info = [("Title", m.get("title", "")), ("Source term", f"{m['source_term']['case_id']} ({m['source_term']['file']}, {(m['source_term'].get('results_sha256') or '')[:12]})"),
            ("Rainout", (m.get("rainout") or {}).get("rainout_id", "none")), ("Fuel LHV (MJ/kg)", res["fuel"]["LHV_MJ_kg"]),
            ("Wind", f"{I['wind']['speed_m_s']} m/s, {res['environment']['wind']}"), ("Ambient", f"{I['ambient']['T_C']} C, RH {I['ambient']['RH_pct']} %"),
            ("Receptor", f"{I['receptor']['height_m']} m, {I['receptor']['orientation']}"), ("Engine", m["engine"]),
            ("Input SHA-256", m["input_sha256"]), ("Results SHA-256", m.get("results_sha256", ""))]
    for i, (a, b) in enumerate(info, 3):
        ws.cell(i, 1, a).font = Font(name=F, bold=True, size=10); ws.cell(i, 2, b).font = BODY
    ws.column_dimensions["B"].width = 70
    r0 = len(info) + 5
    rows = []
    for h in H:
        for c in h["cases"]:
            fl = c["flame"]
            rows.append([h["hole_mm"], c["label"], c["jet"]["m"], fl["m_flame_kg_s"], c["jet"]["u_j"], fl["L_B_m"], fl["liftoff_m"], fl["W1_m"], fl["W2_m"],
                         fl["F_s"], fl["SEP_kW_m2"], fl["Q_MW"]] + [c["profile"]["down"].get(f"{t:g}") for t in TH])
    _table(ws, ["Hole (mm)", "Case", "Rate (kg/s)", "Flame mass (kg/s)", "Jet velocity (m/s)", "Flame length (m)", "Lift-off (m)", "W1 (m)", "W2 (m)",
                "F_s", "SEP (kW/m2)", "Q (MW)"] + [f"Down to {t:g} kW/m2 (m)" for t in TH], rows, [9, 22] + [12] * (10 + len(TH)), r0=r0)
    d = wb.create_sheet("Distances")
    rows = []
    for h in H:
        for c in h["cases"]:
            for t in TH:
                k = f"{t:g}"
                rows.append([h["hole_mm"], c["label"], t, c["profile"]["down"].get(k), c["profile"]["up"].get(k), (c.get("lateral_halfwidth_m") or {}).get(k)])
    _table(d, ["Hole (mm)", "Case", "Level (kW/m2)", "Downstream (m)", "Upstream (m)", "Max half-width (m)"], rows, [9, 24, 12, 14, 13, 16])
    a = wb.create_sheet("At distances")
    _table(a, ["Hole (mm)", "Distance (m)", "Flux t=0 (kW/m2)", "Dose (tdu)", "Lethality TNO", "Lethality Eisenberg", "Fixed-flux dose (tdu)"],
           [[h["hole_mm"], x["distance_m"], x["q_kW_m2"], x["dose_time_varying"]["tdu"], x["dose_time_varying"]["P_tno"], x["dose_time_varying"]["P_eisenberg"],
             x["dose_fixed"]["tdu"]] for h in H for x in h["cases"][0]["q_at_distances"]], [9, 12, 14, 12, 13, 15, 16])
    rc = wb.create_sheet("Receptors")
    _table(rc, ["Hole (mm)", "Receptor", "E (m)", "N (m)", "Flux t=0 (kW/m2)", "Dose (tdu)", "Lethality TNO", "Lethality Eisenberg"],
           [[h["hole_mm"], r["name"], I["receptors"][i]["E"], I["receptors"][i]["N"], r["q_kW_m2"], r["dose_time_varying"]["tdu"], r["dose_time_varying"]["P_tno"],
             r["dose_time_varying"]["P_eisenberg"]] for h in H for i, r in enumerate(h["cases"][0]["receptors"])], [9, 22, 9, 9, 14, 12, 13, 15])
    ts = wb.create_sheet("Time series")
    hdr = ["Hole (mm)", "t (s)", "Rate (kg/s)", "Flame mass (kg/s)", "Flame length (m)", "SEP (kW/m2)", "Q (MW)"] + \
          [f"q at {x:g} m (kW/m2)" for x in I["distances_m"]] + [f"q {r['name']} (kW/m2)" for r in I["receptors"]] + [f"Down to {t:g} (m)" for t in TH]
    rows = []
    for h in H:
        tl = h["time_series"]
        for i, t in enumerate(tl["t_s"]):
            rows.append([h["hole_mm"], t, tl["m_kg_s"][i], tl["m_flame_kg_s"][i], tl["L_B_m"][i], tl["SEP_kW_m2"][i], tl["Q_MW"][i]] +
                        [q[i] for q in tl["q_distances"]] + [q[i] for q in tl["q_receptors"]] + [tl["reach_down"][f"{t_:g}"][i] for t_ in TH])
    _table(ts, hdr, rows, [9, 9] + [13] * (len(hdr) - 2))
    q = wb.create_sheet("QA")
    _table(q, ["Status", "Check", "Detail"], [[x["status"].upper(), x["check"], x["detail"]] for x in res["qa"]] +
           [["WARN", "Warning", w] for w in res["warnings"]], [10, 52, 100])
    asn = wb.create_sheet("Assumptions")
    for i, t_ in enumerate(res["assumptions"], 1):
        asn.cell(i, 1, t_).font = BODY
    asn.column_dimensions["A"].width = 160
    ip = wb.create_sheet("Inputs")
    _table(ip, ["Field", "Value", "Source"], [[d_["field"], str(d_["value"]), d_["source"]] for d_ in res["defaults_applied"]], [26, 30, 90])
    ip.cell(len(res["defaults_applied"]) + 3, 1, "Rows above are defaults applied; all other inputs are user values (see JSON 'inputs').").font = MUTED
    wb.save(path)
