"""Rainout outputs: <id>_rainout.json (master), interactive HTML, Excel, PDF."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Font

from .report import TPL, _clean, _pdf, _plotly_js, _table, BODY, MUTED, F
from .fluid_report import _css


def write_rainout_outputs(res: dict, folder: Path, formats: list[str]) -> list[Path]:
    folder.mkdir(parents=True, exist_ok=True)
    res = _clean(res)
    rid = res["meta"]["rainout_id"]
    res["meta"]["results_sha256"] = hashlib.sha256(json.dumps(res, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    out = []
    if "json" in formats:
        p = folder / f"{rid}_rainout.json"; p.write_text(json.dumps(res, indent=1, sort_keys=True), encoding="utf-8"); out.append(p)
    html_path = None
    if "html" in formats or "pdf" in formats:
        html = (TPL / "rainout.html").read_text(encoding="utf-8")
        data = json.dumps(res, separators=(",", ":")).replace("</", "<\\/")
        html = html.replace("/*__CSS__*/", _css(), 1).replace("/*__PLOTLY__*/", _plotly_js(), 1).replace("/*__DATA__*/", data, 1)
        html_path = folder / f"{rid}_rainout_report.html"; html_path.write_text(html, encoding="utf-8")
        if "html" in formats: out.append(html_path)
    if "xlsx" in formats:
        p = folder / f"{rid}_rainout.xlsx"; _xlsx(res, p); out.append(p)
    if "pdf" in formats:
        p = folder / f"{rid}_rainout_report.pdf"
        if _pdf(html_path, p): out.append(p)
    return out


def _c(T):
    return None if T is None else T - 273.15


def _xlsx(res: dict, path: Path):
    wb = Workbook(); m = res["meta"]; H = res["holes"]; nm = res["component_names"]
    ws = wb.active; ws.title = "Summary"
    ws.cell(1, 1, f"Rainout - {m['rainout_id']}").font = Font(name=F, bold=True, size=14)
    info = [("Source term", f"{m['source_term']['case_id']} ({m['source_term']['file']}, {(m['source_term'].get('results_sha256') or '')[:12]})"),
            ("Release", f"{res['release']['location']}, {res['release']['orientation']}, {res['release']['elevation_m']} m"),
            ("Ambient", f"{res['ambient']['T_C']} C, RH {res['ambient']['RH_pct']} %, {res['ambient']['P_kPa']} kPa"),
            ("Droplet size method", res["inputs"]["method"]["droplet_size"]), ("Impingement", "yes" if res["inputs"]["impingement"] else "no"),
            ("Engine", m["engine"]), ("Input SHA-256", m["input_sha256"]), ("Results SHA-256", m.get("results_sha256", ""))]
    for i, (a, b) in enumerate(info, 3):
        ws.cell(i, 1, a).font = Font(name=F, bold=True, size=10); ws.cell(i, 2, b).font = BODY
    rows = []
    for h in H:
        e = h["evaluations"][0]; d = e.get("droplet") or {}
        rows.append([h["hole_mm"], e["jet_liquid_mass_fraction"], h["t0"]["SMD_um"], d.get("regime") or e.get("note", "-"), e.get("superheat_K"),
                     h["t0"]["rainout_fraction"], h["t0"]["liquid_rainout_fraction"], h["bounds_t0"]["all_jet_liquid"], h["bounds_t0"]["lautkaski"],
                     h["totals"]["mass_released_kg"], h["totals"]["mass_rained_out_kg"], h["totals"]["mass_airborne_kg"],
                     _c(h["t0"]["pool_T_K"]), h["t0"]["pool_centre_m"]])
    r0 = len(info) + 5
    _table(ws, ["Hole (mm)", "Jet liquid (mass frac)", "SMD (um)", "Break-up regime", "Superheat (K)", "Rainout of release (t=0)",
                "Rainout of jet liquid (t=0)", "Bound: all jet liquid", "Lautkaski", "Released (kg)", "Rained out (kg)", "Airborne (kg)",
                "Pool T (C)", "Pool centre (m)"], rows, [10, 12, 10, 30, 11, 12, 12, 12, 11, 12, 12, 12, 10, 11], r0=r0)
    ws.column_dimensions["B"].width = 60
    ev = wb.create_sheet("Evaluations")
    _table(ev, ["Hole (mm)", "t (s)", "P stag (barg)", "T stag (C)", "Rate (kg/s)", "Regime", "Jet T (C)", "Jet velocity (m/s)", "Jet liquid (mass frac)",
                "SMD (um)", "Regime / note", "We orifice", "Ja", "Superheat (K)", "Rainout of jet liquid", "Rainout of release", "Pool T (C)", "Pool centre (m)"],
           [[h["hole_mm"], e["t_s"], e["P_stag_Pa"] / 1e5 - 1.01325, _c(e["T_stag_K"]), e["rate_kg_s"], e["regime"], _c(e["jet_T_K"]), e["jet_velocity_m_s"],
             e["jet_liquid_mass_fraction"], (e["droplet"]["SMD_m"] * 1e6) if e.get("droplet") else None,
             (e["droplet"]["regime"] if e.get("droplet") else e.get("note", "")), (e.get("droplet") or {}).get("We_orifice"), (e.get("droplet") or {}).get("Ja"),
             e.get("superheat_K"), e["liquid_rainout_fraction"], e["rainout_fraction"], _c(e.get("pool_T_K")), e.get("pool_centre_m")]
            for h in H for e in h["evaluations"]], [9, 8, 11, 10, 10, 10, 9, 10, 11, 9, 34, 12, 9, 11, 12, 12, 9, 10])
    ts = wb.create_sheet("Time series")
    _table(ts, ["Hole (mm)", "t (s)", "Release rate (kg/s)", "Rainout fraction", "Rained-out rate (kg/s)", "Airborne rate (kg/s)", "Rained out, cumulative (kg)"],
           [[h["hole_mm"], t, h["series"]["rate_kg_s"][i], h["series"]["rainout_fraction"][i], h["series"]["rainout_rate_kg_s"][i],
             h["series"]["airborne_rate_kg_s"][i], h["series"]["rained_out_cum_kg"][i]] for h in H for i, t in enumerate(h["series"]["t_s"])],
           [9, 9, 14, 12, 14, 14, 16])
    dr = wb.create_sheet("Droplets t=0")
    _table(dr, ["Hole (mm)", "Initial D (um)", "Mass weight", "Fate", "Mass fraction rained out", "Final D (um)", "Flight time (s)", "Impact distance (m)",
                "Impact T (C)", "Flashed off at start (mass frac)"],
           [[h["hole_mm"], b["D0_um"], b["mass_weight"], b["fate"], b["rain_frac"], b["D_final_um"], b["t_flight_s"], b["x_impact_m"], _c(b["T_impact_K"]),
             b["flash_off_frac"]] for h in H if h["droplet_bins_t0"] for b in h["droplet_bins_t0"]], [9, 12, 11, 20, 13, 11, 11, 12, 10, 14])
    pf = wb.create_sheet("Pool feed")
    rows = []
    for h in H:
        c = h["t0"].get("pool_composition_mol") or {}
        rows.append([h["hole_mm"], "Temperature (C)", _c(h["t0"]["pool_T_K"])])
        rows += [[h["hole_mm"], nm.get(k, k), 100 * v] for k, v in sorted(c.items(), key=lambda kv: -kv[1])]
    _table(pf, ["Hole (mm)", "Item", "Value (mol% / C)"], rows, [10, 26, 14])
    q = wb.create_sheet("QA")
    _table(q, ["Status", "Check", "Detail"], [[x["status"].upper(), x["check"], x["detail"]] for x in res["qa"]] +
           [["WARN", "Warning", w] for w in res["warnings"]], [10, 52, 90])
    a = wb.create_sheet("Assumptions")
    for i, t_ in enumerate(res["assumptions"], 1):
        a.cell(i, 1, t_).font = BODY
    a.column_dimensions["A"].width = 160
    ip = wb.create_sheet("Inputs")
    _table(ip, ["Field", "Value", "Source"], [[d["field"], str(d["value"]), d["source"]] for d in res["defaults_applied"]], [24, 18, 90])
    ip.cell(len(res["defaults_applied"]) + 3, 1, "Rows above are defaults applied; all other inputs are user values (see JSON 'inputs').").font = MUTED
    wb.save(path)
