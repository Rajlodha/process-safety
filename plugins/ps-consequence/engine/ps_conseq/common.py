"""Shared pieces for the consequence skills: case loading, defaults, environment, generic report writer.

A model module returns a result dict with keys: schema, schema_version, meta (incl. <kind>_id), inputs,
defaults_applied, qa, warnings, assumptions, ... and 'report' (spec rendered by templates/generic.html):
  report = {eyebrow, title, subtitle, badges[[k, v]], banners[], file_stem, view_label, default_view,
            views: [{label, kpis[{k, v, u, n}], sections[...]}], common: [sections], downloads[{label, filename, mime, content}]}
  section = {type: table|chart|qa|list, title, desc, full, ...}
    table: cols, rows, num[bool]      chart: traces (Plotly, colours may be CSS tokens '--s1'), layout{x, y, y2}, shapes, square
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path

import yaml
from openpyxl import Workbook
from openpyxl.styles import Font

from .report import TPL, _clean, _pdf, _plotly_js, _table, BODY, MUTED, F
from . import radiation as rad

HERE = Path(__file__).resolve().parents[2]
M_AIR = 0.0289647
R_GAS = 8.314462618
G = 9.80665
SERIES = ["--s1", "--s2", "--s3", "--s4", "--s5", "--s6"]
LEVEL_COLOURS = ["--s3", "--s4", "--s2", "--crit", "--ink", "--s5", "--s1", "--s6"]


def load_yaml(path, keys=("source_term", "rainout", "dispersion")) -> dict:
    d = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    base = Path(path).resolve().parent
    for k in keys:
        if isinstance(d.get(k), str) and not Path(d[k]).is_absolute():
            d[k] = str((base / d[k]).resolve())
    for k in ("fluid", "vessel"):
        sub = d.get(k)
        if isinstance(sub, dict) and isinstance(sub.get("file"), str) and not Path(sub["file"]).is_absolute():
            sub["file"] = str((base / sub["file"]).resolve())
    return d


def read_json(path, schema: str, what: str) -> dict:
    p = Path(path)
    if not p.exists():
        raise ValueError(f"{what} file not found: {p}")
    d = json.loads(p.read_text(encoding="utf-8"))
    if d.get("schema") != schema:
        raise ValueError(f"{p.name} is not a {what} file (schema '{d.get('schema')}')")
    return d


def apply_defaults(spec: dict, defaults: dict, applied: list, prefix=()):
    """Fill missing keys of spec from a nested {key: {value, source}} defaults tree; record what was applied."""
    for k, node in defaults.items():
        if isinstance(node, dict) and "value" in node and "source" in node:
            if k not in spec:
                spec[k] = copy.deepcopy(node["value"])
                applied.append({"field": ".".join(prefix + (k,)), "value": spec[k], "source": node["source"]})
        elif isinstance(node, dict):
            sub = spec.setdefault(k, {})
            apply_defaults(sub, node, applied, prefix + (k,))


def environment(amb: dict, wind: dict | None = None) -> dict:
    Ta = amb["T_C"] + 273.15; Pa = amb["P_kPa"] * 1000
    env = {"T": Ta, "P": Pa, "rho_air": Pa * M_AIR / (R_GAS * Ta), "Pw": amb["RH_pct"] / 100 * rad.psat_water(Ta)}
    if wind is not None:
        env["u_w"] = wind.get("speed_m_s", 0.0)
    return env


def tau(Pw: float, X):
    import numpy as np
    return np.minimum(1.0, 2.02 * np.maximum(Pw * np.asarray(X, float), 1e-9) ** -0.09)


def sha(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


def level_lines(levels, unit, log=True):
    shapes, ann = [], []
    for i, t in enumerate(levels):
        c = LEVEL_COLOURS[i % len(LEVEL_COLOURS)]
        shapes.append({"type": "line", "xref": "paper", "x0": 0, "x1": 1, "y0": t, "y1": t, "line": {"color": c, "width": 1, "dash": "dot"}})
        ann.append({"xref": "paper", "x": 1, "y": math.log10(t) if log else t, "text": f"{t:g}", "showarrow": False, "xanchor": "right",
                    "yanchor": "bottom", "font": {"size": 10, "color": c}})
    return shapes, ann


def qa_section(res) -> dict:
    return {"type": "qa", "title": "Quality checks", "items": res["qa"], "warnings": res["warnings"]}


def inputs_section(res, rows) -> dict:
    ds = {d["field"] for d in res["defaults_applied"]}
    return {"type": "table", "title": "Inputs and defaults", "cols": ["Field", "Value", "Tag"],
            "rows": [[f, v if not isinstance(v, (list, dict)) else json.dumps(v), "default" if key in ds else "user"] for f, v, key in rows]}


def assumptions_section(res) -> dict:
    return {"type": "list", "title": "Method and assumptions", "items": res["assumptions"], "full": True}


def write_generic(res: dict, folder: Path, formats: list[str], stem: str, extra_files: dict | None = None) -> list[Path]:
    folder.mkdir(parents=True, exist_ok=True)
    res = _clean(res)
    body = {k: v for k, v in res.items() if k != "report"}
    res["meta"]["results_sha256"] = hashlib.sha256(json.dumps(body, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    res["report"]["footer"] = (f"{stem} · input <code>{res['meta']['input_sha256'][:16]}</code> · results <code>{res['meta']['results_sha256'][:16]}</code>"
                               + "".join(f" · {k} <code>{(v or '')[:12]}</code>" for k, v in res["meta"].get("upstream", {}).items()))
    out = []
    if "json" in formats:
        p = folder / f"{stem}.json"
        p.write_text(json.dumps({k: v for k, v in res.items() if k != "report"}, indent=1, sort_keys=True), encoding="utf-8"); out.append(p)
        for name, content in (extra_files or {}).items():
            q = folder / name; q.write_text(content, encoding="utf-8"); out.append(q)
    html_path = None
    if "html" in formats or "pdf" in formats:
        html = (TPL / "generic.html").read_text(encoding="utf-8")
        data = json.dumps(res, separators=(",", ":")).replace("</", "<\\/")
        html = html.replace("/*__CSS__*/", (TPL / "theme.css").read_text(encoding="utf-8"), 1).replace("/*__PLOTLY__*/", _plotly_js(), 1).replace("/*__DATA__*/", data, 1)
        html_path = folder / f"{stem}_report.html"; html_path.write_text(html, encoding="utf-8")
        if "html" in formats: out.append(html_path)
    if "xlsx" in formats:
        p = folder / f"{stem}.xlsx"; _xlsx(res, p); out.append(p)
    if "pdf" in formats:
        p = folder / f"{stem}_report.pdf"
        if _pdf(html_path, p): out.append(p)
    return out


def _sheet_name(s, used):
    base = "".join(ch for ch in s if ch not in '[]:*?/\\')[:28] or "Sheet"
    n, k = base, 2
    while n in used:
        n = f"{base[:25]} {k}"; k += 1
    used.add(n); return n


def _xlsx(res: dict, path: Path):
    R = res["report"]
    wb = Workbook(); ws = wb.active; ws.title = "Summary"; used = {"Summary"}
    ws.cell(1, 1, R["title"]).font = Font(name=F, bold=True, size=14)
    ws.cell(2, 1, R.get("subtitle", "")).font = BODY
    r = 4
    for k, v in R.get("badges", []):
        ws.cell(r, 1, k).font = Font(name=F, bold=True, size=10); ws.cell(r, 2, str(v)).font = BODY; r += 1
    for k, v in (("Input SHA-256", res["meta"]["input_sha256"]), ("Results SHA-256", res["meta"].get("results_sha256", ""))):
        ws.cell(r, 1, k).font = Font(name=F, bold=True, size=10); ws.cell(r, 2, v).font = BODY; r += 1
    for b in R.get("banners", []):
        ws.cell(r, 1, b).font = Font(name=F, bold=True, size=10, color="C98500"); r += 1
    r += 1
    for v in R["views"]:
        for k in v.get("kpis", []):
            ws.cell(r, 1, f"{v['label']}: {k['k']}").font = BODY
            ws.cell(r, 2, k["v"] if isinstance(k["v"], (int, float)) else str(k["v"])).font = BODY
            ws.cell(r, 3, k.get("u", "")).font = MUTED; r += 1
    ws.column_dimensions["A"].width = 46; ws.column_dimensions["B"].width = 60
    multi = len(R["views"]) > 1
    for v in R["views"]:
        for s in v.get("sections", []):
            if s["type"] != "table": continue
            sh = wb.create_sheet(_sheet_name((f"{v['label']} " if multi else "") + s.get("title", "Table"), used))
            _table(sh, s["cols"], [[x if isinstance(x, (int, float)) or x is None else str(x) for x in row] for row in s["rows"]], [16] * len(s["cols"]))
    for s in R.get("common", []):
        sh = wb.create_sheet(_sheet_name(s.get("title", "Notes"), used))
        if s["type"] == "table":
            _table(sh, s["cols"], [[x if isinstance(x, (int, float)) or x is None else str(x) for x in row] for row in s["rows"]], [30, 40, 12][:len(s["cols"])] + [16] * max(0, len(s["cols"]) - 3))
        elif s["type"] == "qa":
            _table(sh, ["Status", "Check", "Detail"], [[q["status"].upper(), q["check"], q["detail"]] for q in s["items"]] +
                   [["WARN", "Warning", w] for w in s.get("warnings", [])], [10, 52, 100])
        elif s["type"] == "list":
            for i, t in enumerate(s["items"], 1):
                sh.cell(i, 1, t).font = BODY
            sh.column_dimensions["A"].width = 160
    wb.save(path)
