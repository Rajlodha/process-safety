"""Excel input template and reader -> YAML case file.

Workbook layout
* Fluids  - H&MB layout: one column per stream (stream no., description, basis, P, T), one row per component,
            total-check row. Component names from a drop-down of registry names (aliases such as C1, nC4,
            H2S are also accepted when typed).
* Cases   - one row per scenario; the 'Stream no.' column points to a Fluids column (or 'preset:<key>').
            P and T default to the stream conditions; a value in the case row overrides them.
* Lists   - hidden: registry component names for the drop-down.
Column B of Fluids and row 2 of Cases are grey examples and are ignored by the reader.
"""
from __future__ import annotations

import yaml
from openpyxl import Workbook, load_workbook
from openpyxl.comments import Comment
from openpyxl.formatting.rule import FormulaRule
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.datavalidation import DataValidation

YEL = PatternFill("solid", fgColor="FFF2A8")
HDR = PatternFill("solid", fgColor="1F3A5F")
SUB = PatternFill("solid", fgColor="DCE6F1")
GREY = PatternFill("solid", fgColor="EFEFEF")
RED = PatternFill("solid", fgColor="F8CBAD")
GRN = PatternFill("solid", fgColor="C6EFCE")
THIN = Side(style="thin", color="B7B7B7")
BOX = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
def F(**k):
    k.setdefault("size", 10)
    return Font(name="Arial", **k)

# ---- Fluids sheet geometry ----
R_STREAM, R_DESC, R_BASIS, R_P, R_T, R_COMPHDR = 3, 4, 5, 6, 7, 8
R_C0 = 9                                    # first component row
N_COMP_ROWS = 35
R_TOTAL = R_C0 + N_COMP_ROWS                # 44
R_STATUS = R_TOTAL + 1
C_EX, C_S0, N_STREAMS = 2, 3, 10            # B = example, C..L = streams
PREFILL = ["Nitrogen", "Carbon dioxide", "Hydrogen sulfide", "Water", "Methane", "Ethane", "Propane", "Isobutane",
           "n-Butane", "Isopentane", "n-Pentane", "n-Hexane", "n-Heptane", "n-Octane", "n-Nonane", "n-Decane",
           "Benzene", "Toluene", "Methanol", "Monoethylene glycol"]
EXAMPLE = {"Nitrogen": 1.0, "Carbon dioxide": 2.5, "Hydrogen sulfide": 4.5, "Methane": 82.0, "Ethane": 5.5, "Propane": 2.5,
           "Isobutane": 0.5, "n-Butane": 0.7, "Isopentane": 0.3, "n-Pentane": 0.3, "n-Hexane": 0.2}

CASE_COLS = [("case_id", "Case ID", "ST-001"), ("title", "Title", "25 mm leak, gas export line"),
             ("stream", "Stream no. (Fluids sheet) or preset:<key>", "EXAMPLE"),
             ("P_barg", "Pressure (barg) - blank = stream P", None), ("T_C", "Temperature (C) - blank = stream T", None),
             ("volume_m3", "Inventory volume (m3)", 15), ("hole_mm", "Hole sizes (mm; separated)", "5; 25; 100"),
             ("pipe_id_mm", "Pipe ID (mm) - adds full bore", None), ("location", "Location (pipe/vapour_space/liquid_space)", "pipe"),
             ("orientation", "Orientation", "horizontal"), ("elevation_m", "Elevation (m)", 1.0),
             ("esd_s", "ESD time (s; blank = default, none = no isolation)", 30),
             ("bdv_orifice_mm", "BDV orifice (mm)", 50), ("bdv_delay_s", "BDV delay after ESD (s; 0 = at ESD completion)", 30),
             ("representative", "Representative rate(s): 'at 0' | '0-600' | 'seg 0,30,120,600' (separate with ;)", "at 0; 0-600")]


def _fluids_sheet(wb, names):
    ws = wb.create_sheet("Fluids", 0)
    last = get_column_letter(C_S0 + N_STREAMS - 1)
    ws["A1"] = "Fluids - one column per stream (H&MB layout). Fill the yellow cells; blank component cells count as 0."
    ws["A1"].font = F(bold=True, size=12)
    ws["A2"] = "Column B is an example and is ignored. Component names: pick from the list or type a label such as C1, nC4, H2S."
    ws["A2"].font = F(italic=True, color="6B6B6B")
    labels = {R_STREAM: "Stream no.", R_DESC: "Description", R_BASIS: "Basis (mole / mass)", R_P: "Pressure (barg)",
              R_T: "Temperature (C)", R_COMPHDR: "Component", R_TOTAL: "Total (check)", R_STATUS: "Sum check"}
    for r, t in labels.items():
        c = ws.cell(r, 1, t); c.font = F(bold=True, color="FFFFFF" if r in (R_STREAM, R_COMPHDR) else "000000")
        c.fill = HDR if r in (R_STREAM, R_COMPHDR) else SUB; c.border = BOX
    ws.column_dimensions["A"].width = 26
    for j in range(C_EX, C_S0 + N_STREAMS):
        L = get_column_letter(j); ws.column_dimensions[L].width = 15
        ex = j == C_EX
        for r in (R_STREAM, R_DESC, R_BASIS, R_P, R_T, *range(R_C0, R_TOTAL)):
            c = ws.cell(r, j); c.border = BOX; c.fill = GREY if ex else YEL
            c.font = F(italic=ex, color="6B6B6B" if ex else "000000", bold=(r == R_STREAM))
            c.alignment = Alignment(horizontal="center")
        h = ws.cell(R_COMPHDR, j, "mol% / wt%"); h.font = F(bold=True, color="FFFFFF"); h.fill = HDR; h.border = BOX
        h.alignment = Alignment(horizontal="center")
        t = ws.cell(R_TOTAL, j, f"=IF(COUNT({L}{R_C0}:{L}{R_TOTAL-1})=0,\"\",SUM({L}{R_C0}:{L}{R_TOTAL-1}))")
        t.font = F(bold=True); t.border = BOX; t.number_format = "0.000"; t.alignment = Alignment(horizontal="center")
        s = ws.cell(R_STATUS, j, f"=IF({L}{R_TOTAL}=\"\",\"\",IF(OR(AND({L}{R_TOTAL}>=99.5,{L}{R_TOTAL}<=100.5),"
                                 f"AND({L}{R_TOTAL}>=0.995,{L}{R_TOTAL}<=1.005)),\"OK\",\"CHECK SUM\"))")
        s.font = F(bold=True); s.border = BOX; s.alignment = Alignment(horizontal="center")
        for r in (R_P, R_T):
            ws.cell(r, j).number_format = "0.0#"
        for r in range(R_C0, R_TOTAL):
            ws.cell(r, j).number_format = "0.0###"
    # example column
    ws.cell(R_STREAM, C_EX, "EXAMPLE"); ws.cell(R_DESC, C_EX, "Sour gas (ignored)"); ws.cell(R_BASIS, C_EX, "mole")
    ws.cell(R_P, C_EX, 70); ws.cell(R_T, C_EX, 40)
    for i in range(N_COMP_ROWS):
        r = R_C0 + i
        c = ws.cell(r, 1, PREFILL[i] if i < len(PREFILL) else None); c.border = BOX; c.font = F()
        c.fill = PatternFill(None) if i < len(PREFILL) else YEL
        if i < len(PREFILL) and PREFILL[i] in EXAMPLE:
            ws.cell(r, C_EX, EXAMPLE[PREFILL[i]])
    for j in range(C_S0, C_S0 + N_STREAMS):
        ws.cell(R_BASIS, j, "mole")
    # conditional formatting on the sum check
    rng = f"B{R_TOTAL}:{last}{R_STATUS}"
    ws.conditional_formatting.add(rng, FormulaRule(formula=[f'B${R_STATUS}="CHECK SUM"'], fill=RED))
    ws.conditional_formatting.add(rng, FormulaRule(formula=[f'B${R_STATUS}="OK"'], fill=GRN))
    # drop-downs
    dv = DataValidation(type="list", formula1=f"=Lists!$A$1:$A${len(names)}", allow_blank=True, showErrorMessage=True,
                        errorStyle="warning", error="Not a registry name - a known label (C1, nC4, H2S ...) is fine; anything else is rejected when read.")
    ws.add_data_validation(dv); dv.add(f"A{R_C0}:A{R_TOTAL-1}")
    dvb = DataValidation(type="list", formula1='"mole,mass"', allow_blank=True); ws.add_data_validation(dvb)
    dvb.add(f"C{R_BASIS}:{last}{R_BASIS}")
    ws.cell(R_STREAM, 1).comment = Comment("Stream number exactly as on the H&MB, e.g. 101 or S-205. Cases refer to this.", "ps_source")
    ws.cell(R_P, 1).comment = Comment("Stream pressure. Used for a case unless the case row gives its own pressure.", "ps_source")
    ws.freeze_panes = ws.cell(R_C0, C_EX)
    return ws


def write_template(path, registry=None):
    if registry is None:
        from ps_core.registry import Registry
        registry = Registry.load()
    names = sorted(c.name for c in registry.components.values())
    wb = Workbook(); ws = wb.active; ws.title = "Cases"
    _fluids_sheet(wb, names)
    for j, (_, h, ex) in enumerate(CASE_COLS, 1):
        c = ws.cell(1, j, h); c.font = F(bold=True, color="FFFFFF"); c.fill = HDR; c.border = BOX
        c.alignment = Alignment(wrap_text=True, vertical="center")
        ws.column_dimensions[c.column_letter].width = max(14, min(40, len(h) // 2 + 6))
        e = ws.cell(2, j, ex); e.font = F(italic=True, color="6B6B6B"); e.fill = GREY; e.border = BOX
        for r in range(3, 53):
            ws.cell(r, j).fill = YEL; ws.cell(r, j).border = BOX; ws.cell(r, j).font = F()
    ws.row_dimensions[1].height = 45
    ws.freeze_panes = "B3"
    col = {k: get_column_letter(j) for j, (k, _, _) in enumerate(CASE_COLS, 1)}
    last = get_column_letter(C_S0 + N_STREAMS - 1)
    dvs = DataValidation(type="list", formula1=f"=Fluids!$C${R_STREAM}:${last}${R_STREAM}", allow_blank=True,
                         showErrorMessage=True, errorStyle="warning", error="Not a stream on the Fluids sheet - 'preset:<key>' is also accepted.")
    ws.add_data_validation(dvs); dvs.add(f"{col['stream']}3:{col['stream']}52")
    for k, lst in (("location", "pipe,vapour_space,liquid_space"), ("orientation", "horizontal,vertical_up,vertical_down,angled")):
        dv = DataValidation(type="list", formula1=f'"{lst}"', allow_blank=True); ws.add_data_validation(dv); dv.add(f"{col[k]}3:{col[k]}52")
    lists = wb.create_sheet("Lists")
    for i, n in enumerate(names, 1):
        lists.cell(i, 1, n)
    lists.sheet_state = "hidden"
    info = wb.create_sheet("Instructions")
    for i, t in enumerate([
            "1. Fluids sheet: one column per H&MB stream - stream no., description, basis (mole/mass), P (barg), T (C), then the composition.",
            "   Blank component cells count as 0. The 'Sum check' row must show OK (total 100 +/- 0.5, or 1 +/- 0.005 for fractions).",
            "   Component names come from the drop-down; labels such as C1, nC4, i-Butane, H2S, CO2, H2O are also accepted. Unknown names are rejected, never guessed.",
            "2. Cases sheet: one scenario per row (row 2 is an example and is ignored). 'Stream no.' points to a Fluids column; one stream can feed many cases.",
            "   Pressure / temperature left blank take the stream values; a value in the case row overrides the stream.",
            "   'preset:<key>' in 'Stream no.' uses a typical composition (lean_natural_gas, sour_natural_gas_4.5pct_H2S, rich_associated_gas, condensate).",
            "3. Blank optional cells take the documented defaults (tagged 'default' in all outputs).",
            "4. Representative rate(s): 'at 0' (initial), 'at 600' (rate at a time), '0-600' (average between two times), 'seg 0,30,120,600' (one average per segment); combine with ';'.",
            "Run:  python -m ps_source from-excel cases.xlsx cases.yaml   then   python -m ps_source run cases.yaml --out runs/"], 1):
        info.cell(i, 1, t).font = F()
    info.column_dimensions["A"].width = 150
    wb.active = wb.sheetnames.index("Fluids")
    wb.save(path)


# ---------------- reader ----------------
def _key(v) -> str | None:
    if v is None or (isinstance(v, str) and not v.strip()):
        return None
    if isinstance(v, float) and v.is_integer():
        v = int(v)
    return str(v).strip()


def _basis(v) -> str:
    s = str(v or "mole").strip().lower().replace("%", "")
    if s in ("mole", "mol", "molar", "mol frac", "mole fraction"): return "mole"
    if s in ("mass", "wt", "weight", "mass frac", "mass fraction"): return "mass"
    raise ValueError(f"basis '{v}' - use mole or mass")


def read_fluids(wb) -> dict:
    if "Fluids" not in wb.sheetnames:
        raise ValueError("Workbook has no 'Fluids' sheet - create a new template with: python -m ps_source template <file>.xlsx")
    ws = wb["Fluids"]
    streams, errors = {}, []
    for j in range(C_S0, ws.max_column + 1):
        key = _key(ws.cell(R_STREAM, j).value)
        L = get_column_letter(j)
        if key is None:
            if any(ws.cell(r, j).value not in (None, "") for r in range(R_C0, R_TOTAL)):
                errors.append(f"Fluids column {L} has composition values but no stream number in row {R_STREAM}")
            continue
        if key in streams:
            errors.append(f"Fluids column {L}: stream '{key}' appears twice"); continue
        comp = {}
        for r in range(R_C0, ws.max_row + 1):
            lab = ws.cell(r, 1).value
            v = ws.cell(r, j).value
            if lab is not None and str(lab).strip().lower().startswith(("total", "sum check")):
                break
            if lab is None or not str(lab).strip():
                if v not in (None, ""):
                    errors.append(f"Fluids {L}{r}: value {v} has no component name in column A")
                continue
            if v in (None, ""):
                continue
            try:
                x = float(v)
            except (TypeError, ValueError):
                errors.append(f"Fluids {L}{r} ({lab}): '{v}' is not a number"); continue
            if x:
                comp[str(lab).strip()] = x
        try:
            basis = _basis(ws.cell(R_BASIS, j).value)
        except ValueError as e:
            errors.append(f"Fluids {L}{R_BASIS}: {e}"); basis = "mole"
        num = lambda r: None if ws.cell(r, j).value in (None, "") else float(ws.cell(r, j).value)  # noqa: E731
        streams[key] = {"column": L, "description": _key(ws.cell(R_DESC, j).value), "basis": basis,
                        "P_barg": num(R_P), "T_C": num(R_T), "composition": comp}
    return streams, errors


def read_template(xlsx, out_yaml, registry=None) -> int:
    from .case import PRESETS, parse_representative
    from .mixture_check import check
    if registry is None:
        from ps_core.registry import Registry
        registry = Registry.load()
    wb = load_workbook(xlsx, data_only=True)
    streams, errors = read_fluids(wb)
    ws = wb["Cases"]
    cases, checked = [], {}
    for r in range(3, ws.max_row + 1):
        v = {k: ws.cell(r, j).value for j, (k, _, _) in enumerate(CASE_COLS, 1)}
        if not v["case_id"]:
            continue
        cid = str(v["case_id"]).strip(); where = f"Cases row {r} ({cid})"
        skey = _key(v["stream"])
        P, T = v["P_barg"], v["T_C"]
        if skey is None:
            errors.append(f"{where}: 'Stream no.' is blank"); continue
        if skey.lower().startswith("preset:"):
            fl = {"preset": skey.split(":", 1)[1].strip()}
            src_pt = None
        else:
            s = streams.get(skey)
            if s is None:
                errors.append(f"{where}: stream '{skey}' is not on the Fluids sheet (streams: {', '.join(streams) or 'none'})"); continue
            if skey not in checked:
                checked[skey] = check(registry, items=list(s["composition"].items()), basis=s["basis"], presets=PRESETS)
            res = checked[skey]
            if res["status"] != "ok":
                msgs = res["errors"] + [f"unknown component '{u['typed']}'" + (f" (did you mean {', '.join(u['suggestions'])}?)" if u["suggestions"] else "")
                                        + (f" - {u['note']}" if u.get("note") else "") for u in res["unknown"]]
                errors.append(f"{where}: stream {skey} (Fluids column {s['column']}): " + "; ".join(msgs)); continue
            used = []
            if P in (None, ""): P = s["P_barg"]; used.append("P")
            if T in (None, ""): T = s["T_C"]; used.append("T")
            src = f"Excel Fluids sheet, stream {skey}" + (f"; {' and '.join(used)} from stream" if used else "")
            fl = {"composition": dict(s["composition"]), "basis": s["basis"], "source": src}
            if s["description"]: fl["name"] = s["description"]
        if P in (None, "") or T in (None, ""):
            errors.append(f"{where}: pressure and temperature are required (case row or stream)"); continue
        c = {"case_id": cid, "fluid": fl, "conditions": {"P_barg": float(P), "T_C": float(T)}}
        if v["title"]: c["title"] = str(v["title"])
        if v["volume_m3"]: c["inventory"] = {"volume_m3": float(v["volume_m3"])}
        rel = {}
        if v["hole_mm"]: rel["hole_mm"] = [float(x) for x in str(v["hole_mm"]).replace(",", ";").split(";") if x.strip()]
        for k in ("pipe_id_mm", "elevation_m"):
            if v[k] not in (None, ""): rel[k] = float(v[k])
        for k in ("location", "orientation"):
            if v[k]: rel[k] = str(v[k]).strip()
        if rel: c["release"] = rel
        iso = {}
        if v["esd_s"] not in (None, ""): iso["esd_s"] = None if str(v["esd_s"]).strip().lower() == "none" else float(v["esd_s"])
        if v["bdv_orifice_mm"]: iso["bdv"] = {"orifice_mm": float(v["bdv_orifice_mm"]), "delay_after_esd_s": float(v["bdv_delay_s"] or 0)}
        if iso: c["isolation"] = iso
        if v["representative"]:
            c.setdefault("options", {})["representative"] = parse_representative(str(v["representative"]))
        cases.append(c)
    if errors:
        raise ValueError("\n".join(errors))
    with open(out_yaml, "w", encoding="utf-8") as fh:
        yaml.safe_dump({"cases": cases}, fh, sort_keys=False)
    return len(cases)
