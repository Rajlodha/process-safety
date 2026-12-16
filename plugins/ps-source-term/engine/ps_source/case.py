"""Case input: schema, defaults, physical validation, resolution to an engine-ready case."""
from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path

import yaml
from jsonschema import Draft202012Validator

from ps_core.registry import Registry, UnknownComponent

HERE = Path(__file__).resolve().parents[2]
DEFAULTS = yaml.safe_load((HERE / "data" / "defaults.yaml").read_text(encoding="utf-8"))
PRESETS = yaml.safe_load((HERE / "data" / "fluid_presets.yaml").read_text(encoding="utf-8"))

CASE_SCHEMA = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "title": "ps-source-term case (schema 1.0)",
    "type": "object",
    "required": ["case_id", "fluid"],
    "additionalProperties": False,
    "properties": {
        "case_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"},
        "title": {"type": "string"},
        "status": {"enum": ["example", "draft", "confirmed"]},
        "fluid": {"type": "object", "additionalProperties": False,
                  "oneOf": [{"required": ["composition"]}, {"required": ["preset"]}, {"required": ["file"]}],
                  "properties": {
            "file": {"type": "string"}, "stream": {"type": "string", "pattern": "^(F[0-6]|X[1-5]-[GLW])$"},
            "name": {"type": "string"}, "basis": {"enum": ["mole", "mass"]}, "preset": {"type": "string"},
            "composition": {"type": "object", "minProperties": 1, "additionalProperties": {"type": "number", "minimum": 0}},
            "source": {"type": "string"}}},
        "conditions": {"type": "object", "required": ["P_barg", "T_C"], "additionalProperties": False, "properties": {
            "P_barg": {"type": "number", "exclusiveMinimum": 0}, "T_C": {"type": "number", "minimum": -200, "maximum": 600}}},
        "inventory": {"type": "object", "additionalProperties": False, "properties": {
            "volume_m3": {"type": "number", "exclusiveMinimum": 0},
            "pipe": {"type": "object", "required": ["length_m", "id_mm"], "additionalProperties": False,
                     "properties": {"length_m": {"type": "number", "exclusiveMinimum": 0}, "id_mm": {"type": "number", "exclusiveMinimum": 0}}}}},
        "release": {"type": "object", "additionalProperties": False, "properties": {
            "hole_mm": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0}, "minItems": 1},
            "pipe_id_mm": {"type": "number", "exclusiveMinimum": 0},
            "location": {"enum": ["pipe", "vapour_space", "liquid_space"]},
            "orientation": {"enum": ["horizontal", "vertical_up", "vertical_down", "angled"]},
            "elevation_m": {"type": "number"}, "liquid_head_m": {"type": "number", "minimum": 0},
            "position": {"type": "object", "properties": {"E": {"type": "number"}, "N": {"type": "number"}}},
            "bearing_deg": {"type": "number", "minimum": 0, "maximum": 360}}},
        "isolation": {"type": "object", "additionalProperties": False, "properties": {
            "esd_s": {"type": ["number", "null"], "minimum": 0},
            "bdv": {"type": ["object", "null"], "required": ["orifice_mm"], "additionalProperties": False,
                    "properties": {"orifice_mm": {"type": "number", "exclusiveMinimum": 0},
                                   "delay_after_esd_s": {"type": "number", "minimum": 0},
                                   "open_s": {"type": "number", "minimum": 0},
                                   "Cd": {"type": "number", "exclusiveMinimum": 0, "maximum": 1}}}}},
        "options": {"type": "object", "additionalProperties": False, "properties": {
            "Cd_gas": {"type": "number", "exclusiveMinimum": 0, "maximum": 1},
            "Cd_two_phase": {"type": "number", "exclusiveMinimum": 0, "maximum": 1},
            "Cd_liquid": {"type": "number", "exclusiveMinimum": 0, "maximum": 1},
            "averaging_windows_s": {"type": "array", "items": {"type": "array", "items": {"type": "number", "minimum": 0}, "minItems": 2, "maxItems": 2}},
            "representative": {"type": "array", "minItems": 1, "items": {"oneOf": [
                {"type": "object", "required": ["at_s"], "additionalProperties": False, "properties": {"at_s": {"type": "number", "minimum": 0}}},
                {"type": "object", "required": ["from_s", "to_s"], "additionalProperties": False,
                 "properties": {"from_s": {"type": "number", "minimum": 0}, "to_s": {"type": "number", "exclusiveMinimum": 0}}},
                {"type": "object", "required": ["segments_s"], "additionalProperties": False,
                 "properties": {"segments_s": {"type": "array", "items": {"type": "number", "minimum": 0}, "minItems": 2}}}]}},
            "output_interval_s": {"type": "number", "exclusiveMinimum": 0},
            "end_P_barg": {"type": "number", "minimum": 0}, "end_rate_kg_s": {"type": "number", "minimum": 0},
            "end_t_max_s": {"type": "number", "exclusiveMinimum": 0}, "liquid_model": {"enum": ["bernoulli", "hem"]},
            "low_T_flag_C": {"type": "number"}}},
    },
}
_VALIDATOR = Draft202012Validator(CASE_SCHEMA)


class CaseError(ValueError):
    pass


def load_cases(path: str | Path) -> list[dict]:
    data = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    cases = data["cases"] if isinstance(data, dict) and "cases" in data else [data]
    base = Path(path).resolve().parent
    for c in cases:                       # fluid files are resolved relative to the case file
        fl = c.get("fluid") if isinstance(c, dict) else None
        if isinstance(fl, dict) and isinstance(fl.get("file"), str) and not Path(fl["file"]).is_absolute():
            fl["file"] = str((base / fl["file"]).resolve())
    return cases


def _from_fluid_file(c: dict, warnings: list) -> None:
    """Fill c['fluid'] (composition, basis, name, source) and default conditions from a fluid file stream."""
    fl = c["fluid"]; p = Path(fl["file"])
    if not p.exists():
        raise CaseError(f"Fluid file not found: {p}")
    d = json.loads(p.read_text(encoding="utf-8"))
    if d.get("schema") != "fluid":
        raise CaseError(f"{p.name} is not a fluid file (schema '{d.get('schema')}')")
    sid = fl.get("stream", "F0")
    s = next((x for x in d["streams"] if x["id"] == sid), None)
    if s is None:
        raise CaseError(f"Stream {sid} is not in fluid {d['meta']['fluid_id']} (streams: {', '.join(x['id'] for x in d['streams'])})")
    if s["phase"] == "water":
        raise CaseError(f"Stream {sid} is free water - not a valid release fluid for the source term")
    m = d["meta"]
    fl["composition"] = {k: 100.0 * v for k, v in s["composition_mol"].items()}; fl["basis"] = "mole"
    fl["name"] = f"{m['fluid_id']} {sid} {s['name']}"
    fl["source"] = f"fluid file {m['fluid_id']}, stream {sid} ({s['name']}); results {m.get('results_sha256', '')[:12]}"
    fl["stream"] = sid
    fl["fluid_ref"] = {"fluid_id": m["fluid_id"], "stream": sid, "results_sha256": m.get("results_sha256"),
                       "input_sha256": m.get("input_sha256"), "status": m.get("status"), "file": p.name}
    Ps, Ts = (s["P_Pa"] - 101325.0) / 1e5, s["T_K"] - 273.15
    if "conditions" not in c:
        c["conditions"] = {"P_barg": round(Ps, 6), "T_C": round(Ts, 6)}
        fl["source"] += "; P and T from stream"
    elif sid != "F0" and (abs(c["conditions"]["P_barg"] - Ps) > 0.01 or abs(c["conditions"]["T_C"] - Ts) > 0.01):
        warnings.append(f"Stream {sid} is a phase defined at {Ps:.2f} barg / {Ts:.1f} C; the case uses "
                        f"{c['conditions']['P_barg']} barg / {c['conditions']['T_C']} C - the released fluid may not be single-phase")
    if m.get("status") != "confirmed":
        warnings.append(f"Fluid {m['fluid_id']} is status '{m.get('status')}' - confirm the fluid definition for design studies")
    if m.get("preset"):
        warnings.append(f"Fluid {m['fluid_id']} is based on the PRESET '{m['preset']}' (typical composition)")


def resolve(case: dict, registry: Registry) -> dict:
    """Validate a raw case and return {'resolved': ..., 'defaults_applied': [...], 'errors': [...], 'warnings': [...]}."""
    errors = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _VALIDATOR.iter_errors(case)]
    if errors:
        raise CaseError("Schema errors:\n  " + "\n  ".join(errors))
    c = copy.deepcopy(case)
    applied, warnings = [], []
    if "file" in c["fluid"]:
        _from_fluid_file(c, warnings)
    elif "conditions" not in c:
        raise CaseError("conditions (P_barg, T_C) are required unless the fluid comes from a fluid file")
    if "preset" in c["fluid"]:
        pre = PRESETS.get(c["fluid"]["preset"])
        if pre is None:
            raise CaseError(f"Unknown fluid preset '{c['fluid']['preset']}'. Available: {', '.join(PRESETS)}")
        c["fluid"]["composition"] = dict(pre["composition"]); c["fluid"]["basis"] = "mole"
        c["fluid"]["name"] = pre["label"]
        warnings.append(f"Fluid is the PRESET '{pre['label']}' (typical composition) - replace with project data for design studies")
    if c.get("status") == "example":
        warnings.append("EXAMPLE scenario: values are illustrative until the user confirms them (status: example)")

    def dflt(section: dict, key: str, dkey: str | None = None):
        dk = dkey or key
        if key not in section or section[key] is None and dk not in ("bdv",):
            section[key] = copy.deepcopy(DEFAULTS[dk]["value"])
            applied.append({"field": dk, "value": section[key], "source": DEFAULTS[dk]["source"]})

    rel = c.setdefault("release", {}); iso = c.setdefault("isolation", {}); opt = c.setdefault("options", {})
    inv = c.setdefault("inventory", {})
    for k in ("location", "orientation", "elevation_m", "liquid_head_m"): dflt(rel, k)
    if "hole_mm" not in rel:
        dflt(rel, "hole_mm")
        if "pipe_id_mm" in rel and DEFAULTS["add_full_bore"]["value"]:
            rel["hole_mm"] = sorted(set(rel["hole_mm"] + [rel["pipe_id_mm"]]))
            applied.append({"field": "add_full_bore", "value": rel["pipe_id_mm"], "source": DEFAULTS["add_full_bore"]["source"]})
    if "esd_s" not in iso: dflt(iso, "esd_s")
    if "bdv" not in iso:
        iso["bdv"] = None; applied.append({"field": "bdv", "value": None, "source": DEFAULTS["bdv"]["source"]})
    if "averaging_windows_s" in opt:            # legacy form -> representative
        rep = [{"from_s": a, "to_s": b} for a, b in opt.pop("averaging_windows_s")]
        opt.setdefault("representative", rep)
        warnings.append("options.averaging_windows_s is superseded by options.representative (converted)")
    for k in ("Cd_gas", "Cd_two_phase", "Cd_liquid", "representative", "output_interval_s", "end_P_barg", "end_rate_kg_s",
              "end_t_max_s", "liquid_model", "low_T_flag_C"):
        dflt(opt, k)
    c["fluid"].setdefault("basis", "mole")

    # physical / cross-field checks
    errs = []
    for lab in c["fluid"]["composition"]:
        try: registry.resolve(lab)
        except UnknownComponent as e: errs.append(str(e))
    if sum(c["fluid"]["composition"].values()) <= 0: errs.append("fluid.composition: fractions sum to zero")
    if "pipe" in inv and "volume_m3" not in inv:
        p = inv["pipe"]; inv["volume_m3"] = math.pi / 4 * (p["id_mm"] / 1000) ** 2 * p["length_m"]
    if iso["esd_s"] is not None and "volume_m3" not in inv:
        errs.append("inventory.volume_m3 (or inventory.pipe) is required when isolation is modelled (esd_s not null)")
    if "pipe_id_mm" in rel:
        big = [h for h in rel["hole_mm"] if h > rel["pipe_id_mm"] + 1e-9]
        if big: errs.append(f"release.hole_mm {big} larger than pipe_id_mm {rel['pipe_id_mm']}")
    if iso["bdv"]:
        if "open_s" in iso["bdv"]:
            errs.append("isolation.bdv.open_s is no longer used: the BDV opens after ESD - give isolation.bdv.delay_after_esd_s (0 = at ESD completion)")
        if iso["esd_s"] is None:
            errs.append("A BDV needs ESD isolation (isolation.esd_s); the BDV opens after ESD completion")
        if "delay_after_esd_s" not in iso["bdv"]:
            iso["bdv"]["delay_after_esd_s"] = 0.0
            applied.append({"field": "bdv_delay", "value": 0.0, "source": "Author default - BDV opens at ESD completion"})
    for r in opt["representative"]:
        if "from_s" in r and r["to_s"] <= r["from_s"]: errs.append(f"representative window {r['from_s']}-{r['to_s']} s has end <= start")
        if "segments_s" in r and any(b <= a for a, b in zip(r["segments_s"], r["segments_s"][1:])):
            errs.append(f"representative segments {r['segments_s']} must be strictly increasing")
    if c["conditions"]["P_barg"] < 0.5: warnings.append("Low stagnation pressure (< 0.5 barg): release may be subsonic and short")
    if errs:
        raise CaseError("Validation errors:\n  " + "\n  ".join(errs))
    canon = json.dumps(case, sort_keys=True, separators=(",", ":"))
    return {"resolved": c, "defaults_applied": applied, "warnings": warnings,
            "input_sha256": hashlib.sha256(canon.encode()).hexdigest()}


def input_table(res: dict) -> list[dict]:
    """Flat input table for confirmation and reports: field, value, tag (user/default)."""
    c, dset = res["resolved"], {d["field"] for d in res["defaults_applied"]}
    ex = c.get("status") == "example"
    utag = "EXAMPLE" if ex else "user"
    ctag = (f"PRESET: {c['fluid']['preset']}" if "preset" in c["fluid"] else utag)
    rows = [{"field": "Case ID", "value": c["case_id"], "tag": utag},
            {"field": "Composition (" + c["fluid"]["basis"] + ")", "value": ", ".join(f"{k} {v:g}" for k, v in c["fluid"]["composition"].items()), "tag": ctag},
            *([{"field": "Fluid source", "value": c["fluid"]["source"] + (f" ({c['fluid']['name']})" if c["fluid"].get("name") else ""), "tag": utag}]
              if c["fluid"].get("source") else []),
            {"field": "Pressure (barg)", "value": c["conditions"]["P_barg"], "tag": utag},
            {"field": "Temperature (C)", "value": c["conditions"]["T_C"], "tag": utag},
            {"field": "Inventory volume (m3)", "value": round(c["inventory"]["volume_m3"], 4) if "volume_m3" in c["inventory"] else "n/a (no isolation)", "tag": utag}]
    m = [("Hole sizes (mm)", ", ".join(f"{h:g}" for h in c["release"]["hole_mm"]), "hole_mm"), ("Release location", c["release"]["location"], "location"),
         ("Orientation", c["release"]["orientation"], "orientation"), ("Elevation (m)", c["release"]["elevation_m"], "elevation_m"),
         ("Liquid head (m)", c["release"]["liquid_head_m"], "liquid_head_m"), ("ESD isolation time (s)", c["isolation"]["esd_s"], "esd_s"),
         ("Blowdown valve", (f"{c['isolation']['bdv']['orifice_mm']:g} mm orifice, opens {c['isolation']['bdv'].get('delay_after_esd_s', 0):g} s after ESD "
                             f"(t = {c['isolation']['esd_s'] + c['isolation']['bdv'].get('delay_after_esd_s', 0):g} s)"
                             if c["isolation"]["bdv"] and c["isolation"]["esd_s"] is not None else "none"), "bdv"), ("Cd gas / two-phase / liquid",
          f"{c['options']['Cd_gas']} / {c['options']['Cd_two_phase']} / {c['options']['Cd_liquid']}", "Cd_gas"),
         ("Liquid discharge model", c["options"]["liquid_model"], "liquid_model"),
         ("Representative rate(s)", "; ".join(rep_label(r) for r in c["options"]["representative"]), "representative"),
         ("Output time step (s)", c["options"]["output_interval_s"], "output_interval_s"),
         ("End criteria", f"P < {c['options']['end_P_barg']} barg, rate < {c['options']['end_rate_kg_s']} kg/s, t > {c['options']['end_t_max_s']} s", "end_P_barg"),
         ("Low-temperature flag (C)", c["options"]["low_T_flag_C"], "low_T_flag_C")]
    end_user = not {"end_P_barg", "end_rate_kg_s", "end_t_max_s"} <= dset
    rows += [{"field": f, "value": v, "tag": (utag if (k == "end_P_barg" and end_user) else ("default" if k in dset else utag))}
             for f, v, k in m]
    return rows


def rep_label(r: dict) -> str:
    if "at_s" in r: return f"rate at t = {r['at_s']:g} s"
    if "from_s" in r: return f"average {r['from_s']:g}-{r['to_s']:g} s"
    return "segments " + ", ".join(f"{a:g}-{b:g} s" for a, b in zip(r["segments_s"], r["segments_s"][1:]))


def parse_representative(text: str) -> list[dict]:
    """'at 0; 0-600; seg 0,30,120,600'  ->  representative list (used by the Excel reader and the skill)."""
    out = []
    for part in [p.strip() for p in str(text).split(";") if p.strip()]:
        low = part.lower()
        if low.startswith("at"):
            out.append({"at_s": float(low[2:].strip().rstrip("s").strip())})
        elif low.startswith("seg"):
            vals = low.split(None, 1)[1].replace("s", "")
            out.append({"segments_s": [float(x) for x in vals.split(",") if x.strip()]})
        else:
            a, b = low.rstrip("s").split("-")
            out.append({"from_s": float(a), "to_s": float(b)})
    return out
