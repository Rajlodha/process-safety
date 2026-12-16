"""Mixture check (Card 0): parse a typed composition, map every label to the registry, check the sum.

Accepted text: "C1 82, C2 5.5, H2S 4.5" | "C1=82; C2=5.5" | "Methane: 82" | one component per line,
or "preset:<key>". Values may be percentages (sum ~100) or fractions (sum ~1).
Rules: labels are never guessed (unknown -> suggestions, status 'needs_input'); two labels for the
same component are rejected; a sum within +/-0.5 % of 100 (or 1) is normalised and noted, otherwise
the check fails and the user must correct the values.
"""
from __future__ import annotations

import re

from ps_core.registry import UnknownComponent
from ps_core import mixture as mx

SUM_TOL = 0.005          # relative: 99.5-100.5 % or 0.995-1.005
MAX_COMPONENTS = 15
_ITEM = re.compile(r"^\s*(?P<lab>.+?)\s*[=:\s]\s*(?P<val>[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*%?\s*$")
_ITEM_REV = re.compile(r"^\s*(?P<val>[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*%?\s+(?P<lab>.+?)\s*$")


def parse(text: str) -> list[tuple[str, float]]:
    items = []
    for raw in re.split(r"[,;\n\t]+", text.strip()):
        if not raw.strip():
            continue
        m = _ITEM.match(raw) or _ITEM_REV.match(raw)
        if not m:
            raise ValueError(f"Cannot read '{raw.strip()}' - write it as label and value, e.g. 'H2S 4.5'")
        items.append((m.group("lab").strip(), float(m.group("val"))))
    return items


def _flag_text(c) -> str:
    f = c.flags
    out = [k for k in ("toxic", "flammable", "inert") if f.get(k)]
    return ", ".join(out) if out else "-"


def check(registry, text: str | None = None, items: list[tuple[str, float]] | None = None,
          basis: str = "mole", presets: dict | None = None) -> dict:
    if text and text.strip().lower().startswith("preset:"):
        key = text.split(":", 1)[1].strip()
        if not presets or key not in presets:
            return {"status": "error", "errors": [f"Unknown preset '{key}'"], "rows": []}
        p = presets[key]
        items = list(p["composition"].items()); basis = p.get("basis", "mole")
    elif items is None:
        try:
            items = parse(text or "")
        except ValueError as e:
            return {"status": "error", "errors": [str(e)], "rows": []}
    errors, needs, rows, seen = [], [], [], {}
    if not items:
        errors.append("No components given")
    if len(items) > MAX_COMPONENTS:
        errors.append(f"{len(items)} components - at most {MAX_COMPONENTS} are supported; lump minor components first")
    for lab, val in items:
        row = {"typed": lab, "value": val}
        if val < 0:
            errors.append(f"{lab}: negative value {val}")
        try:
            c = registry.resolve(lab)
            row.update(id=c.id, name=c.name, flags=_flag_text(c))
            if c.id in seen:
                errors.append(f"'{lab}' and '{seen[c.id]}' are the same component ({c.name}) - give it once")
            seen[c.id] = lab
        except UnknownComponent as e:
            sug = [registry.get(i).name for i in e.suggestions]
            row.update(id=None, name=None, flags=None, suggestions=sug)
            needs.append({"typed": lab, "suggestions": sug,
                          "note": "C7+ / pseudo-components are not supported yet" if re.search(r"c\s*\d+\s*\+", lab.lower()) else None})
        rows.append(row)
    total = sum(v for _, v in items)
    scale = 100.0 if abs(total - 100.0) <= 100.0 * SUM_TOL else (1.0 if abs(total - 1.0) <= SUM_TOL else None)
    notes = []
    if scale is None and items:
        errors.append(f"Values sum to {total:g}; expected 100 (%) or 1 (fraction) within +/-{SUM_TOL:.1%}. Please correct.")
    elif items and abs(total - scale) > 1e-9:
        notes.append(f"Values sum to {total:g}; normalised to {scale:g}")
    for r in rows:
        r["normalised_pct"] = 100.0 * r["value"] / total if (scale is not None and total > 0) else None
    out = {"basis": basis, "sum": total, "rows": rows, "notes": notes, "errors": errors, "unknown": needs}
    if errors:
        out["status"] = "error"
    elif needs:
        out["status"] = "needs_input"
    else:
        comp = {r["id"]: r["value"] for r in rows}
        tox_ids = [r["id"] for r in rows if registry.get(r["id"]).flags.get("toxic")]
        summ = {"n_components": len(rows), "toxic_components": tox_ids,
                "flammable": mx.flammability(registry, comp).get("flammable")}
        if tox_ids:
            try:
                t = mx.toxicity(registry, comp if basis == "mole" else _mass_to_mole(registry, comp))
                d = t.get("default")
                summ["default_probit"] = (f"{registry.get(d['governing_component']).name} ({d['probit_set']})" if d
                                          else "none - AEGL hazard index only")
                summ["toxicity_warnings"] = t.get("warnings", [])
            except Exception as e:  # pragma: no cover - informative only
                summ["toxicity_warnings"] = [f"Toxicity summary not available: {e}"]
        out["summary"] = summ
        out["status"] = "ok"
        out["composition"] = {r["typed"]: r["value"] for r in rows}
    return out


def _mass_to_mole(registry, comp):
    n = {k: v / registry.get(k).mw for k, v in comp.items()}
    s = sum(n.values())
    return {k: v / s for k, v in n.items()}


def to_markdown(res: dict) -> str:
    unit = "mol%" if res.get("basis", "mole") == "mole" else "wt%"
    lines = [f"| Typed | Matched component | {unit} | Normalised | Flags |", "|---|---|---|---|---|"]
    for r in res["rows"]:
        name = r["name"] or ("NOT FOUND" + (f" - did you mean {', '.join(r['suggestions'])}?" if r.get("suggestions") else ""))
        nm = "" if r["normalised_pct"] is None else f"{r['normalised_pct']:.4g}"
        lines.append(f"| {r['typed']} | {name} | {r['value']:g} | {nm} | {r['flags'] or ''} |")
    s = res.get("summary", {})
    tail = f"{len(s.get('toxic_components', []))} toxic; default probit {s['default_probit']}" if s.get("default_probit") else ""
    lines.append(f"| **Sum** | | **{res['sum']:g}** | {'100' if res['status'] == 'ok' else ''} | {tail} |")
    return "\n".join(lines)
