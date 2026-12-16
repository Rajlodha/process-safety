"""Mixture flammability, explosion reactivity and toxicity.

Inputs are a vapour-phase composition (the cloud as released, before mixing with air):
`{component_id: mole_fraction}` resolved against the registry. All toxic concentrations are ppm
(v/v) of the RELEASED MIXTURE in air unless stated.

Methods
-------
Flammability (method 'le_chatelier_inert_dilution'):
    LFL_comb = 1 / sum(x_i / LFL_i) over combustibles, x_i = y_i / y_comb   (Le Chatelier)
    LFL_mix  = LFL_comb / y_comb       (non-combustibles, incl. water vapour, treated as pure diluent)
    UFL likewise. Diluent-rich mixtures (inert : combustible > 1) are flagged: simple dilution
    over-states UFL (inerts narrow the range) and may call a non-flammable mixture flammable.
VCE reactivity:
    the most reactive class among combustibles holding >= `share` (default 10 %) of the combustible
    fraction; if none reaches the share, the class of the largest combustible.
Toxicity:
    * Default ('most toxic component'): the component with the lowest mixture-basis LC50 at the
      reference duration (LC50_i / y_i) governs; its probit is re-expressed on the mixture basis:
      Pr = a' + b ln(C_mix^n t), a' = a_ppm + b n ln(y_i).
    * Optional 'additive' mixture probit: LC_p,mix(t) = [sum y_i / LC_p,i(t)]^-1 over toxic components,
      fitted to Pr = a + b ln(C^n t) by least squares over p = 1-99 % and t = 10-120 min; fit quality
      reported.
    * AEGL hazard index: HI = sum C_i / AEGL_i(t); mixture-equivalent AEGL = [sum y_i / AEGL_i(t)]^-1
      (additive, as in DOE PAC mixture methodology). NR / missing values are excluded and listed.
"""
from __future__ import annotations

import math
from statistics import NormalDist

from .registry import MOLAR_VOLUME_25C_L, Component, Registry

REACT_ORDER = {"low": 0, "medium": 1, "high": 2}


def _resolve(registry: Registry, ys: dict[str, float]) -> list[tuple[Component, float]]:
    tot = sum(ys.values())
    if tot <= 0:
        raise ValueError("Empty composition")
    return [(registry.resolve(k), v / tot) for k, v in ys.items() if v > 0]


# --------------------------------------------------------------------------- flammability
def flammability(registry: Registry, ys: dict[str, float]) -> dict:
    items = _resolve(registry, ys)
    comb = [(c, y) for c, y in items if c.flags["flammable"]]
    y_c = sum(y for _, y in comb)
    out = {"method": "Le Chatelier on combustible basis + inert dilution",
           "combustible_fraction": y_c, "diluent_fraction": 1.0 - y_c, "contributions": [], "flags": []}
    if y_c == 0:
        out.update(flammable=False, LFL_vol_pct=None, UFL_vol_pct=None, half_LFL_vol_pct=None)
        out["flags"].append("No combustible components")
        return out
    sl = su = 0.0
    for c, y in comb:
        f = c.data["flammability"]
        lfl, ufl = f.get("lfl_vol_pct"), f.get("ufl_vol_pct")
        if lfl is None or ufl is None:
            raise ValueError(f"{c.id}: missing LFL/UFL in registry")
        x = y / y_c
        sl += x / lfl["value"]; su += x / ufl["value"]
        out["contributions"].append({"id": c.id, "x_comb": x, "LFL": lfl["value"], "UFL": ufl["value"],
                                     "source": lfl["source"], "quality": lfl.get("quality")})
        if lfl.get("quality") == "computed":
            out["flags"].append(f"{c.id}: LFL/UFL estimated ({lfl['source']})")
    lfl_c, ufl_c = 1.0 / sl, 1.0 / su
    lfl_m, ufl_m = lfl_c / y_c, min(100.0, ufl_c / y_c)
    ratio = (1.0 - y_c) / y_c
    flammable = lfl_m < ufl_m and lfl_m < 100.0
    out.update(flammable=flammable, LFL_comb_basis=lfl_c, UFL_comb_basis=ufl_c,
               LFL_vol_pct=lfl_m if flammable else None, UFL_vol_pct=ufl_m if flammable else None,
               half_LFL_vol_pct=lfl_m / 2 if flammable else None, diluent_to_combustible=ratio)
    if ratio > 1.0:
        out["flags"].append(f"Diluent:combustible = {ratio:.2f} > 1: UFL over-stated by simple dilution; "
                            "check flammability against a flammability diagram")
    oxid = [c.id for c, _ in items if c.id in ("oxygen", "chlorine", "nitrogen-dioxide")]
    if oxid:
        out["flags"].append(f"Oxidiser(s) present ({', '.join(oxid)}) treated as diluent; limits not valid for "
                            "oxidiser-enriched mixtures")
    return out


def vce_reactivity(registry: Registry, ys: dict[str, float], share: float = 0.10) -> dict:
    items = [(c, y) for c, y in _resolve(registry, ys) if c.flags["flammable"]]
    if not items:
        return {"class": None, "notes": ["No combustible components"]}
    y_c = sum(y for _, y in items)
    rated = [(c, y / y_c, c.data["vce"]["reactivity"]["class"]) for c, y in items]
    qualifying = [r for r in rated if r[1] >= share]
    if qualifying:
        gov = max(qualifying, key=lambda r: (REACT_ORDER[r[2]], r[1]))
        rule = f"most reactive component with >= {share:.0%} of combustibles"
    else:
        gov = max(rated, key=lambda r: r[1])
        rule = "no component reaches the share threshold: class of the largest combustible"
    su = [(x, c.data["vce"]["burning_velocity_m_s"]) for c, x, _ in rated]
    su_mix = sum(x * s["value"] for x, s in su) if all(s is not None for _, s in su) else None
    notes = []
    hi_minor = [c.id for c, x, cl in rated if cl == "high" and x < share]
    if hi_minor:
        notes.append(f"High-reactivity component(s) below threshold: {', '.join(hi_minor)} - consider sensitivity case")
    return {"class": gov[2], "governing_component": gov[0].id, "rule": rule,
            "burning_velocity_m_s_estimate": su_mix,
            "burning_velocity_note": None if su_mix is not None else "Not all combustibles have a registry burning velocity",
            "components": [{"id": c.id, "x_comb": x, "class": cl} for c, x, cl in rated], "notes": notes}


# --------------------------------------------------------------------------- toxicity
def _ppm_probit(c: Component, p: dict) -> tuple[float, float, float]:
    """Return (a, b, n) with C in ppm and t in min."""
    a, b, n = p["a"], p["b"], p["n"]
    if p["c_unit"] == "mg/m3":
        a = a + b * n * math.log(c.mw / MOLAR_VOLUME_25C_L)
    if p["t_unit"] == "s":
        a = a + b * math.log(60.0)
    return a, b, n


def _lc(a: float, b: float, n: float, prob: float, t: float) -> float:
    pr = 5.0 + NormalDist().inv_cdf(prob)
    return (math.exp((pr - a) / b) / t) ** (1.0 / n)


def toxicity(registry: Registry, ys: dict[str, float], basis_order=("rivm", "hse-derived"),
             t_ref_min: float = 60.0) -> dict:
    """Mixture toxic criteria. Returns the default (most-toxic-component) mixture probit, the optional
    additive mixture probit, and per-component data. Concentrations: ppm of released mixture."""
    items = _resolve(registry, ys)
    comps, warnings_ = [], []
    for c, y in items:
        if not c.flags["toxic"]:
            continue
        p, fell_back = c.probit_for_basis(basis_order)
        if p is None:
            warnings_.append(f"{c.id}: toxic but no probit relation; covered by AEGL hazard index only")
            continue
        if fell_back:
            warnings_.append(f"{c.id}: none of {list(basis_order)} available; used '{p['id']}'")
        a, b, n = _ppm_probit(c, p)
        lc50_mix = _lc(a, b, n, 0.5, t_ref_min) / y
        comps.append({"id": c.id, "y": y, "set": p["id"], "a_ppm": a, "b": b, "n": n,
                      "LC50_component_ppm": lc50_mix * y, "LC50_mixture_basis_ppm": lc50_mix})
    out = {"basis_order": list(basis_order), "t_ref_min": t_ref_min, "components": comps, "warnings": warnings_}
    if not comps:
        out["default"] = None
        return out
    gov = min(comps, key=lambda d: d["LC50_mixture_basis_ppm"])
    out["default"] = {"method": "most toxic component", "governing_component": gov["id"], "probit_set": gov["set"],
                      "a": gov["a_ppm"] + gov["b"] * gov["n"] * math.log(gov["y"]), "b": gov["b"], "n": gov["n"],
                      "c_unit": "ppm of mixture", "t_unit": "min",
                      "note": f"Selected by lowest mixture-basis LC50 at {t_ref_min:g} min; other toxics ignored"}
    out["additive"] = _additive_fit(comps) if len(comps) > 1 else dict(out["default"], method="additive (single toxic component)")
    return out


def _additive_fit(comps: list[dict]) -> dict:
    probs = [0.01, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99]
    times = [10.0, 20.0, 30.0, 60.0, 120.0]
    rows = []
    for t in times:
        for p in probs:
            inv = sum(d["y"] / _lc(d["a_ppm"], d["b"], d["n"], p, t) for d in comps)
            rows.append((math.log(1.0 / inv), math.log(t), 5.0 + NormalDist().inv_cdf(p)))
    # least squares Pr = a + b1 lnC + b2 ln t  (3x3 normal equations)
    X = [(1.0, lc, lt) for lc, lt, _ in rows]; Y = [pr for *_, pr in rows]
    A = [[sum(x[i] * x[j] for x in X) for j in range(3)] for i in range(3)]
    v = [sum(x[i] * y for x, y in zip(X, Y)) for i in range(3)]
    a0, b1, b2 = _solve3(A, v)
    pred = [a0 + b1 * x[1] + b2 * x[2] for x in X]
    ss_res = sum((y - q) ** 2 for y, q in zip(Y, pred)); ybar = sum(Y) / len(Y)
    r2 = 1.0 - ss_res / sum((y - ybar) ** 2 for y in Y)
    return {"method": "additive (fitted)", "a": a0, "b": b2, "n": b1 / b2, "c_unit": "ppm of mixture", "t_unit": "min",
            "fit_R2": r2, "fit_max_abs_residual_probit": max(abs(y - q) for y, q in zip(Y, pred)),
            "fit_range": "P 1-99 %, t 10-120 min",
            "note": "Toxic fractions summed (sum y_i / LC_i = 1/LC_mix); optional alternative to the default"}


def _solve3(A, v):
    import copy
    M = [row[:] + [vv] for row, vv in zip(copy.deepcopy(A), v)]
    for i in range(3):
        piv = max(range(i, 3), key=lambda r: abs(M[r][i])); M[i], M[piv] = M[piv], M[i]
        for r in range(3):
            if r != i:
                f = M[r][i] / M[i][i]
                M[r] = [a - f * b for a, b in zip(M[r], M[i])]
    return [M[i][3] / M[i][i] for i in range(3)]


def probit_value(model: dict, c_mix_ppm: float, t_min: float) -> float:
    return model["a"] + model["b"] * math.log(c_mix_ppm ** model["n"] * t_min)


def aegl_mixture(registry: Registry, ys: dict[str, float], level: int, t_min: float, scope: str = "toxic") -> dict:
    """Mixture-equivalent AEGL (ppm of mixture) by the additive hazard-index rule, at any duration.
    scope='toxic' (default): only components flagged toxic contribute; flammable-only hydrocarbons
    (e.g. propane, hexane) are assessed for flammability, not toxicity. scope='all': every component
    with an AEGL contributes (DOE PAC-style)."""
    if scope not in ("toxic", "all"):
        raise ValueError("scope must be 'toxic' or 'all'")
    items = [(c, y) for c, y in _resolve(registry, ys) if scope == "all" or c.flags["toxic"]]
    terms, excluded, flags, no_aegl = [], [], [], []
    for c, y in items:
        r = c.aegl_at(level, t_min)
        if r is None:
            if c.flags["toxic"]:
                no_aegl.append(c.id)
            continue
        if r.value is None:
            excluded.append(c.id); continue
        terms.append({"id": c.id, "y": y, "AEGL_ppm": r.value, "method": r.method})
        flags += [f"{c.id}: {f}" for f in r.flags if "LEL" not in f]
    if not terms:
        return {"level": level, "t_min": t_min, "value_ppm": None, "excluded_NR": excluded, "terms": [],
                "toxic_without_aegl": no_aegl, "scope": scope}
    inv = sum(d["y"] / d["AEGL_ppm"] for d in terms)
    for d in terms:
        d["share_of_HI"] = d["y"] / d["AEGL_ppm"] / inv
    gov = max(terms, key=lambda d: d["share_of_HI"])
    return {"level": level, "t_min": t_min, "value_ppm": 1.0 / inv, "governing_component": gov["id"],
            "method": "additive hazard index (sum C_i / AEGL_i = 1)", "terms": terms,
            "excluded_NR": excluded, "toxic_without_aegl": no_aegl, "flags": flags, "scope": scope}
