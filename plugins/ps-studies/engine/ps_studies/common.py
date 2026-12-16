"""Shared pieces for psv-fire-case and depressurisation-check: spec loading and defaults, fluid, vessel,
API 521 fire heat input, API 520 gas sizing, API 526 orifice letters."""
from __future__ import annotations

import copy
import hashlib
import json
import math
import warnings
from pathlib import Path

import numpy as np
import yaml

import ps_studies  # noqa: F401  (path set-up)
from ps_blowdown.geometry import Vessel

HERE = Path(__file__).resolve().parents[2]          # plugin root
DATA = HERE / "data"
P_ATM = 101325.0
R = 8.314462618
G_ACC = 9.80665

# API 526 effective orifice areas (in2 -> mm2)
API526 = [("D", 0.110), ("E", 0.196), ("F", 0.307), ("G", 0.503), ("H", 0.785), ("J", 1.287), ("K", 1.838),
          ("L", 2.853), ("M", 3.60), ("N", 4.34), ("P", 6.38), ("Q", 11.05), ("R", 16.0), ("T", 26.0)]
API526_MM2 = [(k, v * 645.16) for k, v in API526]


class SpecError(ValueError):
    pass


def load(path) -> dict:
    p = Path(path)
    d = yaml.safe_load(p.read_text(encoding="utf-8"))
    if not isinstance(d, dict):
        raise SpecError("Spec must be a YAML mapping")
    d["_input_sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
    return d


def apply_defaults(spec: dict, defaults: dict, applied: list, prefix=()):
    """Fill missing keys from a nested {key: {value, source}} tree and record each default applied."""
    for k, node in defaults.items():
        if isinstance(node, dict) and "value" in node and "source" in node:
            if spec.get(k) is None and k not in spec:
                spec[k] = copy.deepcopy(node["value"])
                applied.append({"field": ".".join(prefix + (k,)), "value": spec[k], "source": node["source"]})
        elif isinstance(node, dict):
            sub = spec.setdefault(k, {})
            if not isinstance(sub, dict):
                raise SpecError(f"'{'.'.join(prefix + (k,))}' must be a mapping")
            apply_defaults(sub, node, applied, prefix + (k,))


def read_defaults(name: str) -> dict:
    return yaml.safe_load((DATA / name).read_text(encoding="utf-8"))


# ---------------------------------------------------------------- fluid
def fluid_composition(spec_fluid: dict) -> tuple[dict, str, str]:
    """(composition, basis, label). Either composition: {...} (+ basis) or preset: name (tagged PRESET)."""
    if not spec_fluid:
        raise SpecError("fluid: give composition (mole or mass) or preset")
    if spec_fluid.get("composition"):
        comp = {k: float(v) for k, v in spec_fluid["composition"].items() if float(v) > 0}
        return comp, spec_fluid.get("basis", "mole"), spec_fluid.get("label", "user composition")
    if spec_fluid.get("preset"):
        presets = yaml.safe_load((DATA / "fluid_presets.yaml").read_text(encoding="utf-8"))
        name = spec_fluid["preset"]
        if name not in presets:
            raise SpecError(f"Unknown fluid preset '{name}'. Available: {', '.join(presets)}")
        return dict(presets[name]["composition"]), "mole", f"PRESET {presets[name]['label']} - replace with H&MB data for design"
    raise SpecError("fluid: give composition (mole or mass) or preset")


def make_fluid(registry, spec_fluid: dict):
    from ps_core.fluid import Fluid
    from ps_blowdown.eos import build
    comp, basis, label = fluid_composition(spec_fluid)
    f = Fluid(registry, comp, basis)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        eos, fit = build(f)
    return f, eos, fit, label


def ideal_k(eos, y, T) -> float:
    cp = float(np.asarray(y) @ eos.cp_ig(T))
    return cp / (cp - R)


# ---------------------------------------------------------------- vessel
def vessel(v: dict) -> Vessel:
    o = v["orientation"]
    if o not in ("horizontal", "vertical", "sphere"):
        raise SpecError("vessel.orientation must be horizontal | vertical | sphere")
    D = float(v["id_m"])
    L = float(v.get("length_tt_m", 0.0)) if o != "sphere" else 0.0
    if o != "sphere" and L <= 0:
        raise SpecError("vessel.length_tt_m (tangent to tangent) is required for cylinders")
    return Vessel(o, D, L, v.get("head", "ellipsoidal_2to1"))


def level_m(v: dict, geo: Vessel) -> float:
    if v.get("level_m") is not None:
        return min(max(float(v["level_m"]), 0.0), geo.H)
    if v.get("level_pct") is not None:
        return min(max(float(v["level_pct"]), 0.0), 100.0) / 100.0 * geo.H
    return 0.0


def fire_height_limit(geo: Vessel, elevation_m: float, limit_m: float) -> float:
    """Height above the lowest inner point up to which the wall counts as fire-exposed (API 521: 7.6 m above
    grade; spheres: up to the equator or 7.6 m, whichever is greater)."""
    h = max(limit_m - elevation_m, 0.0)
    if geo.orientation == "sphere":
        h = max(h, geo.R)
    return min(h, geo.H)


def wetted_area(geo: Vessel, level: float, elevation_m: float, limit_m: float) -> float:
    return geo.A_wet(min(level, fire_height_limit(geo, elevation_m, limit_m)))


def environment_factor(f: dict, applied: list) -> tuple[float, str]:
    """API 521 environment factor F: user value, bare (1.0), or insulation equation F = k (904 - T_f) / (66570 t)."""
    if f.get("F") is not None:
        return float(f["F"]), "user value"
    ins = f.get("insulation")
    if ins:
        k, t, Tf = float(ins["k_W_mK"]), float(ins["thickness_mm"]) / 1000.0, float(ins.get("T_process_C", 100.0))
        F = k * (904.0 - Tf) / (66570.0 * t)
        F = min(max(F, 0.0), 1.0)
        return F, f"insulation (API 521 eq.): k {k:g} W/m K, {t * 1000:g} mm, process {Tf:g} C - insulation must stay in place in the fire (jacketing / banding)"
    applied.append({"field": "fire.F", "value": 1.0, "source": "API 521 environment factor for a bare vessel"})
    return 1.0, "bare vessel"


def api521_Q_W(F: float, A_w: float, drainage: str) -> float:
    """API 521 wetted-surface fire heat input (SI): 43 200 F A^0.82 W (adequate drainage and fire fighting),
    70 900 F A^0.82 W otherwise; A in m2."""
    c = 43200.0 if drainage == "adequate" else 70900.0
    return c * F * A_w ** 0.82 if A_w > 0 else 0.0


# ---------------------------------------------------------------- API 520 / 526
def api520_C(k: float) -> float:
    return 0.03948 * math.sqrt(k * (2.0 / (k + 1.0)) ** ((k + 1.0) / (k - 1.0)))


def api520_area_mm2(W_kg_h, P1_kPa, P2_kPa, T_K, Z, M, k, Kd=0.975, Kb=1.0, Kc=1.0) -> dict:
    """API 520 Part I gas / vapour sizing (SI). Critical: A = W/(C Kd P1 Kb Kc) sqrt(T Z / M).
    Sub-critical (conventional valve): A = W/(735 F2 Kd Kc) sqrt(Z T / (M P1 (P1 - P2)))."""
    rc = (2.0 / (k + 1.0)) ** (k / (k - 1.0))
    r = P2_kPa / P1_kPa
    if r <= rc:
        A = W_kg_h / (api520_C(k) * Kd * P1_kPa * Kb * Kc) * math.sqrt(T_K * Z / M)
        return {"A_mm2": A, "flow": "critical", "r_crit": rc, "C": api520_C(k)}
    F2 = math.sqrt(k / (k - 1.0) * r ** (2.0 / k) * (1.0 - r ** ((k - 1.0) / k)) / (1.0 - r))
    A = W_kg_h / (735.0 * F2 * Kd * Kc) * math.sqrt(Z * T_K / (M * P1_kPa * (P1_kPa - P2_kPa)))
    return {"A_mm2": A, "flow": "sub-critical", "r_crit": rc, "F2": F2}


def api526_select(A_mm2: float) -> dict:
    for k, a in API526_MM2:
        if a >= A_mm2:
            return {"letter": k, "n": 1, "A_mm2": a, "label": f"1 x {k}"}
    a = API526_MM2[-1][1]
    n = math.ceil(A_mm2 / a)
    return {"letter": "T", "n": n, "A_mm2": a, "label": f"{n} x T (multiple valves)"}


def sha(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()
