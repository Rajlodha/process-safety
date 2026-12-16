"""Jet fire (skill 'jet-fire'): Chamberlain solid-flame model driven by a ps-source-term result.

Per hole and per state (t = 0, each representative rate, and a time series along the release):
  jet state: release rate m, expanded-jet velocity u_j, density rho_j and liquid fraction from the source-term
  engine (re-created at the stagnation pressure P(t)); LHV, stoichiometric air and MW of the released fluid.
  Chamberlain (1987) as given in the TNO Yellow Book (CPR14E, ch. 6):
    D_s = sqrt(4 m / (pi u_j rho_air)); W = 1 / (1 + AFR_stoich)
    L_B0 = Y D_s with  C_a Y^(5/3) + C_b Y^(2/3) - C_c = 0,  C_a = 0.024 (g D_s / u_j^2)^(1/3), C_b = 0.2, C_c = (2.85 / W)^(2/3)
    Ri(L) = (g / (D_s^2 u_j^2))^(1/3) L;  r_w = u_w / u_j
    L_B = L_B0 [x (0.51 exp(-0.4 u_w) + 0.49) if wind_length_correction]
    lift-off b = L_B sin(K a) / sin(a),  K = 0.185 exp(-20 r_w) + 0.015;  R_L = sqrt(L_B^2 - b^2 sin^2 a) - b cos a
    W1 = D_s (13.5 exp(-6 r_w) + 1.5) (1 - (1 - (rho_air/rho_j)^0.5 / 15) exp(-70 Ri(D_s) C' r_w)),  C' = 1000 exp(-100 r_w) + 0.8
    W2 = L_B (0.18 exp(-1.5 r_w) + 0.31) (1 - 0.47 exp(-25 r_w))
    A = pi/4 (W1^2 + W2^2) + pi/2 (W1 + W2) sqrt(R_L^2 + ((W2 - W1)/2)^2)
    F_s = 0.21 exp(-0.00323 u_j) + 0.11;  SEP = F_s m LHV / A  (capped)
  Flame direction: vector sum of jet and wind velocities (API 521-style tilt); a = angle between hole axis and flame.
  Two-phase / liquid jets (Cook modifications, as described in RIVM report 620550005): flame mass = min(release -
  rainout, 3 x flashed vapour); F_s x min((MW/21)^0.5, 1.69) for MW > 21; lift-off 1.5 % of L_B for horizontal jets.
Radiation: numerical view factor of the frustum (radiation.py), transmissivity per surface patch, maximum-oriented
target by default. Dose = integral q^(4/3) dt over the exposure window; TNO (Green Book) and Eisenberg lethality probits.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import warnings
from pathlib import Path

import numpy as np
import yaml
from jsonschema import Draft202012Validator

import ps_conseq
from ps_conseq import radiation as rad
import ps_source  # noqa: F401  (engine path set-up)
from ps_core.fluid import Fluid, P_ATM
from ps_source.path import Isentrope
from ps_source import discharge as dis
from ps_source.blowdown import _value_at

G = 9.80665
M_AIR = 0.0289647
R_GAS = 8.314462618
HERE = Path(__file__).resolve().parents[2]
DEFAULTS = yaml.safe_load((HERE / "data" / "jetfire_defaults.yaml").read_text(encoding="utf-8"))
SCHEMA_VERSION = "1.0"
_num = {"type": "number"}
SCHEMA = {
    "$schema": "https://json-schema.org/draft/2020-12/schema", "title": "ps-consequence jet fire case (schema 1.0)",
    "type": "object", "additionalProperties": False, "required": ["jetfire_id", "source_term"],
    "properties": {
        "jetfire_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"}, "title": {"type": "string"},
        "source_term": {"type": "string"}, "rainout": {"type": "string"},
        "holes_mm": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0}, "minItems": 1},
        "location": {"type": "object", "additionalProperties": False, "properties": {"E": _num, "N": _num, "bearing_deg": _num}},
        "origin": {"type": "object", "additionalProperties": False, "required": ["lat", "lon"], "properties": {
            "lat": {"type": "number", "minimum": -85, "maximum": 85}, "lon": {"type": "number", "minimum": -180, "maximum": 180}}},
        "ambient": {"type": "object", "additionalProperties": False, "properties": {
            "T_C": {"type": "number", "minimum": -40, "maximum": 50}, "RH_pct": {"type": "number", "minimum": 0, "maximum": 100},
            "P_kPa": {"type": "number", "minimum": 80, "maximum": 110}}},
        "wind": {"type": "object", "additionalProperties": False, "properties": {
            "speed_m_s": {"type": "number", "minimum": 0, "maximum": 40}, "from_deg": {"type": ["number", "null"]}}},
        "model": {"type": "object", "additionalProperties": False, "properties": {
            "wind_length_correction": {"type": "boolean"}, "sep_cap_kW_m2": {"type": ["number", "null"], "exclusiveMinimum": 0},
            "two_phase_rules": {"type": "boolean"}, "two_phase_threshold": {"type": "number", "minimum": 0, "maximum": 1},
            "api521_F": {"type": ["number", "null"], "exclusiveMinimum": 0, "maximum": 1}}},
        "receptor": {"type": "object", "additionalProperties": False, "properties": {
            "height_m": {"type": "number", "minimum": 0}, "orientation": {"enum": ["maximum", "horizontal", "vertical"]}}},
        "thresholds_kW_m2": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0}, "minItems": 1, "maxItems": 8},
        "distances_m": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0}, "minItems": 1, "maxItems": 5},
        "receptors": {"type": "array", "maxItems": 20, "items": {"type": "object", "additionalProperties": False, "required": ["name", "E", "N"],
                      "properties": {"name": {"type": "string"}, "E": _num, "N": _num, "z": {"type": "number", "minimum": 0}}}},
        "exposure": {"type": "object", "additionalProperties": False, "properties": {
            "t_exposure_s": {"type": "number", "exclusiveMinimum": 0}, "t_ignition_s": {"type": "number", "minimum": 0}}},
        "time_series": {"type": "object", "additionalProperties": False, "properties": {"max_points": {"type": "integer", "minimum": 10, "maximum": 400}}},
    },
}
_V = Draft202012Validator(SCHEMA)
ASSUMPTIONS = [
    "Jet state (rate, expanded velocity, density, liquid fraction) re-created with the ps-source-term engine at each time; checked against the source-term file at t = 0.",
    "Flame shape and surface emissive power: Chamberlain (1987) solid-flame frustum model as given in the TNO Yellow Book (CPR14E). Still-air flame length unless the wind length correction is switched on.",
    "Flame direction from the vector sum of jet and wind velocities; buoyancy not included in the direction (small for high-momentum jets).",
    "Liquid-dominated two-phase / liquid jets (orifice liquid mass fraction >= the two-phase threshold, default 0.5): Cook modifications (flame mass limited to 3 x flashed vapour and to the non-rained-out mass, F_s increased by (MW/21)^0.5 up to 1.69, lift-off 1.5 % of the flame length for horizontal jets); rainout from a rainout file if given, otherwise none.",
    "Radiation: numerical view factor of the frustum surface (target oriented for maximum flux unless stated), transmissivity tau = min(1, 2.02 (P_w X)^-0.09) per surface patch; no shielding by structures or ground reflection.",
    "Dose = integral of q^(4/3) over the exposure window, with the flux following the time-varying release; lethality by the TNO (Green Book) and Eisenberg probits for unprotected people.",
    "API 521 comparison: flame length L = 0.00326 Q^0.478 (Q in W), fraction radiated F = 0.2 (MW <= 20) or 0.3 (heavier hydrocarbons) unless given, point source at the flame centre along the vector-sum flame direction, q = tau F Q / (4 pi D^2). The Brzustowski & Sommer flame-centre method is not included (equations not verified).",
    "Impingement on the ground or equipment (e.g. vertical-down jets near grade) is outside the model: flame parts below ground are ignored and a warning is given.",
]


class JetFireError(ValueError):
    pass


# ---------------- case ----------------
def load(path) -> dict:
    d = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    base = Path(path).resolve().parent
    for k in ("source_term", "rainout"):
        if isinstance(d.get(k), str) and not Path(d[k]).is_absolute():
            d[k] = str((base / d[k]).resolve())
    return d


def resolve(spec: dict) -> dict:
    errs = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _V.iter_errors(spec)]
    if errs:
        raise JetFireError("Schema errors:\n  " + "\n  ".join(errs))
    s = copy.deepcopy(spec); applied = []
    p = Path(s["source_term"])
    if not p.exists():
        raise JetFireError(f"Source term file not found: {p}")
    st = json.loads(p.read_text(encoding="utf-8"))
    if st.get("schema") != "source_term":
        raise JetFireError(f"{p.name} is not a source-term results file")
    ro = None
    if s.get("rainout"):
        q = Path(s["rainout"])
        if not q.exists():
            raise JetFireError(f"Rainout file not found: {q}")
        ro = json.loads(q.read_text(encoding="utf-8"))
        if ro.get("schema") != "rainout" or ro["meta"]["source_term"].get("results_sha256") != st["meta"].get("results_sha256"):
            raise JetFireError("Rainout file is not for this source term (results fingerprint differs)")

    def dflt(sec, key, path_):
        node = DEFAULTS
        for k in path_: node = node[k]
        if key not in sec:
            sec[key] = copy.deepcopy(node["value"]); applied.append({"field": ".".join(path_), "value": sec[key], "source": node["source"]})
    for sec, keys in (("ambient", ("T_C", "RH_pct", "P_kPa")), ("wind", ("speed_m_s", "from_deg")),
                      ("model", ("wind_length_correction", "sep_cap_kW_m2", "two_phase_rules", "two_phase_threshold", "api521_F")), ("receptor", ("height_m", "orientation")),
                      ("exposure", ("t_exposure_s", "t_ignition_s")), ("time_series", ("max_points",))):
        d = s.setdefault(sec, {})
        for k in keys: dflt(d, k, (sec, k))
    for k in ("thresholds_kW_m2", "distances_m"):
        if k not in s:
            s[k] = list(DEFAULTS[k]["value"]); applied.append({"field": k, "value": s[k], "source": DEFAULTS[k]["source"]})
    rel = st["inputs"]["release"]
    loc = s.setdefault("location", {})
    pos = rel.get("position") or {}
    for k, v in (("E", pos.get("E", 0.0)), ("N", pos.get("N", 0.0)), ("bearing_deg", rel.get("bearing_deg", 90.0))):
        if k not in loc:
            loc[k] = v; applied.append({"field": f"location.{k}", "value": v, "source": "source term" if (k in pos or (k == "bearing_deg" and "bearing_deg" in rel)) else "default (0, 0; jet towards East)"})
    s.setdefault("receptors", [])
    holes = [h["hole_mm"] for h in st["holes"]]
    if "holes_mm" in s and any(h not in holes for h in s["holes_mm"]):
        raise JetFireError(f"Hole sizes must be among {holes}")
    canon = json.dumps({k: s[k] for k in sorted(s) if k != "title"}, sort_keys=True) + st["meta"].get("results_sha256", "") + \
        ((ro or {}).get("meta", {}).get("results_sha256") or "")
    return {"spec": s, "st": st, "ro": ro, "defaults_applied": applied, "input_sha256": hashlib.sha256(canon.encode()).hexdigest()}


# ---------------- flame model ----------------
def solve_Y(Ca: float, Cb: float, Cc: float) -> float:
    lo, hi = 1e-3, 1e6
    f = lambda y: Ca * y ** (5 / 3) + Cb * y ** (2 / 3) - Cc  # noqa: E731
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if f(mid) > 0: hi = mid
        else: lo = mid
    return math.sqrt(lo * hi)


def unit(v):
    v = np.asarray(v, float); n = np.linalg.norm(v)
    return v / n if n > 0 else v


def jet_axis(orientation: str, bearing_deg: float) -> np.ndarray:
    b = math.radians(bearing_deg)
    h = np.array([math.sin(b), math.cos(b), 0.0])
    return {"vertical_up": np.array([0.0, 0.0, 1.0]), "vertical_down": np.array([0.0, 0.0, -1.0]),
            "angled": unit(h + np.array([0.0, 0.0, 1.0]))}.get(orientation, h)


def flame(js: dict, fuel: dict, env: dict, model: dict, j_hat: np.ndarray, origin: np.ndarray) -> dict:
    """js: m, u_j, rho_j, w_liq, x_rain. Returns geometry (base, axis, lengths, widths) and SEP."""
    m, uj, rhoj = js["m"], js["u_j"], js["rho_j"]
    # Cook rules only for liquid-dominated releases (liquid at the orifice, not mist condensed in a gas jet's expansion)
    two = model["two_phase_rules"] and js.get("w_liq_stag", 0.0) >= model["two_phase_threshold"] and js["w_liq"] > 0.01
    notes = []
    m_fl = m
    if two:
        vap = m * (1 - js["w_liq"])
        m_fl = min(m * (1 - js.get("x_rain", 0.0)), 3 * vap)
        if m_fl < m: notes.append(f"two-phase: flame mass {m_fl:.4g} of {m:.4g} kg/s (3 x flashed vapour / rainout limit)")
    if m_fl <= 0 or uj <= 0:
        return None
    rho_a = env["rho_air"]
    Ds = math.sqrt(4 * m_fl / (math.pi * uj * rho_a))
    W = 1.0 / (1.0 + fuel["AFR"])
    Ca, Cb, Cc = 0.024 * (G * Ds / uj ** 2) ** (1 / 3), 0.2, (2.85 / W) ** (2 / 3)
    Y = solve_Y(Ca, Cb, Cc)
    LB0 = Y * Ds
    kri = (G / (Ds ** 2 * uj ** 2)) ** (1 / 3)
    Ri_L, Ri_D = kri * LB0, kri * Ds
    uw = env["u_w"]; rw = uw / uj
    LB = LB0 * ((0.51 * math.exp(-0.4 * uw) + 0.49) if model["wind_length_correction"] else 1.0)
    f_hat = unit(uj * j_hat + uw * env["w_hat"])
    alpha = math.acos(max(-1.0, min(1.0, float(j_hat @ f_hat))))
    K = 0.185 * math.exp(-20 * rw) + 0.015
    if two and abs(j_hat[2]) < 0.5:
        b = 0.015 * LB
    else:
        b = LB * math.sin(K * alpha) / math.sin(alpha) if alpha > 1e-6 else K * LB
    RL = math.sqrt(max(LB ** 2 - (b * math.sin(alpha)) ** 2, 0.0)) - b * math.cos(alpha)
    Cp_ = 1000 * math.exp(-100 * rw) + 0.8
    W1 = Ds * (13.5 * math.exp(-6 * rw) + 1.5) * (1 - (1 - math.sqrt(rho_a / rhoj) / 15) * math.exp(-70 * Ri_D * Cp_ * rw))
    W2 = LB * (0.18 * math.exp(-1.5 * rw) + 0.31) * (1 - 0.47 * math.exp(-25 * rw))
    A = math.pi / 4 * (W1 ** 2 + W2 ** 2) + math.pi / 2 * (W1 + W2) * math.sqrt(RL ** 2 + ((W2 - W1) / 2) ** 2)
    Fs = 0.21 * math.exp(-0.00323 * uj) + 0.11
    if two and fuel["MW"] > 21.0:
        Fs *= min(math.sqrt(fuel["MW"] / 21.0), 1.69)
    Q = m_fl * fuel["LHV"]
    SEP = Fs * Q / A
    capped = False
    if model["sep_cap_kW_m2"] and SEP > model["sep_cap_kW_m2"] * 1000:
        SEP = model["sep_cap_kW_m2"] * 1000; capped = True; notes.append("SEP capped")
    C0 = origin + b * j_hat
    return {"m_flame_kg_s": m_fl, "D_s_m": Ds, "W_stoich": W, "Y": Y, "L_B0_m": LB0, "L_B_m": LB, "Ri_LB0": Ri_L, "Ri_Ds": Ri_D,
            "r_w": rw, "alpha_deg": math.degrees(alpha), "liftoff_m": b, "R_L_m": RL, "W1_m": W1, "W2_m": W2, "area_m2": A,
            "F_s": Fs, "Q_MW": Q / 1e6, "SEP_kW_m2": SEP / 1000, "SEP_capped": capped, "two_phase_rules": two,
            "base": C0.tolist(), "axis": f_hat.tolist(), "tip": (C0 + RL * f_hat).tolist(), "notes": notes}


def api521(js, fuel, F_user, f_hat, origin, Pw, levels, hdir, z, distances, receptors):
    """API 521 point-source model: L = 0.00326 Q^0.478 (Q in W), F by fuel (0.2 methane-rich, 0.3 heavier), source at the
    flame centre (L/2 along the vector-sum flame direction), q = tau F Q / (4 pi D^2)."""
    Q = js["m"] * fuel["LHV"]
    L = 0.00326 * Q ** 0.478
    F = F_user if F_user else (0.2 if fuel["MW"] <= 20.0 else 0.3)
    c = origin + 0.5 * L * np.asarray(f_hat)

    def q(pts):
        d = np.linalg.norm(np.atleast_2d(pts) - c, axis=1)
        d = np.maximum(d, 0.5)
        t_ = np.minimum(1.0, 2.02 * np.maximum(Pw * d, 1e-9) ** -0.09)
        return t_ * F * Q / (4 * math.pi * d * d) / 1000.0
    x = np.linspace(0, max(4 * L, 50.0), 400)[1:]
    for _ in range(10):
        if q([[origin[0] + x[-1] * hdir[0], origin[1] + x[-1] * hdir[1], z]])[0] < min(levels): break
        x = x * 1.6
    qd = q(np.stack([origin[0] + x * hdir[0], origin[1] + x * hdir[1], np.full_like(x, z)], axis=1))
    down = {}
    for T in levels:
        idx = np.where(qd >= T)[0]
        down[f"{T:g}"] = float(x[idx[-1]]) if idx.size else None
    return {"Q_MW": Q / 1e6, "L_m": L, "F": F, "centre": c.tolist(), "x_m": x.tolist(), "q_down": qd.tolist(), "down": down,
            "q_at_distances": [float(v) for v in q(np.array([[origin[0] + d * hdir[0], origin[1] + d * hdir[1], z] for d in distances]))],
            "receptors": [float(v) for v in q(np.array([[r["E"], r["N"], r.get("z", z)] for r in receptors]))] if receptors else []}


def mesh_of(fl, coarse=False):
    n = (24, 32, 5) if coarse else (40, 48, 8)
    return rad.frustum_mesh(np.array(fl["base"]), np.array(fl["axis"]), fl["R_L_m"], fl["W1_m"], fl["W2_m"], *n)


def q_at(points, fl, env, orient, coarse=False):
    pts = np.atleast_2d(points)
    sep = fl["SEP_kW_m2"] * 1000
    q = np.minimum(rad.flux(pts, mesh_of(fl, coarse), sep, env["Pw"], orient), sep)   # quadrature near the surface: q <= SEP
    ins = rad.inside_frustum(pts, np.array(fl["base"]), np.array(fl["axis"]), fl["R_L_m"], fl["W1_m"], fl["W2_m"], tol=1e-3 * fl["R_L_m"])
    q[ins] = sep
    return q / 1000.0                                           # kW/m2


def ground_dir(fl, j_hat):
    h = np.array([fl["axis"][0], fl["axis"][1], 0.0])
    if np.linalg.norm(h) < 1e-6:
        h = np.array([j_hat[0], j_hat[1], 0.0])
    if np.linalg.norm(h) < 1e-6:
        h = np.array([1.0, 0.0, 0.0])
    return unit(h)


def axis_profile(fl, env, orient, origin, h, z, thresholds, coarse=False):
    """q along the horizontal line through the release point in direction h (downstream) and -h (upstream)."""
    qmin = min(thresholds)
    X = max(2.0 * fl["L_B_m"], 20.0)
    for _ in range(12):
        if q_at([origin[0] + X * h[0], origin[1] + X * h[1], z], fl, env, orient, coarse)[0] < qmin: break
        X *= 1.6
    x = np.concatenate((np.linspace(0, X, 241)[1:],))
    pts = np.stack([origin[0] + x * h[0], origin[1] + x * h[1], np.full_like(x, z)], axis=1)
    q = q_at(pts, fl, env, orient, coarse)
    ptsu = np.stack([origin[0] - x * h[0], origin[1] - x * h[1], np.full_like(x, z)], axis=1)
    qu = q_at(ptsu, fl, env, orient, coarse)

    def reach(xs, qs, T):
        idx = np.where(qs >= T)[0]
        if idx.size == 0: return None
        i = idx[-1]
        if i == len(xs) - 1: return float(xs[-1])
        x0, x1, q0, q1 = xs[i], xs[i + 1], qs[i], qs[i + 1]
        return float(x0 + (math.log(q0) - math.log(T)) / (math.log(q0) - math.log(max(q1, 1e-12))) * (x1 - x0)) if q1 > 0 else float(x0)
    return {"x_m": x.tolist(), "q_down": q.tolist(), "q_up": qu.tolist(),
            "down": {f"{T:g}": reach(x, q, T) for T in thresholds}, "up": {f"{T:g}": reach(x, qu, T) for T in thresholds}}


def contour_grid(fl, env, orient, origin, z, thresholds, half):
    n = 81
    xs = np.linspace(origin[0] - half, origin[0] + half, n); ys = np.linspace(origin[1] - half, origin[1] + half, n)
    XX, YY = np.meshgrid(xs, ys)
    pts = np.stack([XX.ravel(), YY.ravel(), np.full(XX.size, z)], axis=1)
    q = q_at(pts, fl, env, orient, coarse=True).reshape(n, n)
    return xs, ys, q


def contour_lines(xs, ys, q, thresholds):
    import contourpy
    gen = contourpy.contour_generator(xs, ys, q, line_type="Separate")
    out = {}
    for T in thresholds:
        out[f"{T:g}"] = [ln.tolist() for ln in gen.lines(T)]
    return out


# ---------------- evaluation ----------------
def _fuel(registry, comp):
    f = Fluid(registry, {k: v for k, v in comp.items() if v > 0})
    c = f.combustion()
    if not c.get("combustible"):
        raise JetFireError("Released fluid is not combustible")
    return f, {"LHV": c["LHV_MJ_kg_mixture"] * 1e6, "AFR": c["air_kg_per_kg"], "MW": f.MW, "stoich_vol_pct": c["stoich_conc_vol_pct"]}


def evaluate(res: dict, registry) -> dict:
    s, st, ro = res["spec"], res["st"], res["ro"]
    amb = s["ambient"]; Ta = amb["T_C"] + 273.15; Pa = amb["P_kPa"] * 1000
    env = {"rho_air": Pa * M_AIR / (R_GAS * Ta), "Pw": amb["RH_pct"] / 100 * rad.psat_water(Ta), "u_w": s["wind"]["speed_m_s"]}
    inp = st["inputs"]; rel = inp["release"]; opt = inp["options"]
    loc = s["location"]
    j_hat = jet_axis(rel.get("orientation", "horizontal"), loc["bearing_deg"])
    frm = s["wind"]["from_deg"]
    if frm is None:
        jh = np.array([j_hat[0], j_hat[1], 0.0])
        env["w_hat"] = unit(jh) if np.linalg.norm(jh) > 1e-6 else np.array([1.0, 0.0, 0.0])
        wind_txt = "blowing along the jet direction (default)"
    else:
        r = math.radians(frm); env["w_hat"] = -np.array([math.sin(r), math.cos(r), 0.0]); wind_txt = f"from {frm:g} deg"
    origin = np.array([loc["E"], loc["N"], rel.get("elevation_m", 1.0)])
    z_r = s["receptor"]["height_m"]; orient = s["receptor"]["orientation"]; T_list = sorted(s["thresholds_kW_m2"])
    fluid, fuel = _fuel(registry, st["fluid"]["released_composition"])
    T0 = inp["conditions"]["T_C"] + 273.15; P0 = inp["conditions"]["P_barg"] * 1e5 + P_ATM
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        path = Isentrope(fluid, T0, P0)
    warn, qa, holes_out = [], [], []
    if rel.get("orientation") == "vertical_down":
        warn.append("Vertical-down release: the flame impinges on the ground - outside the model; flame below grade ignored")
    for w in st.get("warnings", []):
        if "PRESET" in w: warn.append(w)
    ro_by = {h["hole_mm"]: h for h in (ro or {}).get("holes", [])}

    def jet_state(h, t, m_override=None):
        ser = h["series"]
        Ps = _value_at(ser["t_s"], ser["P_Pa"], t)
        m = _value_at(ser["t_s"], ser["rate_kg_s"], t) if m_override is None else m_override
        reg = dis.regime(path, Ps)
        rg = "two-phase" if (reg == "liquid" and opt.get("liquid_model") == "hem") else reg
        fl = dis.mass_flux(path, Ps, rg, rel.get("liquid_head_m", 0.0))
        e = dis.expanded_state(path, Ps, fl, max(m, 1e-12), rg)
        xr = 0.0
        if h["hole_mm"] in ro_by:
            rs = ro_by[h["hole_mm"]]["series"]
            xr = _value_at(rs["t_s"], rs["rainout_fraction"], t) / max(e["liquid_mass_fraction"], 1e-12) if e["liquid_mass_fraction"] > 0 else 0.0
            xr = min(max(xr, 0.0), 1.0) * e["liquid_mass_fraction"]
        return {"t_s": t, "P_Pa": Ps, "m": m, "u_j": e["velocity_m_s"], "w_liq_stag": path.wliq_at(Ps), "rho_j": e["density_kg_m3"], "T_j": e["temperature_K"],
                "w_liq": e["liquid_mass_fraction"], "x_rain": xr, "regime": rg, "expanded": e}

    for h in st["holes"]:
        if "holes_mm" in s and h["hole_mm"] not in s["holes_mm"]:
            continue
        ser = h["series"]; dur = h["totals"]["duration_s"]
        if h["initial"]["rate_kg_s"] <= 0:
            continue
        cases = [("Initial (t = 0)", 0.0, None)]
        for rr in h["representative_rates"]:
            if rr["rate_kg_s"] is None or rr["rate_kg_s"] <= 0: continue
            if rr["kind"] == "at":
                cases.append((rr["label"], rr["t_s"], None))
            else:
                ts, rs = ser["t_s"], ser["rate_kg_s"]
                tstar = next((t for t, r_ in zip(ts, rs) if r_ <= rr["rate_kg_s"] and t >= rr["window_s"][0]), rr["window_s"][0])
                cases.append((rr["label"], tstar, rr["rate_kg_s"]))
        case_out = []
        for k, (lab, t, mo) in enumerate(cases):
            js = jet_state(h, t, mo)
            if k == 0:
                ref = h["expanded"]
                dv = max(abs(js["u_j"] - ref["velocity_m_s"]) / ref["velocity_m_s"], abs(js["rho_j"] - ref["density_kg_m3"]) / ref["density_kg_m3"])
                qa.append({"status": "pass" if dv < 1e-6 else "fail", "check": f"{h['hole_mm']:g} mm: t = 0 jet state matches the source-term file",
                           "detail": f"max relative difference {dv:.1e}"})
            fl = flame(js, fuel, env, s["model"], j_hat, origin)
            if fl is None:
                continue
            hdir = ground_dir(fl, j_hat)
            prof = axis_profile(fl, env, orient, origin, hdir, z_r, T_list)
            at_d = q_at(np.array([[origin[0] + d * hdir[0], origin[1] + d * hdir[1], z_r] for d in s["distances_m"]]), fl, env, orient)
            rec = []
            for r_ in s["receptors"]:
                rz = r_.get("z", z_r)
                rec.append({"name": r_["name"], "q_kW_m2": float(q_at([r_["E"], r_["N"], rz], fl, env, orient)[0])})
            ap = api521(js, fuel, s["model"].get("api521_F"), np.array(fl["axis"]), origin, env["Pw"], T_list, hdir, z_r, s["distances_m"], s["receptors"])
            c = {"label": lab, "t_s": t, "api521": ap, "jet": {k2: js[k2] for k2 in ("m", "u_j", "rho_j", "T_j", "w_liq", "w_liq_stag", "x_rain", "regime", "P_Pa")},
                 "flame": fl, "direction_ground": hdir.tolist(), "profile": prof,
                 "q_at_distances": [{"distance_m": d, "q_kW_m2": float(v)} for d, v in zip(s["distances_m"], at_d)], "receptors": rec}
            if True:                                            # contour grid for every case
                reachs = [v for v in list(prof["down"].values()) + list(prof["up"].values()) if v]
                half = 1.15 * max(reachs + [fl["L_B_m"] + fl["W2_m"], 10.0])
                xs, ys, qg = contour_grid(fl, env, orient, origin, z_r, T_list, half)
                c["grid"] = {"x": xs.tolist(), "y": ys.tolist(), "q": np.round(qg, 4).tolist()}
                c["contours"] = contour_lines(xs, ys, qg, T_list)
                lat = {}
                perp = np.array([-hdir[1], hdir[0]])
                for T, lines in c["contours"].items():
                    w_ = 0.0
                    for ln in lines:
                        a = np.asarray(ln) - origin[:2]
                        if a.size: w_ = max(w_, float(np.max(np.abs(a @ perp))))
                    lat[T] = w_ if lines else None
                c["lateral_halfwidth_m"] = lat
            r_max = max(fl["W1_m"], fl["W2_m"]) / 2
            if k == 0 and abs(j_hat[2]) < 0.5 and r_max > origin[2]:
                warn.append(f"{h['hole_mm']:g} mm: flame reaches grade (half-width {r_max:.1f} m > release height {origin[2]:.1f} m) - "
                            "ground interaction not modelled; flame below grade ignored")
            case_out.append(c)
        # ---- time series ----
        tmax = dur
        nmax = s["time_series"]["max_points"]
        grid = sorted(set([0.0] + [e_["t_s"] for e_ in h.get("events", []) if 0 < e_["t_s"] < tmax] +
                          list(np.linspace(0, tmax, min(nmax, max(2, int(tmax // 10) + 1))))))
        tl = {"t_s": [], "m_kg_s": [], "m_flame_kg_s": [], "L_B_m": [], "SEP_kW_m2": [], "Q_MW": [], "u_j": [],
              "q_distances": [[] for _ in s["distances_m"]], "reach_down": {f"{T:g}": [] for T in T_list},
              "q_receptors": [[] for _ in s["receptors"]]}
        for t in grid:
            js = jet_state(h, float(t))
            fl = flame(js, fuel, env, s["model"], j_hat, origin) if js["m"] > 0 else None
            tl["t_s"].append(float(t)); tl["m_kg_s"].append(js["m"]); tl["u_j"].append(js["u_j"])
            if fl is None:
                for k2 in ("m_flame_kg_s", "L_B_m", "SEP_kW_m2", "Q_MW"): tl[k2].append(0.0)
                for lst in tl["q_distances"] + tl["q_receptors"]: lst.append(0.0)
                for T in T_list: tl["reach_down"][f"{T:g}"].append(None)
                continue
            tl["m_flame_kg_s"].append(fl["m_flame_kg_s"]); tl["L_B_m"].append(fl["L_B_m"]); tl["SEP_kW_m2"].append(fl["SEP_kW_m2"]); tl["Q_MW"].append(fl["Q_MW"])
            hdir = ground_dir(fl, j_hat)
            pts = [[origin[0] + d * hdir[0], origin[1] + d * hdir[1], z_r] for d in s["distances_m"]] + \
                  [[r_["E"], r_["N"], r_.get("z", z_r)] for r_ in s["receptors"]]
            qq = q_at(np.array(pts), fl, env, orient, coarse=True)
            for i in range(len(s["distances_m"])): tl["q_distances"][i].append(float(qq[i]))
            for i in range(len(s["receptors"])): tl["q_receptors"][i].append(float(qq[len(s["distances_m"]) + i]))
            pr = axis_profile(fl, env, orient, origin, hdir, z_r, T_list, coarse=True)
            for T in T_list: tl["reach_down"][f"{T:g}"].append(pr["down"][f"{T:g}"])
        # ---- dose at receptors and at the distances ----
        t_i, t_e = s["exposure"]["t_ignition_s"], s["exposure"]["t_exposure_s"]

        def dose(qs):
            tt = np.array(tl["t_s"]); qq = np.array(qs) * 1000.0
            a, b_ = t_i, min(t_i + t_e, tt[-1])
            if b_ <= a: return 0.0
            xs_ = np.unique(np.concatenate(([a, b_], tt[(tt > a) & (tt < b_)])))
            qv = np.interp(xs_, tt, qq) ** (4 / 3)
            return float(np.trapezoid(qv, xs_))
        for i, r_ in enumerate(s["receptors"]):
            dv = dose(tl["q_receptors"][i])
            case_out[0]["receptors"][i].update(dose_time_varying=rad.lethality(dv),
                                              dose_fixed=rad.lethality((case_out[0]["receptors"][i]["q_kW_m2"] * 1000) ** (4 / 3) * t_e))
        for i, d in enumerate(s["distances_m"]):
            case_out[0]["q_at_distances"][i].update(dose_time_varying=rad.lethality(dose(tl["q_distances"][i])),
                                                    dose_fixed=rad.lethality((case_out[0]["q_at_distances"][i]["q_kW_m2"] * 1000) ** (4 / 3) * t_e))
        if t_e > dur:
            warn.append(f"{h['hole_mm']:g} mm: exposure window ({t_e:g} s) is longer than the release ({dur:.0f} s); dose counts only the fire duration")
        # ---- QA ----
        fl0 = case_out[0]["flame"]
        Q = fl0["Q_MW"]
        api = 0.00326 * (Q * 1e6) ** 0.478
        low = 2.8893 * Q ** 0.3728
        qa.append({"status": "info", "check": f"{h['hole_mm']:g} mm: flame length cross-check (t = 0)",
                   "detail": f"Chamberlain {fl0['L_B_m']:.1f} m; API 521-type L = 0.00326 Q^0.478 -> {api:.1f} m; Lowesmith 2.8893 Q^0.3728 -> {low:.1f} m (Q = {Q:.1f} MW)"})
        if fl0["two_phase_rules"]:
            qa.append({"status": "info", "check": f"{h['hole_mm']:g} mm: two-phase jet", "detail": "Cook modifications applied; " + "; ".join(fl0["notes"])})
        if fl0["SEP_capped"]:
            qa.append({"status": "info", "check": f"{h['hole_mm']:g} mm: SEP capped", "detail": f"at {s['model']['sep_cap_kW_m2']:g} kW/m2"})
        holes_out.append({"hole_mm": h["hole_mm"], "duration_s": dur, "cases": case_out, "time_series": tl,
                          "rainout_used": h["hole_mm"] in ro_by})
    # QA: view factor accuracy against the analytical vertical cylinder (Mudan / SFPE)
    qa.append(_vf_check())
    m = st["meta"]
    out = {"schema": "jet_fire", "schema_version": SCHEMA_VERSION,
           "meta": {"engine": f"ps_conseq {ps_conseq.__version__}", "jetfire_id": s["jetfire_id"], "title": s.get("title", ""),
                    "input_sha256": res["input_sha256"], "registry": registry.stamp(),
                    "source_term": {"case_id": m["case_id"], "results_sha256": m.get("results_sha256"), "file": Path(s["source_term"]).name,
                                    "fluid_ref": m.get("fluid_ref"), "fluid_preset": m.get("fluid_preset")},
                    "rainout": ({"rainout_id": ro["meta"]["rainout_id"], "results_sha256": ro["meta"].get("results_sha256")} if ro else None)},
           "inputs": s, "defaults_applied": res["defaults_applied"], "fuel": {**fuel, "LHV_MJ_kg": fuel["LHV"] / 1e6},
           "environment": {"air_density_kg_m3": env["rho_air"], "water_partial_pressure_Pa": env["Pw"], "wind": wind_txt},
           "release": {"origin": origin.tolist(), "jet_axis": j_hat.tolist(), "orientation": rel.get("orientation"), "elevation_m": origin[2]},
           "holes": holes_out, "qa": qa, "warnings": warn, "assumptions": ASSUMPTIONS}
    out["geo"] = geo_export(out, s.get("origin"))
    return out


def _vf_check() -> dict:
    """Numerical view factor vs analytical vertical cylinder (target at ground, facing the axis)."""
    R, H, X = 2.0, 10.0, 8.0
    mesh = rad.frustum_mesh(np.array([0, 0, 1e-6]), np.array([0, 0, 1.0]), H, 2 * R, 2 * R, 60, 72, 10)
    num = rad.flux(np.array([[X, 0, 0.0]]), mesh, 1.0, 0.0, "vertical")[0]
    S, h = X / R, H / R
    A = (h * h + S * S + 1) / (2 * S)
    Fv = (1 / (math.pi * S)) * math.atan(h / math.sqrt(S * S - 1)) - (h / (math.pi * S)) * math.atan(math.sqrt((S - 1) / (S + 1))) + \
         (A * h / (math.pi * S * math.sqrt(A * A - 1))) * math.atan(math.sqrt((A + 1) * (S - 1) / ((A - 1) * (S + 1))))
    dev = (num - Fv) / Fv
    return {"status": "pass" if abs(dev) < 0.02 else "warn", "check": "View factor: numerical mesh vs analytical vertical cylinder (R 2 m, H 10 m, X 8 m)",
            "detail": f"{num:.4f} vs {Fv:.4f} ({dev:+.2%})"}


def geo_export(out: dict, origin_ll):
    """GeoJSON (local E/N metres, plus WGS84 if an origin lat/lon is given) and KML of the t = 0 contours."""
    feats, kml = [], []
    lat0 = lon0 = None
    if origin_ll:
        lat0, lon0 = origin_ll["lat"], origin_ll["lon"]

    def ll(E, N):
        return [lon0 + E / (111320.0 * math.cos(math.radians(lat0))), lat0 + N / 111320.0]
    for h in out["holes"]:
        c = h["cases"][0]
        for T, lines in c.get("contours", {}).items():
            for ln in lines:
                if len(ln) < 2: continue
                coords = [ll(p[0], p[1]) for p in ln] if lat0 is not None else [[p[0], p[1]] for p in ln]
                feats.append({"type": "Feature", "properties": {"hole_mm": h["hole_mm"], "q_kW_m2": float(T), "case": c["label"],
                                                                "crs": "WGS84" if lat0 is not None else "local E/N (m)"},
                              "geometry": {"type": "LineString", "coordinates": [[round(a, 7 if lat0 is not None else 3), round(b, 7 if lat0 is not None else 3)] for a, b in coords]}})
                if lat0 is not None:
                    kml.append((h["hole_mm"], T, coords))
    gj = {"type": "FeatureCollection", "features": feats}
    k = None
    if kml:
        pm = "".join(f"<Placemark><name>{hm:g} mm - {T} kW/m2</name><LineString><tessellate>1</tessellate><coordinates>"
                     + " ".join(f"{a:.7f},{b:.7f},0" for a, b in co) + "</coordinates></LineString></Placemark>" for hm, T, co in kml)
        k = f'<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>{out["meta"]["jetfire_id"]} jet fire</name>{pm}</Document></kml>'
    return {"geojson": gj, "kml": k}
