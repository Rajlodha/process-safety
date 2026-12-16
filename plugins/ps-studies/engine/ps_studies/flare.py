"""Flare radiation at grade for the peak blowdown rate: Chamberlain solid flame and API 521 point source."""
from __future__ import annotations

import math

import numpy as np

from ps_conseq import jetfire as jf
from ps_conseq.common import environment

LEVELS = [1.58, 4.73, 6.31, 9.46, 15.77]
R = 8.314462618
MODEL = {"wind_length_correction": False, "sep_cap_kW_m2": None, "two_phase_rules": False, "two_phase_threshold": 0.5}


def _grade(fl, env, H, levels, x_max=None):
    X = x_max or max(4 * fl["L_B_m"], 6 * H, 100.0)
    x = np.linspace(0.0, X, 301)
    pts = np.stack([x, np.zeros_like(x), np.zeros_like(x)], axis=1)
    q = jf.q_at(pts, fl, env, "maximum", coarse=True)
    return x, q


def _plan(fl, env, H, nx=71, ny=51):
    """Flux at grade on a plan grid around the stack (Chamberlain), x downwind."""
    X = max(4 * fl["L_B_m"], 6 * H, 100.0)
    xs = np.linspace(-0.4 * X, X, nx); ys = np.linspace(-0.5 * X, 0.5 * X, ny)
    XX, YY = np.meshgrid(xs, ys)
    pts = np.stack([XX.ravel(), YY.ravel(), np.zeros(XX.size)], axis=1)
    q = jf.q_at(pts, fl, env, "maximum", coarse=True).reshape(ny, nx)
    return {"x": xs.round(2).tolist(), "y": ys.round(2).tolist(), "q": q.round(4).tolist()}


def _reach(x, q, T):
    idx = np.where(q >= T)[0]
    return float(x[idx[-1]]) if idx.size else None


def evaluate_flare(s, registry, fluid, y, m_peak, qa, warn) -> dict:
    fs = s["flare"]
    H = float(fs["stack_height_m"])
    amb = s["ambient"]
    u_w = float(fs.get("wind_speed_m_s", 8.9))
    levels = sorted(fs.get("thresholds_kW_m2", LEVELS))
    limit = float(fs.get("grade_limit_kW_m2", 6.31))
    mach = float(fs.get("tip_mach", 0.5))
    comp = {i: v for i, v in zip(fluid.ids, y) if v > 1e-10}
    g, fuel = jf._fuel(registry, comp)
    T = (fs.get("exit_T_C", amb["T_C"])) + 273.15
    Pa = amb["P_kPa"] * 1000
    ph = g.flash_TP(T, Pa).phase("gas")
    M = g.MW / 1000
    k = (ph.gamma_real if ph and ph.gamma_real else 1.3)
    rho = Pa * M / (R * T)
    c = math.sqrt(k * R * T / M)
    if fs.get("tip_diameter_m"):
        d = float(fs["tip_diameter_m"]); u = m_peak / (rho * math.pi / 4 * d * d)
        tip = {"d_m": d, "u_m_s": u, "mach": u / c, "sized": False}
    else:
        u = mach * c; d = math.sqrt(4 * m_peak / (math.pi * rho * u))
        tip = {"d_m": d, "u_m_s": u, "mach": mach, "sized": True}
    env = environment({"T_C": amb["T_C"], "P_kPa": amb["P_kPa"], "RH_pct": amb["RH_pct"]}, {"speed_m_s": u_w})
    env["w_hat"] = np.array([1.0, 0.0, 0.0])
    js = {"m": m_peak, "u_j": u, "rho_j": rho, "w_liq": 0.0}
    j_hat = np.array([0.0, 0.0, 1.0])

    def chamb(Hh):
        fl = jf.flame(js, fuel, env, MODEL, j_hat, np.array([0.0, 0.0, Hh]))
        x, q = _grade(fl, env, Hh, levels)
        return fl, x, q

    def api(Hh, fl):
        a = jf.api521(js, fuel, fs.get("api521_F"), np.array(fl["axis"]), np.array([0.0, 0.0, Hh]), env["Pw"], levels,
                      np.array([1.0, 0.0, 0.0]), 0.0, [Hh], [])
        return a
    fl, x, q = chamb(H)
    a = api(H, fl)
    res = {"stack_height_m": H, "wind_m_s": u_w, "tip": tip, "fuel": {"LHV_MJ_kg": fuel["LHV"] / 1e6, "MW": fuel["MW"]}, "peak_rate_kg_s": m_peak,
           "chamberlain": {"flame": {k_: fl[k_] for k_ in ("L_B_m", "R_L_m", "W1_m", "W2_m", "alpha_deg", "liftoff_m", "SEP_kW_m2", "F_s", "Q_MW")},
                           "x_m": x.tolist(), "q_kW_m2": q.tolist(), "max_grade_kW_m2": float(q.max()),
                           "distances_m": {f"{L:g}": _reach(x, q, L) for L in levels}},
           "api521": {"L_m": a["L_m"], "F": a["F"], "x_m": a["x_m"], "q_kW_m2": a["q_down"], "max_grade_kW_m2": float(max(a["q_down"])),
                      "distances_m": a["down"]}, "grade_limit_kW_m2": limit}

    def min_height(model):
        def peak(Hh):
            f_ = jf.flame(js, fuel, env, MODEL, j_hat, np.array([0.0, 0.0, Hh]))
            if model == "chamberlain":
                return float(_grade(f_, env, Hh, levels)[1].max())
            return float(max(api(Hh, f_)["q_down"]))
        lo, hi = 1.0, 400.0
        if peak(lo) <= limit: return lo
        if peak(hi) > limit: return None
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if peak(mid) > limit: lo = mid
            else: hi = mid
            if hi - lo < 0.25: break
        return math.ceil(hi)
    res["chamberlain"]["plan"] = _plan(fl, env, H)
    res["min_stack_height_m"] = {"chamberlain": min_height("chamberlain"), "api521": min_height("api521")}
    qa.append({"check": "Flare tilt (Chamberlain vector-sum)", "detail": "flame tilt from the jet / wind velocity vector sum - relation recalled, not verified against the source", "status": "warn"})
    if tip["mach"] > 0.8:
        warn.append(f"Flare tip velocity is Mach {tip['mach']:.2f} at the peak rate.")
    return res
