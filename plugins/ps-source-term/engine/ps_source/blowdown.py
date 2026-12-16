"""Time-varying release: fed until ESD, then isolated-inventory depressurisation (+ optional BDV after ESD).

Inventory model (v1): homogeneous, adiabatic, isentropic contents of fixed volume V. Inventory mass
m0 = rho_mix(P0, T0) * V. After isolation the stagnation state follows the inventory isentrope with
rho = m / V. Integration: explicit midpoint (RK2); step <= 1 % of inventory and <= the output interval,
with steps aligned to ESD, BDV opening and representative-rate times.
The BDV opens `delay_after_esd_s` after ESD completion (never before isolation).
"""
from __future__ import annotations

import bisect
import math

from ps_core.fluid import P_ATM
from .discharge import mass_flux, regime
from .path import Isentrope

KEYS = ("t_s", "P_Pa", "T_K", "inventory_kg", "rate_kg_s", "bdv_rate_kg_s",
        "released_atm_kg", "released_flare_kg", "regime", "choked")


def simulate(path: Isentrope, V: float, hole_d: float, Cd: dict, esd_s: float | None, bdv: dict | None,
             end: dict, liquid_model: str = "bernoulli", head_m: float = 0.0, extra_times=(20.0,),
             dt_max: float = 10.0) -> dict:
    A = math.pi / 4 * hole_d ** 2
    A_bdv = math.pi / 4 * bdv["orifice_mm"] ** 2 / 1e6 if bdv else 0.0
    t_bdv = (esd_s + bdv.get("delay_after_esd_s", 0.0)) if (bdv and esd_s is not None) else None
    m0 = path.rho_at(path.P0) * V
    P_end_abs = P_ATM + end["P_barg"] * 1e5
    t_max, rate_min = end["t_max_s"], end["rate_kg_s"]

    def rates(P):
        reg = regime(path, P)
        rg = "two-phase" if (reg == "liquid" and liquid_model == "hem") else reg
        fl = mass_flux(path, P, rg, head_m)
        cd = Cd["liquid"] if rg == "liquid" else (Cd["gas"] if rg == "gas" else Cd["two_phase"])
        hole = cd * A * fl["G"]
        b = 0.0
        if A_bdv:
            flb = mass_flux(path, P, "two-phase" if rg == "liquid" else rg)
            b = bdv.get("Cd", 0.85) * A_bdv * flb["G"]
        return hole, b, rg, fl

    t, m, P = 0.0, m0, path.P0
    hole0, _, reg0, fl0 = rates(P)
    m_hole = m_bdv = 0.0
    rows = [(0.0, P, path.T_at(P), m, hole0, 0.0, 0.0, 0.0, reg0, fl0["choked"])]
    events, stop = [], None
    # --- fed period: stagnation held at P0 (the system supplies the inventory) ---
    t_fed = t_max if esd_s is None else min(esd_s, t_max)
    if t_fed > 0:
        marks = sorted({x for x in list(extra_times) + [k * dt_max for k in range(1, int(t_fed / dt_max) + 1)] if 0 < x < t_fed} | {t_fed})
        for tk in marks:
            m_hole += hole0 * (tk - t); t = tk
            rows.append((t, P, path.T_at(P), m, hole0, 0.0, m_hole, 0.0, reg0, fl0["choked"]))
    if esd_s is None:
        stop = "maximum duration (no isolation)"
    elif esd_s <= t_max:
        events.append({"t_s": esd_s, "event": "ESD isolation complete"})
    if t_bdv is not None:
        events.append({"t_s": t_bdv, "event": f"BDV opens ({bdv.get('delay_after_esd_s', 0.0):g} s after ESD)"})
    if t_bdv is not None and stop is None and abs(t - t_bdv) < 1e-9:   # BDV opens at ESD completion
        hn, bn, rgn, fln = rates(P)
        rows.append((t, P, path.T_at(P), m, hn, bn, m_hole, m_bdv, rgn, fln["choked"]))
    # --- isolated period ---
    align = sorted(set(list(extra_times) + ([t_bdv] if t_bdv is not None else [])))
    while stop is None:
        bdv_on = t_bdv is not None and t >= t_bdv - 1e-9
        h1, b1, _, _ = rates(P)
        tot = h1 + (b1 if bdv_on else 0.0)
        if P <= P_end_abs: stop = f"pressure below {end['P_barg']} barg"; break
        if t_bdv is None:
            if h1 < rate_min: stop = f"hole rate below {rate_min} kg/s"; break
        elif bdv_on and tot < rate_min:      # with a BDV: never stop before it opens; then use leak + BDV rate
            stop = f"leak + BDV rate below {rate_min} kg/s"; break
        if t >= t_max: stop = "maximum duration"; break
        dt = min(0.01 * m / tot, dt_max, t_max - t)
        for x in align:
            if t + 1e-9 < x < t + dt: dt = x - t; break
        dt = max(dt, 1e-3)
        for _ in range(40):                  # stiff case (e.g. liquid-full inventory): shrink the step until the
            Pm = path.P_from_rho(max((m - 0.5 * dt * tot) / V, 1e-9))   # midpoint rate stays representative
            hm, bm, _, _ = rates(Pm)
            bm = bm if bdv_on else 0.0
            if hm + bm >= 0.5 * tot or dt <= 1e-6:
                break
            dt *= 0.25
        m_hole += hm * dt; m_bdv += bm * dt
        m = max(m - (hm + bm) * dt, 0.0)
        t += dt
        P = path.P_from_rho(m / V)
        hn, bn, rgn, fln = rates(P)
        if t_bdv is not None and abs(t - t_bdv) < 1e-9:      # value just before the BDV opens
            rows.append((t, P, path.T_at(P), m, hn, 0.0, m_hole, m_bdv, rgn, fln["choked"]))
        bdv_now = bn if (t_bdv is not None and t >= t_bdv - 1e-9) else 0.0
        rows.append((t, P, path.T_at(P), m, hn, bdv_now, m_hole, m_bdv, rgn, fln["choked"]))
    series = {k: [r[i] for r in rows] for i, k in enumerate(KEYS)}
    return {"series": series, "m0_kg": m0, "mass_released_hole_kg": m_hole, "mass_released_bdv_kg": m_bdv,
            "inventory_end_kg": m, "duration_s": t, "stop_reason": stop, "events": events, "t_bdv_s": t_bdv,
            "initial": {"rate_kg_s": hole0, "regime": reg0, "flux": fl0}}


def _value_at(ts, vs, t):
    """Right-continuous linear interpolation (duplicate times = step change; the later row wins at t)."""
    i = bisect.bisect_right(ts, t) - 1
    if i < 0: return vs[0]
    if i >= len(ts) - 1 or ts[i] == t: return vs[i]
    a = (t - ts[i]) / (ts[i + 1] - ts[i])
    return vs[i] + a * (vs[i + 1] - vs[i])


def rate_at(series: dict, t: float) -> float:
    ts = series["t_s"]
    return 0.0 if t > ts[-1] else _value_at(ts, series["rate_kg_s"], t)


def window_average(series: dict, t0: float, t1: float) -> float | None:
    """Time-weighted average hole rate over [t0, t1]; zero after the release has ended."""
    ts, rs = series["t_s"], series["rate_kg_s"]
    if t1 <= t0: return None
    if t0 >= ts[-1]: return 0.0
    t1c = min(t1, ts[-1])
    pts = [t0] + [x for x in ts if t0 < x < t1c] + [t1c]
    area = 0.0
    for a, b in zip(pts, pts[1:]):
        if b > a:
            ra = _value_at(ts, rs, a); rb = _value_at(ts, rs, b - 1e-12 * max(1.0, b))
            area += 0.5 * (ra + rb) * (b - a)
    return area / (t1 - t0)


def resample(series: dict, dt: float, events=()) -> dict:
    """Uniform output grid (0, dt, 2dt, ... end) plus event times; step changes kept at events."""
    ts = series["t_s"]; t_end = ts[-1]
    grid = sorted({round(k * dt, 9) for k in range(int(t_end // dt) + 1)} | {round(e, 9) for e in events if e <= t_end} | {t_end})
    out = {k: [] for k in KEYS}
    num = [k for k in KEYS if k not in ("t_s", "regime", "choked")]
    for g in grid:
        evt = any(abs(g - e) < 1e-9 for e in events)
        if evt and "bdv_rate_kg_s" in series:   # emit 'before' and 'after' rows at a step change
            j0 = bisect.bisect_left(ts, g)
            if j0 + 1 < len(ts) and abs(ts[j0] - g) < 1e-9 and abs(ts[j0 + 1] - g) < 1e-9:
                out["t_s"].append(g)
                for k in num: out[k].append(series[k][j0])
                out["regime"].append(series["regime"][j0]); out["choked"].append(series["choked"][j0])
        out["t_s"].append(g)
        for k in num: out[k].append(_value_at(ts, series[k], g))
        i = max(bisect.bisect_right(ts, g) - 1, 0)
        out["regime"].append(series["regime"][i]); out["choked"].append(series["choked"][i])
    return out
