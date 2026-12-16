"""Access to a ps-source-term result (and optional rainout): jet state at any time, cases and time grids."""
from __future__ import annotations

import math
import warnings

import numpy as np

import ps_source  # noqa: F401
from ps_core.fluid import Fluid, P_ATM
from ps_source.path import Isentrope
from ps_source import discharge as dis
from ps_source.blowdown import _value_at


class Source:
    def __init__(self, st: dict, registry, ro: dict | None = None):
        if ro is not None and ro["meta"]["source_term"].get("results_sha256") != st["meta"].get("results_sha256"):
            raise ValueError("Rainout file is not for this source term (results fingerprint differs)")
        self.st, self.ro, self.registry = st, ro, registry
        inp = st["inputs"]
        self.rel, self.opt = inp["release"], inp["options"]
        self.comp = {k: v for k, v in st["fluid"]["released_composition"].items() if v > 0}
        self.fluid = Fluid(registry, self.comp)
        c = self.fluid.combustion()
        self.fuel = {"LHV": c.get("LHV_MJ_kg_mixture", 0.0) * 1e6, "AFR": c.get("air_kg_per_kg"), "MW": self.fluid.MW,
                     "combustible": bool(c.get("combustible"))}
        T0 = inp["conditions"]["T_C"] + 273.15; P0 = inp["conditions"]["P_barg"] * 1e5 + P_ATM
        self.T0, self.P0 = T0, P0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.path = Isentrope(self.fluid, T0, P0)
        self.ro_by = {h["hole_mm"]: h for h in (ro or {}).get("holes", [])}
        self.holes = {h["hole_mm"]: h for h in st["holes"]}

    def state(self, hole_mm, t: float, m_override=None) -> dict:
        h = self.holes[hole_mm]; ser = h["series"]
        Ps = _value_at(ser["t_s"], ser["P_Pa"], t)
        m = (_value_at(ser["t_s"], ser["rate_kg_s"], t) if t <= ser["t_s"][-1] else 0.0) if m_override is None else m_override
        reg = dis.regime(self.path, Ps)
        rg = "two-phase" if (reg == "liquid" and self.opt.get("liquid_model") == "hem") else reg
        fl = dis.mass_flux(self.path, Ps, rg, self.rel.get("liquid_head_m", 0.0))
        e = dis.expanded_state(self.path, Ps, fl, max(m, 1e-12), rg)
        x_rain, pool_rate = 0.0, 0.0
        r = self.ro_by.get(hole_mm)
        if r:
            rs = r["series"]
            if t <= rs["t_s"][-1]:
                x_rain = _value_at(rs["t_s"], rs["rainout_fraction"], t)
                pool_rate = _value_at(rs["t_s"], rs["rainout_rate_kg_s"], t) if m_override is None else m_override * x_rain
        return {"t_s": t, "P_Pa": Ps, "m": m, "u_j": e["velocity_m_s"], "rho_j": e["density_kg_m3"], "T_j": e["temperature_K"],
                "d_j": e["diameter_m"], "w_liq": e["liquid_mass_fraction"], "w_liq_stag": self.path.wliq_at(Ps), "x_rain": x_rain,
                "pool_rate": pool_rate, "regime": rg}

    def cases(self, hole_mm):
        h = self.holes[hole_mm]; ser = h["series"]
        out = [("Initial (t = 0)", 0.0, None)]
        for rr in h["representative_rates"]:
            if rr["rate_kg_s"] is None or rr["rate_kg_s"] <= 0: continue
            if rr["kind"] == "at":
                out.append((rr["label"], rr["t_s"], None))
            else:
                tstar = next((t for t, r_ in zip(ser["t_s"], ser["rate_kg_s"]) if r_ <= rr["rate_kg_s"] and t >= rr["window_s"][0]), rr["window_s"][0])
                out.append((rr["label"], tstar, rr["rate_kg_s"]))
        return out

    def time_grid(self, hole_mm, max_points: int):
        h = self.holes[hole_mm]; dur = h["totals"]["duration_s"]
        ev = [e["t_s"] for e in h.get("events", []) if 0 < e["t_s"] < dur]
        return sorted(set([0.0] + ev + [float(x) for x in np.linspace(0, dur, min(max_points, max(2, int(dur // 10) + 1)))]))

    def direction(self, bearing_deg: float) -> np.ndarray:
        b = math.radians(bearing_deg)
        h = np.array([math.sin(b), math.cos(b), 0.0])
        o = self.rel.get("orientation", "horizontal")
        if o == "vertical_up": return np.array([0.0, 0.0, 1.0])
        if o == "vertical_down": return np.array([0.0, 0.0, -1.0])
        if o == "angled": return (h + np.array([0, 0, 1.0])) / math.sqrt(2)
        return h


def dose_window(t_s, q_kW, t_ign, t_exp):
    tt = np.asarray(t_s, float); qq = np.asarray(q_kW, float) * 1000.0
    a, b = t_ign, min(t_ign + t_exp, tt[-1])
    if b <= a: return 0.0
    xs = np.unique(np.concatenate(([a, b], tt[(tt > a) & (tt < b)])))
    return float(np.trapezoid(np.interp(xs, tt, qq) ** (4 / 3), xs))
