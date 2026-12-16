"""Fire heat loads: rule sets (API 521 default, Scandpower 2004, NORSOK S-001), flame temperature
back-calculation, net absorbed flux as a linearised wall boundary condition, time variation."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import yaml

SIGMA = 5.670374419e-8
T_AMB_FIT = 293.15
DATA = Path(__file__).resolve().parents[2] / "data" / "fire_rulesets.yaml"


def rulesets() -> dict:
    return yaml.safe_load(DATA.read_text(encoding="utf-8"))


def flame_temperature(q_inc_W: float, eps_f: float, h_f: float, T_amb: float = T_AMB_FIT) -> float:
    """Solve q_inc = eps_f*sigma*Tf^4 + h_f*(Tf - T_amb) for Tf (K) - Scandpower App. A eq. 5."""
    if q_inc_W <= 0: return T_amb
    lo, hi = T_amb, 3000.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        f = eps_f * SIGMA * m ** 4 + h_f * (m - T_amb) - q_inc_W
        if f > 0: hi = m
        else: lo = m
    return 0.5 * (lo + hi)


class Load:
    """One heat load (background or peak) with optional time-scaling table."""

    def __init__(self, q_inc_kW: float, eps_f: float, h_f: float, alpha_s: float, eps_s: float, scale=None, duration_s=None):
        self.q_inc = q_inc_kW * 1e3
        self.eps_f, self.h_f, self.alpha_s, self.eps_s = eps_f, h_f, alpha_s, eps_s
        self.Tf = flame_temperature(self.q_inc, eps_f, h_f)
        self.scale = scale              # [[t_s, factor], ...] applied to incident flux (via T_f re-solve)
        self.duration = duration_s
        self._cache = {}

    def Tf_at(self, t):
        f = 1.0
        if self.duration is not None and t > self.duration: f = 0.0
        elif self.scale:
            ts = [p[0] for p in self.scale]; fs = [p[1] for p in self.scale]
            f = float(np.interp(t, ts, fs))
        if f == 1.0: return self.Tf, self.q_inc
        key = round(f, 6)
        if key not in self._cache:
            self._cache[key] = flame_temperature(self.q_inc * f, self.eps_f, self.h_f)
        return self._cache[key], self.q_inc * f

    def boundary(self, t, T_s_old):
        """Linearised absorbed flux q = a - b*T_s (W/m2) about T_s_old; returns (a, b, q_inc)."""
        Tf, q_inc = self.Tf_at(t)
        if q_inc <= 0:
            return None
        a = self.alpha_s * self.eps_f * SIGMA * Tf ** 4 + self.h_f * Tf + 3 * self.eps_s * SIGMA * T_s_old ** 4
        b = self.h_f + 4 * self.eps_s * SIGMA * T_s_old ** 3
        return a, b, q_inc

    def net(self, t, T_s):
        Tf, q_inc = self.Tf_at(t)
        if q_inc <= 0: return 0.0, 0.0, 0.0
        rad = self.alpha_s * self.eps_f * SIGMA * Tf ** 4 - self.eps_s * SIGMA * T_s ** 4
        conv = self.h_f * (Tf - T_s)
        return rad + conv, rad, conv


def ambient_boundary(T_amb, h_ext, eps_s, T_s_old):
    """Unexposed surface: convection + radiation to ambient, linearised."""
    a = h_ext * T_amb + eps_s * SIGMA * (T_amb ** 4 + 3 * T_s_old ** 4)
    b = h_ext + 4 * eps_s * SIGMA * T_s_old ** 3
    return a, b


class AbsorbedFluxTable:
    """User time table of absorbed (net) heat flux applied to the outer wall: [[t_s, kW/m2], ...]."""

    def __init__(self, table):
        self.t = [float(p[0]) for p in table]; self.q = [float(p[1]) * 1e3 for p in table]
        self.Tf = None

    def q_at(self, t):
        return float(np.interp(t, self.t, self.q))

    def Tf_at(self, t):
        return None, self.q_at(t)

    def boundary(self, t, T_s_old):
        q = self.q_at(t)
        return (q, 0.0, q) if q > 0 else None

    def net(self, t, T_s):
        q = self.q_at(t)
        return q, 0.0, q


def build_fire(spec: dict, rs_all: dict) -> dict:
    """Resolve the fire input into background / peak Load objects and a description."""
    kind = spec.get("type", "jet_large")
    if kind == "none":
        return {"kind": "none", "background": None, "peak": None, "ruleset": None, "label": "No fire (cold blowdown / ambient heat transfer)"}
    if kind == "absorbed_flux_table":
        tab = spec.get("absorbed_flux_kW_m2")
        if not tab: raise ValueError("fire.absorbed_flux_kW_m2: [[t_s, q_kW_m2], ...] is required for type absorbed_flux_table")
        bg = AbsorbedFluxTable(tab)
        pk = AbsorbedFluxTable(spec["peak_absorbed_flux_kW_m2"]) if spec.get("peak_absorbed_flux_kW_m2") else None
        return {"kind": kind, "ruleset": "user", "ruleset_name": "User absorbed heat-flux table", "ruleset_status": "user",
                "ruleset_note": "Absorbed flux prescribed by the user (no flame / re-radiation model).", "label": "User absorbed flux table",
                "background": bg, "peak": pk, "surface": {"alpha_s": 1.0, "eps_s": 0.85}, "peak_kW_m2": None,
                "background_kW_m2": max(bg.q) / 1e3, "eps_f": None, "h_f": None,
                "acceptance": rs_all.get(spec.get("ruleset", "api521"), {}).get("acceptance", {}), "empirical": None}
    rname = spec.get("ruleset", "api521")
    if rname not in rs_all:
        raise ValueError(f"Unknown fire rule set '{rname}' (api521 | scandpower | norsok_s001)")
    rs = rs_all[rname]
    if kind not in rs["fires"] and kind != "custom":
        raise ValueError(f"Fire type '{kind}' not in rule set {rname}: {', '.join(rs['fires'])} or custom")
    base = dict(rs["fires"].get(kind, {}))
    base.update({k: spec[k] for k in ("peak_kW_m2", "background_kW_m2", "eps_f", "h_f") if k in spec})
    surf = dict(rs["surface"]); surf.update({k: spec[k] for k in ("alpha_s", "eps_s") if k in spec})
    if kind == "custom":
        base.setdefault("h_f", spec.get("peak_h_f", spec.get("background_h_f")))
        base.setdefault("eps_f", spec.get("peak_eps_f", spec.get("background_eps_f")))
        for k in ("peak_kW_m2", "background_kW_m2", "eps_f", "h_f"):
            if base.get(k) is None: raise ValueError(f"custom fire needs '{k}' (or background_/peak_ variants)")
    dur = spec.get("duration_s")
    hb, hp = spec.get("background_h_f", base["h_f"]), spec.get("peak_h_f", base["h_f"])
    eb, ep = spec.get("background_eps_f", base["eps_f"]), spec.get("peak_eps_f", base["eps_f"])
    bg = Load(base["background_kW_m2"], eb, hb, surf["alpha_s"], surf["eps_s"], spec.get("background_time_factor"), dur) \
        if base.get("background_kW_m2", 0) > 0 else None
    pk = Load(base["peak_kW_m2"], ep, hp, surf["alpha_s"], surf["eps_s"], spec.get("peak_time_factor"), dur) \
        if base.get("peak_kW_m2", 0) > 0 else None
    base["h_f"] = f"{hb} / {hp}" if hb != hp else hb
    base["eps_f"] = f"{eb} / {ep}" if eb != ep else eb
    return {"kind": kind, "ruleset": rname, "ruleset_name": rs["name"], "ruleset_status": rs["status"], "ruleset_note": rs.get("status_note", ""),
            "label": base.get("label", kind), "background": bg, "peak": pk, "surface": surf,
            "peak_kW_m2": base.get("peak_kW_m2", 0), "background_kW_m2": base.get("background_kW_m2", 0),
            "eps_f": base["eps_f"], "h_f": base["h_f"], "acceptance": rs.get("acceptance", {}), "empirical": rs.get("empirical")}
