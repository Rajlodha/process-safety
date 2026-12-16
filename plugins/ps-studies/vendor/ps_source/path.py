"""Isentrope table: thermodynamic states along the stagnation isentrope from P0 down to atmospheric.

An isolated adiabatic inventory depressurises along its stagnation isentrope (homogeneous, no heat
transfer), and an ideal nozzle expands along the same isentrope. Tabulating it once (PS flashes on a
log-pressure grid) makes the whole time history deterministic and fast. Mixture density uses EOS for
gas and correlations for liquid phases: rho_mix = 1 / sum(w_k / rho_k). Pure components inside the
two-phase dome are handled by the lever rule between saturated liquid and vapour.
"""
from __future__ import annotations

import math
import warnings

import numpy as np
from scipy.interpolate import PchipInterpolator

from ps_core.fluid import Fluid, P_ATM, TwoPhasePure


def _sat_pure(f: Fluid, P: float):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rl = f.vln.flash(P=P, VF=0.0, zs=f.zs) if len(f.zs) > 1 else f.vl.flash(P=P, VF=0.0, zs=f.zs)
    T = rl.T
    lo, hi = f._tp(T - 1e-3, P), f._tp(T + 1e-3, P)
    return T, lo, hi


def state_point(f: Fluid, P: float, spec: str, val: float, T_hint: float) -> dict:
    """{T, rho, h (J/kg), s (J/kg/K), w_liq, VF} at P with specified molar S or H."""
    if len(f.zs) == 1:                       # pure component: test the dome directly (fast path)
        try:
            T, rl, rg = _sat_pure(f, P)
            yl, yg = (rl.S(), rg.S()) if spec == "S" else (rl.H(), rg.H())
            if yl < val < yg:
                return _lever(f, P, T, rl, rg, yl, yg, val)
        except Exception:
            pass                             # above critical pressure etc.
    try:
        r = f.flash_PS(P, val, T_hint) if spec == "S" else f.flash_PH(P, val, T_hint)
        st = f._wrap(r)
        rho, wl = f.mix_density_and_wliq(st)
        return {"T": r.T, "rho": rho, "h": r.H_mass(), "w_liq": wl, "VF": r.VF, "lever": False}
    except TwoPhasePure:
        T, rl, rg = _sat_pure(f, P)
        yl, yg = (rl.S(), rg.S()) if spec == "S" else (rl.H(), rg.H())
        return _lever(f, P, T, rl, rg, yl, yg, val)


def _lever(f, P, T, rl, rg, yl, yg, val):
    if True:
        x = min(1.0, max(0.0, (val - yl) / (yg - yl)))          # vapour mass (= mole) fraction
        rho_l = f._wrap(rl).phases[0].rho
        rho_g = rg.rho_mass()
        rho = 1.0 / (x / rho_g + (1 - x) / rho_l)
        h = (1 - x) * rl.H_mass() + x * rg.H_mass()
        return {"T": T, "rho": rho, "h": h, "w_liq": 1 - x, "VF": x, "lever": True}


class Isentrope:
    def __init__(self, fluid: Fluid, T0: float, P0: float, P_end: float = P_ATM, n: int = 90):
        if P0 <= P_end * 1.001:
            raise ValueError("Stagnation pressure must exceed the end pressure")
        self.fluid, self.T0, self.P0, self.P_end = fluid, T0, P0, P_end
        f = fluid
        r0 = f._tp(T0, P0)
        self.s0 = r0.S()
        self.stagnation0 = f._wrap(r0)
        Ps = np.exp(np.linspace(math.log(P0), math.log(P_end), n))
        rows, T_prev, self.lever_used = [], T0, False
        for i, P in enumerate(Ps):
            if i == 0:
                rho, wl = f.mix_density_and_wliq(self.stagnation0)
                d = {"T": T0, "rho": rho, "h": r0.H_mass(), "w_liq": wl, "VF": r0.VF, "lever": False}
            else:
                d = state_point(f, float(P), "S", self.s0, T_prev)
            self.lever_used |= d["lever"]
            T_prev = d["T"]
            rows.append((float(P), d["T"], d["rho"], d["h"], d["w_liq"], d["VF"]))
        a = np.array(rows)
        self.P, self.T, self.rho, self.h, self.w_liq, self.VF = (a[:, k] for k in range(6))
        lp = np.log(self.P[::-1])
        self._T = PchipInterpolator(lp, self.T[::-1]); self._rho = PchipInterpolator(lp, self.rho[::-1])
        self._h = PchipInterpolator(lp, self.h[::-1]); self._wl = PchipInterpolator(lp, self.w_liq[::-1])
        self.monotonic = bool(np.all(np.diff(self.rho[::-1]) > 0))

    def T_at(self, P): return float(self._T(math.log(P)))
    def rho_at(self, P): return float(self._rho(math.log(P)))
    def h_at(self, P): return float(self._h(math.log(P)))
    def wliq_at(self, P): return float(min(1.0, max(0.0, self._wl(math.log(P)))))

    def P_from_rho(self, rho: float) -> float:
        """Stagnation pressure for a given inventory density (bisection on the monotonic table)."""
        lo, hi = math.log(self.P_end), math.log(self.P0)
        if rho >= self.rho_at(self.P0): return self.P0
        if rho <= self.rho_at(self.P_end): return self.P_end
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if self._rho(mid) > rho: hi = mid
            else: lo = mid
        return math.exp(0.5 * (lo + hi))

    def hem_flux(self, Ps: float, P_back: float = P_ATM) -> tuple[float, float, bool]:
        """Tabulated HEM flux (built once per isentrope; exact at grid points, PCHIP between)."""
        if P_back != self.P_end:
            return self._hem_direct(Ps, P_back)
        if not hasattr(self, "_Gt"):
            Pg = self.P[:-1]
            vals = [self._hem_direct(float(P), self.P_end) for P in Pg]
            lp = np.log(Pg[::-1])
            self._Gt = PchipInterpolator(lp, np.array([v[0] for v in vals])[::-1])
            self._Ptt = PchipInterpolator(lp, np.log(np.array([v[1] for v in vals]))[::-1])
            self._cht = (lp, np.array([v[2] for v in vals])[::-1])
        if Ps >= self.P[0] * (1 - 1e-12):
            return self._hem_direct(Ps, P_back)
        if Ps <= self.P[-2]:
            return self._hem_direct(Ps, P_back)
        x = math.log(Ps)
        lp, ch = self._cht
        k = int(np.searchsorted(lp, x))
        choked = bool(ch[min(k, len(ch) - 1)] and ch[max(k - 1, 0)])
        return float(self._Gt(x)), float(math.exp(self._Ptt(x))) if choked else self.P_end, choked

    def _hem_direct(self, Ps: float, P_back: float = P_ATM) -> tuple[float, float, bool]:
        """Homogeneous-equilibrium mass flux G (kg/m2/s) for stagnation pressure Ps on this isentrope.
        Returns (G, throat pressure, choked)."""
        h0 = self.h_at(Ps)
        lps = np.linspace(math.log(max(P_back, self.P_end)), math.log(Ps), 400)[:-1]
        dh = h0 - self._h(lps)
        g = np.where(dh > 0, self._rho(lps) * np.sqrt(np.clip(2.0 * dh, 0, None)), 0.0)
        k = int(np.argmax(g))
        if 0 < k < len(lps) - 1:
            a, b = lps[k - 1], lps[k + 1]
            gr = (math.sqrt(5) - 1) / 2
            c, d = b - gr * (b - a), a + gr * (b - a)
            for _ in range(60):
                if self._G(c, h0) > self._G(d, h0): b = d
                else: a = c
                c, d = b - gr * (b - a), a + gr * (b - a)
            x = 0.5 * (a + b)
            return self._G(x, h0), math.exp(x), True
        return float(g[k]), math.exp(lps[k]), k > 0

    def _G(self, x, h0):
        return float(self._rho(x) * math.sqrt(max(2.0 * (h0 - float(self._h(x))), 0.0)))
