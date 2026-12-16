"""Outflow devices: blowdown orifice (BDV), pressure safety valve (PSV), liquid drain.

Gas flow: API 520-type nozzle equation for a real gas with the inlet compressibility Z and the
ideal-gas heat-capacity ratio k (critical and sub-critical forms); Cd = contraction / discharge
coefficient. Liquid drain: incompressible orifice, Cd*A*sqrt(2*rho*dP), dP includes static head.
"""
from __future__ import annotations

import math

R = 8.314462618


def gas_mass_flux(P, T, Z, M, k, Pb):
    """kg/m2/s ideal nozzle mass flux (before Cd)."""
    if P <= Pb: return 0.0
    rc = (2 / (k + 1)) ** (k / (k - 1))
    r = Pb / P
    if r <= rc:
        return P * math.sqrt(k * M / (Z * R * T) * (2 / (k + 1)) ** ((k + 1) / (k - 1)))
    return P * math.sqrt(2 * M / (Z * R * T) * k / (k - 1) * (r ** (2 / k) - r ** ((k + 1) / k)))


class BDV:
    def __init__(self, d_mm, Cd=0.8, opens_s=0.0, name="BDV"):
        self.A = math.pi / 4 * (d_mm / 1000) ** 2
        self.Cd, self.t_open, self.name, self.d_mm = Cd, opens_s, name, d_mm

    def flow(self, t, P, T, Z, M, k, Pb):
        if t < self.t_open - 1e-9: return 0.0
        return self.Cd * self.A * gas_mass_flux(P, T, Z, M, k, Pb)


class PSV:
    def __init__(self, set_Pa_abs, area_mm2, Kd=0.975, blowdown=0.07, name="PSV"):
        self.Pset, self.A, self.Kd, self.bd, self.name = set_Pa_abs, area_mm2 * 1e-6, Kd, blowdown, name
        self.open = False

    def flow(self, t, P, T, Z, M, k, Pb):
        if not self.open and P >= self.Pset: self.open = True
        elif self.open and P <= self.Pset - self.bd * (self.Pset - 101325.0): self.open = False
        return self.Kd * self.A * gas_mass_flux(P, T, Z, M, k, Pb) if self.open else 0.0


class Drain:
    def __init__(self, d_mm, Cd=0.61, opens_s=0.0, name="Drain"):
        self.A = math.pi / 4 * (d_mm / 1000) ** 2
        self.Cd, self.t_open, self.name, self.d_mm = Cd, opens_s, name, d_mm

    def flow(self, t, P, rho, head_m, Pb):
        if t < self.t_open - 1e-9 or rho <= 0: return 0.0
        dP = P + rho * 9.80665 * head_m - Pb
        return self.Cd * self.A * math.sqrt(2 * rho * dP) if dP > 0 else 0.0
