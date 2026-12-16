"""Discharge regime, mass flux and post-expansion state."""
from __future__ import annotations

import math

from ps_core.fluid import P_ATM
from .path import Isentrope

G_ACC = 9.80665


def regime(path: Isentrope, Ps: float) -> str:
    wl = path.wliq_at(Ps)
    if wl < 0.01: return "gas"          # < 1 wt% liquid (e.g. traces of free water) - HEM used either way
    if wl > 1 - 1e-6 and path.fluid.flash_TP(path.T_at(Ps), Ps).VF < 1e-9: return "liquid"
    return "two-phase"


def mass_flux(path: Isentrope, Ps: float, reg: str, head_m: float = 0.0, P_back: float = P_ATM) -> dict:
    """G in kg/m2/s with method; Ps = stagnation pressure on the inventory isentrope."""
    if reg == "liquid":
        rho = path.rho_at(Ps)
        dP = Ps + rho * G_ACC * head_m - P_back
        G = math.sqrt(2.0 * rho * max(dP, 0.0))
        return {"G": G, "method": "Bernoulli (non-flashing orifice)", "choked": False, "P_throat": P_back,
                "rho_throat": rho}
    G, Pt, ch = path.hem_flux(Ps, P_back)
    return {"G": G, "method": "HEM isentropic nozzle (max flux)", "choked": ch, "P_throat": Pt,
            "rho_throat": path.rho_at(Pt)}


def ideal_gas_flux(path: Isentrope, Ps: float) -> float:
    """Ideal-gas choked flux with real Z and isentropic exponent at stagnation (cross-check only)."""
    st = path.fluid.flash_TP(path.T_at(Ps), Ps).phase("gas")
    k, Z, MW = st.isentropic_exponent, st.Z, st.MW / 1000.0
    T = path.T_at(Ps)
    return Ps * math.sqrt(k * MW / (Z * 8.314462618 * T)) * (2 / (k + 1)) ** ((k + 1) / (2 * (k - 1)))


def omega_flux(path: Isentrope, Ps: float) -> dict:
    """API 520 Annex C / Leung omega method on the same isentrope (cross-check for two-phase)."""
    v0, v9 = 1 / path.rho_at(Ps), 1 / path.rho_at(0.9 * Ps)
    w = 9.0 * (v9 / v0 - 1.0)
    if w <= 0:
        return {"G": None, "omega": w}
    f = lambda e: e * e + (w * w - 2 * w) * (1 - e) ** 2 + 2 * w * w * math.log(e) + 2 * w * w * (1 - e)
    lo, hi = 1e-4, 0.9999
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0: hi = mid
        else: lo = mid
    ec = 0.5 * (lo + hi)
    eta_a = P_ATM / Ps
    if eta_a >= ec:  # subcritical
        e = eta_a
        G = math.sqrt(-2 * (w * math.log(e) + (w - 1) * (1 - e))) * math.sqrt(Ps / v0) / (w * (1 / e - 1) + 1)
        return {"G": G, "omega": w, "eta_c": ec, "choked": False}
    return {"G": ec * math.sqrt(Ps / (v0 * w)), "omega": w, "eta_c": ec, "choked": True}


def expanded_state(path: Isentrope, Ps: float, flux: dict, mdot: float, reg: str) -> dict:
    """Conditions after expansion to atmospheric pressure (mass, momentum, energy conservation)."""
    f = path.fluid
    h0 = path.h_at(Ps)
    Pt, rt = flux["P_throat"], flux["rho_throat"]
    ut = flux["G"] / rt
    if reg == "liquid":
        ue = ut
        note = "Liquid: orifice velocity kept; flashing after the orifice adds no momentum (conservative for spread)"
    else:
        ue = ut + (Pt - P_ATM) / (rt * ut) if flux["choked"] else ut
        note = "Momentum and energy balance from throat to atmospheric pressure"
    he = h0 - 0.5 * ue * ue
    from .path import state_point
    d = state_point(f, P_ATM, "H", he * f.MW / 1000.0, path.T_at(Ps))
    rho_e, w_liq = d["rho"], d["w_liq"]
    class _R: pass
    r = _R(); r.T, r.VF = d["T"], d["VF"]
    d_e = math.sqrt(4 * mdot / (math.pi * rho_e * ue)) if ue > 0 else None
    return {"velocity_m_s": ue, "temperature_K": r.T, "liquid_mass_fraction": w_liq, "density_kg_m3": rho_e,
            "diameter_m": d_e, "vapour_mole_fraction": r.VF, "note": note,
            "throat_pressure_Pa": Pt, "throat_velocity_m_s": ut}
