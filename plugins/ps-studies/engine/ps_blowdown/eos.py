"""Fast Peng-Robinson mixture EOS for the time-stepping blowdown solver.

Why a separate EOS
------------------
The two-zone blowdown solver evaluates zone volume, internal energy and fugacities thousands of
times per run. The `thermo` objects used by ps_core are accurate but too slow for that loop, so this
module re-implements the same model in numpy:

* Peng-Robinson (1976; m(omega) per Robinson & Peng 1978 for omega > 0.49), van der Waals one-fluid
  mixing, binary interaction parameters kij from the ChemSep PR databank (same source as ps_core).
* Component constants (Tc, Pc, omega, MW) from the ps_core component registry.
* Ideal-gas heat capacity: thermo's HeatCapacityGases, fitted per component to a 4th-order
  polynomial over the run's temperature window and integrated analytically. Fit error is reported.
* Volume translation for liquid volumes (PR form c_i = 0.50033 (0.25969 - Z_RA) RTc/Pc, Z_RA = 0.29056 - 0.08775 w); for water c is fitted
  to 997.0 kg/m3 at 25 C, 1 atm (PR alone is ~15-25 % low on water density).
  Translation changes volumes only (fugacity ratios unchanged); H is consistent: H = H_PR - P*sum(x c).

Reference state: ideal gas at T_REF = 298.15 K has H = 0 for every component (no reactions).
Units: SI throughout (K, Pa, mol, J, m3).

The module is cross-checked against thermo's PR implementation in tests (H, V, ln phi, flash).
"""
from __future__ import annotations

import math
import warnings

import numpy as np

R = 8.314462618
T_REF = 298.15
SQ2 = math.sqrt(2.0)


class PRMix:
    """Component set + PR parameters. Composition-dependent quantities take a mole-fraction array."""

    def __init__(self, ids, Tc, Pc, omega, MW, kij, cp_coeffs, c_pen, names=None):
        self.ids = list(ids)
        self.n = len(self.ids)
        self.Tc = np.asarray(Tc, float)
        self.Pc = np.asarray(Pc, float)
        self.omega = np.asarray(omega, float)
        self.MW = np.asarray(MW, float) / 1000.0          # kg/mol
        self.kij = np.asarray(kij, float)
        self.one_m_k = 1.0 - self.kij
        self.cp = np.asarray(cp_coeffs, float)             # (n, 5): Cp = a0 + a1 T + ... + a4 T^4  [J/mol/K]
        self.c_pen = np.asarray(c_pen, float)              # m3/mol (volume shift, liquid only)
        w = self.omega
        self.m = np.where(w <= 0.49, 0.37464 + 1.54226 * w - 0.26992 * w ** 2,
                          0.379642 + 1.48503 * w - 0.164423 * w ** 2 + 0.016666 * w ** 3)
        self.ac = 0.45723553 * R ** 2 * self.Tc ** 2 / self.Pc
        self.b = 0.07779607 * R * self.Tc / self.Pc
        self.iw = self.ids.index("water") if "water" in self.ids else None
        # integrated ideal-gas enthalpy/entropy constants at T_REF
        self._h0 = self._hint(T_REF)

    # ---------------- ideal gas ----------------
    def _hint(self, T):
        a = self.cp
        return a[:, 0] * T + a[:, 1] * T ** 2 / 2 + a[:, 2] * T ** 3 / 3 + a[:, 3] * T ** 4 / 4 + a[:, 4] * T ** 5 / 5

    def h_ig(self, T):
        """Ideal-gas molar enthalpy of each component relative to T_REF [J/mol]."""
        return self._hint(T) - self._h0

    def cp_ig(self, T):
        a = self.cp
        return a[:, 0] + a[:, 1] * T + a[:, 2] * T ** 2 + a[:, 3] * T ** 3 + a[:, 4] * T ** 4

    # ---------------- PR parameters ----------------
    def _a_terms(self, T):
        sTr = np.sqrt(T / self.Tc)
        alpha_s = 1.0 + self.m * (1.0 - sTr)
        ai = self.ac * alpha_s ** 2
        dai = -self.ac * self.m * alpha_s / np.sqrt(T * self.Tc)   # d a_i / dT
        return ai, dai

    def mix_params(self, x, T):
        ai, dai = self._a_terms(T)
        sa = np.sqrt(ai)
        aij = np.outer(sa, sa) * self.one_m_k
        Sa = aij @ x                     # sum_j x_j a_ij
        a = float(x @ Sa)
        # da/dT = sum_ij x_i x_j (1-kij) * 0.5*sqrt(ai aj)*(dai/ai + daj/aj)
        g = dai / ai
        dadT = float(x @ ((aij * 0.5 * (g[:, None] + g[None, :])) @ x))
        bm = float(x @ self.b)
        return a, bm, Sa, dadT

    @staticmethod
    def z_roots(A, B):
        """Real roots of the PR cubic, ascending, restricted to Z > B."""
        c2, c1, c0 = -(1.0 - B), A - 3 * B * B - 2 * B, -(A * B - B * B - B ** 3)
        # Cardano / trigonometric
        p = c1 - c2 * c2 / 3.0
        q = 2 * c2 ** 3 / 27.0 - c2 * c1 / 3.0 + c0
        disc = (q / 2) ** 2 + (p / 3) ** 3
        if disc > 0:
            s = math.sqrt(disc)
            u = -q / 2 + s; v = -q / 2 - s
            r = math.copysign(abs(u) ** (1 / 3), u) + math.copysign(abs(v) ** (1 / 3), v) - c2 / 3
            roots = [r]
        else:
            rr = 2 * math.sqrt(-p / 3)
            phi = math.acos(max(-1.0, min(1.0, 3 * q / (p * rr))))
            roots = sorted(rr * math.cos((phi - 2 * math.pi * k) / 3) - c2 / 3 for k in range(3))
        out = []
        for z in roots:   # one Newton polish
            f = z ** 3 + c2 * z * z + c1 * z + c0; d = 3 * z * z + 2 * c2 * z + c1
            if d != 0: z -= f / d
            if z > B: out.append(z)
        return out

    def state(self, x, T, P, phase):
        """Single-phase PR state of composition x at (T, P). phase: 'V' (largest root) or 'L' (smallest).
        Returns dict: Z, v (m3/mol, translated if liquid), h, u (J/mol), lnphi (array)."""
        x = np.asarray(x, float)
        a, bm, Sa, dadT = self.mix_params(x, T)
        A = a * P / (R * T) ** 2
        B = bm * P / (R * T)
        roots = self.z_roots(A, B)
        if not roots:
            raise ValueError("no PR root")
        Z = roots[-1] if phase == "V" else roots[0]
        lnr = math.log((Z + (1 + SQ2) * B) / (Z + (1 - SQ2) * B))
        bi_b = self.b / bm
        lnphi = bi_b * (Z - 1) - math.log(Z - B) - A / (2 * SQ2 * B) * (2 * Sa / a - bi_b) * lnr
        hdep = R * T * (Z - 1) + (T * dadT - a) / (2 * SQ2 * bm) * lnr
        c = float(x @ self.c_pen) if phase == "L" else 0.0
        v = Z * R * T / P - c
        h = float(x @ self.h_ig(T)) + hdep - P * c
        return {"Z": Z, "v": v, "h": h, "u": h - P * v, "lnphi": lnphi, "nroots": len(roots)}

    def mw(self, x):
        return float(np.asarray(x) @ self.MW)

    def cp_real(self, x, T, P, phase, dT=0.05):
        """Isobaric heat capacity J/mol/K by central difference of h."""
        return (self.state(x, T + dT, P, phase)["h"] - self.state(x, T - dT, P, phase)["h"]) / (2 * dT)


# ---------------------------------------------------------------------------------------------
def build(fluid, T_lo=150.0, T_hi=900.0) -> tuple[PRMix, dict]:
    """PRMix from a ps_core Fluid (registry components, kij, ideal-gas Cp). Returns (eos, fit_report)."""
    consts, corr = fluid.consts, fluid.corr
    ids = fluid.ids
    Tc = [c.data["reference_constants"]["tc_K"] for c in fluid.comps]
    Pc = [c.data["reference_constants"]["pc_Pa"] for c in fluid.comps]
    om = [c.data["reference_constants"]["omega"] for c in fluid.comps]
    MW = [c.mw for c in fluid.comps]
    from thermo.interaction_parameters import IPDB
    kij = np.array(IPDB.get_ip_asymmetric_matrix("ChemSep PR", consts.CASs, "kij"), float)
    kij = 0.5 * (kij + kij.T)
    Ts = np.linspace(T_lo, T_hi, 60)
    coeffs, fit = [], {}
    for i, hc in enumerate(corr.HeatCapacityGases):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cp = np.array([hc.T_dependent_property(t) for t in Ts], float)
        if np.any(~np.isfinite(cp)):
            good = np.isfinite(cp)
            cp = np.interp(Ts, Ts[good], cp[good])
        p = np.polyfit(Ts, cp, 4)[::-1]
        err = float(np.max(np.abs(np.polyval(p[::-1], Ts) - cp) / cp))
        coeffs.append(p); fit[ids[i]] = round(err * 100, 3)
    # Peneloux
    Tc_a, Pc_a, om_a = np.array(Tc), np.array(Pc), np.array(om)
    zra = 0.29056 - 0.08775 * om_a
    c = 0.50033 * (0.25969 - zra) * R * Tc_a / Pc_a     # Peneloux-type shift for PR (Jhaveri & Youngren form)
    eos = PRMix(ids, Tc, Pc, om, MW, kij, coeffs, c)
    if eos.iw is not None:   # fit water shift to 997.0 kg/m3 at 25 C
        x = np.zeros(eos.n); x[eos.iw] = 1.0
        eos.c_pen[eos.iw] = 0.0
        v = eos.state(x, 298.15, 101325.0, "L")["v"]
        eos.c_pen[eos.iw] = v - 0.018015 / 997.0
    return eos, {"cp_ig_fit_max_rel_err_pct": fit, "T_window_K": [T_lo, T_hi]}
