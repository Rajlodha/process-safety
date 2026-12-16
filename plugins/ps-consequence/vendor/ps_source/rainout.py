"""Rainout (skill 'rainout'): split of the released liquid between airborne and rained-out, vs time.

Input: a source_term.json (schema source_term 1.0) + ambient conditions + method options.
Steps, per hole and per evaluation time t:
  1. Re-create the discharge state exactly as the source term did (same isentrope, regime, mass flux and
     expanded state) at the stagnation pressure P(t) from the source-term time series.
  2. Initial droplet size (Sauter mean diameter, SMD) from the superheat regime of the liquid at the
     orifice (structure of the JIP Phase III correlation, Witlox et al. 2010, as documented in the JRC ADAM
     technical guide, eqs 60-64):
       superheat dT_sh = T_s - T_bubble(1 atm); Ja = cpL dT_sh rhoL / (hv rhoV); phi = 1 - exp(-2300 rhoV/rhoL)
       points A, B:  Ja_A phi = 48 We^(-1/7),  Ja_B phi = 108 We^(-1/7)   (We = rhoL u_o^2 d_h / sigma)
       below A (mechanical, JIP eq 61): SMD = 74 d_h We^-0.85 Re^0.44 (L/d_h)^0.114 (mu/mu_w)^0.97 (sigma/sigma_w)^-0.37
                                        (rho/rho_w)^-0.11, capped at the Rayleigh limit 1.89 d_h (1 + 3 Oh)^(1/6)
       above B (fully flashing): 80 um at B, -0.1 um/K beyond B, not below 10 um
       A..B: linear in superheat between SMD_m and 80 um;  SMD never above SMD_m.
     Options: 'weber' (mechanical branch = critical Weber number, CCPS style) or 'user' (fixed SMD) for sensitivity.
  3. Log-normal droplet distribution about the SMD (geometric std 1.4 default; CCPS RELEASE / ADAM),
     discretised into mass-weighted bins.
  4. Each droplet bin: ballistic trajectory from the release point with the expanded-jet velocity and
     direction, drag (standard sphere drag), gravity and buoyancy, in still ambient air; multicomponent
     evaporation (Raoult's law at the droplet surface, Stefan-flow mass transfer with Ranz-Marshall Sh,
     heat transfer with Ranz-Marshall Nu, droplet energy balance). The droplet starts at the expanded-jet
     temperature; any part above its (Raoult) boiling point flashes off adiabatically first.
     Fate: mass reaching the ground rains out (with its temperature and composition); the rest is airborne.
  5. Rainout fraction of the liquid = mass-weighted over bins; of the total release = x_liquid,jet times that.
     Rained-out rate(t) = release rate(t) x rainout fraction(t) (linear interpolation between evaluation times).
Bounding results (no rainout; all jet liquid rains out) and the Lautkaski correlation (liquid releases)
are reported alongside. Impinging jets (option or vertical-down release): all jet liquid rains out.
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
from scipy.integrate import solve_ivp

import ps_source
from ps_core.fluid import Fluid, P_ATM
from .path import Isentrope
from . import discharge as dis
from .blowdown import _value_at

R = 8.314462618
G = 9.80665
M_AIR = 0.0289647
HERE = Path(__file__).resolve().parents[2]
DEFAULTS = yaml.safe_load((HERE / "data" / "rainout_defaults.yaml").read_text(encoding="utf-8"))
SCHEMA_VERSION = "1.0"

RAINOUT_SCHEMA = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "title": "ps-source-term rainout case (schema 1.0)", "type": "object", "additionalProperties": False,
    "required": ["rainout_id", "source_term"],
    "properties": {
        "rainout_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"},
        "title": {"type": "string"}, "source_term": {"type": "string"},
        "holes_mm": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0}, "minItems": 1},
        "ambient": {"type": "object", "additionalProperties": False, "properties": {
            "T_C": {"type": "number", "minimum": -50, "maximum": 60}, "RH_pct": {"type": "number", "minimum": 0, "maximum": 100},
            "P_kPa": {"type": "number", "minimum": 80, "maximum": 110}}},
        "impingement": {"type": "boolean"},
        "method": {"type": "object", "additionalProperties": False, "properties": {
            "droplet_size": {"enum": ["jip", "weber", "user"]}, "flow_length_mm": {"type": "number", "exclusiveMinimum": 0},
            "We_crit": {"type": "number", "exclusiveMinimum": 0}, "smd_um": {"type": "number", "exclusiveMinimum": 0},
            "sigma_g": {"type": "number", "minimum": 1.05, "maximum": 3.0}, "n_bins": {"type": "integer", "minimum": 5, "maximum": 41},
            "t_flight_max_s": {"type": "number", "exclusiveMinimum": 0}}},
        "times_s": {"type": "array", "items": {"type": "number", "minimum": 0}, "maxItems": 20},
    },
}
_V = Draft202012Validator(RAINOUT_SCHEMA)
ASSUMPTIONS = [
    "Discharge state at each evaluation time re-created with the source-term engine (same isentrope, regime, flux and expanded state); checked against the source-term file at t = 0.",
    "Droplet size: JIP Phase III correlation (Witlox et al. 2010) as documented in the JRC ADAM technical guide (2017): mechanical branch eq 61 (property ratios to water at 0 C), superheat transitions A/B (eqs 62-64), fully flashing 80 um falling 0.1 um/K to 10 um; capped at the Rayleigh (Ohnesorge-corrected) limit.",
    "Droplet sizes log-normally distributed about the SMD (geometric standard deviation as stated).",
    "Droplets move ballistically from the release point in still ambient air (no jet entrainment, no wind). Ambient air is warmer than the real jet, so evaporation is over-estimated and rainout may be under-estimated - see the bounding 'all jet liquid' result.",
    "Multicomponent evaporation: Raoult's law at the droplet surface (free water included as if miscible), Stefan-flow mass transfer and Ranz-Marshall heat and mass transfer; no condensation of ambient humidity onto cold droplets; no ice / hydrate formation.",
    "Rainout between evaluation times is interpolated linearly; impinging jets rain out all jet liquid.",
]


class RainoutError(ValueError):
    pass


# ---------------- air and liquid property tables ----------------
def air_props(T: float, P: float) -> dict:
    mu = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
    k = 2.414e-2 * (T / 273.15) ** 1.5 * (273.15 + 194.0) / (T + 194.0)
    return {"rho": P * M_AIR / (R * T), "mu": mu, "k": k, "cp": 1006.0}


def dv_air(T: float, M_kg_mol: float) -> float:
    """Vapour diffusivity in air, m2/s: water correlation scaled by sqrt(M_water / M) (ADAM eqs 67-68)."""
    dw = -2.775e-6 + 4.479e-8 * T + 1.656e-10 * T * T
    return max(dw, 1e-7) * math.sqrt(0.018015 / M_kg_mol)


class LiquidTables:
    """Per-component lnPsat(1/T), Hvap, molar liquid volume and Cp on a T grid (fast, deterministic)."""

    def __init__(self, fluid: Fluid):
        self.ids = list(fluid.ids)
        self.M = np.array([c.mw / 1000.0 for c in fluid.comps])
        self.Tg = np.linspace(90.0, 700.0, 611)
        n = len(self.ids)
        self.lnP = np.zeros((n, self.Tg.size)); self.Hv = np.zeros_like(self.lnP)
        self.Vm = np.zeros_like(self.lnP); self.Cp = np.zeros_like(self.lnP)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for i in range(n):
                c = fluid.corr
                Tc = fluid.consts.Tcs[i]
                for j, T in enumerate(self.Tg):
                    try:
                        p = c.VaporPressures[i].T_dependent_property(T)
                    except Exception:
                        p = None
                    self.lnP[i, j] = math.log(p) if p and p > 0 else (self.lnP[i, j - 1] if j else -50.0)
                    try:
                        h = c.EnthalpyVaporizations[i].T_dependent_property(T)
                    except Exception:
                        h = None
                    self.Hv[i, j] = h if (h and h > 0 and T < Tc) else 0.0
                    Tv = min(T, 0.95 * Tc)
                    try:
                        v = c.VolumeLiquids[i].T_dependent_property(Tv)
                    except Exception:
                        v = None
                    self.Vm[i, j] = v if v and v > 0 else (self.Vm[i, j - 1] if j else 1e-4)
                    try:
                        cp = c.HeatCapacityLiquids[i].T_dependent_property(min(T, 0.95 * Tc))
                    except Exception:
                        cp = None
                    self.Cp[i, j] = cp if cp and cp > 0 else 2000.0 * self.M[i]
        self.iw = self.ids.index("water") if "water" in self.ids else None

    def at(self, T: float):
        T = min(max(T, self.Tg[0]), self.Tg[-1])
        k = (T - self.Tg[0]) / (self.Tg[1] - self.Tg[0]); j = min(int(k), self.Tg.size - 2); a = k - j
        lerp = lambda A: A[:, j] * (1 - a) + A[:, j + 1] * a  # noqa: E731
        return np.exp(lerp(self.lnP)), lerp(self.Hv), lerp(self.Vm), lerp(self.Cp)


# ---------------- single droplet ----------------
def _flash_off(tab: LiquidTables, n: np.ndarray, T: float, P: float, limit: float = 0.98):
    """Adiabatically flash off the part of a droplet above its Raoult boiling point (sum x Psat <= limit P)."""
    flashed = 0.0
    for _ in range(200):
        x = n / n.sum()
        ps, hv, vm, cp = tab.at(T)
        if float((x * ps).sum()) <= limit * P or n.sum() <= 0:
            break
        # temperature at which sum x Psat = limit P (bisection, composition fixed)
        lo, hi = 60.0, T
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if float((x * tab.at(mid)[0]).sum()) > limit * P: hi = mid
            else: lo = mid
        Tn = lo
        Ccap = float((n * cp).sum())                     # J/K
        q = Ccap * (T - Tn)                               # J released by cooling to Tn
        y = x * ps / float((x * ps).sum())                # vapour composition leaving
        hvm = float((y * np.maximum(hv, 1.0)).sum())      # J/mol
        dn = min(q / hvm, 0.999 * n.sum())
        take = np.minimum(y * dn, n)
        flashed += float((take * tab.M).sum())
        n = n - take; T = Tn
    return n, T, flashed


def droplet(tab: LiquidTables, D0: float, n_comp: np.ndarray, T0: float, u0: float, w0: float, z0: float,
            amb: dict, t_max: float) -> dict:
    """Integrate one droplet. n_comp = mole fractions of the droplet liquid. Returns fate per unit initial mass."""
    P, Ta = amb["P"], amb["T"]
    ps, hv, vm, cp = tab.at(T0)
    x0 = n_comp / n_comp.sum()
    vmol = float((x0 * vm).sum())                                  # m3/mol
    n0 = (math.pi / 6 * D0 ** 3) / vmol * x0                       # mol per component
    m0 = float((n0 * tab.M).sum())
    n1, T1, m_flash = _flash_off(tab, n0.copy(), T0, P)
    air = air_props(Ta, P)
    y_inf = np.zeros(len(n0))
    if tab.iw is not None:
        y_inf[tab.iw] = amb["RH"] * math.exp(float(np.interp(Ta, tab.Tg, tab.lnP[tab.iw]))) / P
    Dv = np.array([dv_air(Ta, M) for M in tab.M])
    N0 = n1.sum()
    if N0 <= 0 or m0 <= 0:
        return {"m0": m0, "rain_frac": 0.0, "fate": "evaporated", "t_flight": 0.0, "x_impact": None, "T_impact": None,
                "n_rain": np.zeros_like(n0), "D_final": 0.0, "m_flash_frac": 1.0, "path": []}

    def rhs(t, s):
        x_, z_, u, w, T = s[:5]
        nn = np.maximum(s[5:], 0.0) * N0
        ntot = nn.sum()
        if ntot <= 1e-30:
            return np.zeros_like(s)
        xs = nn / ntot
        ps_, hv_, vm_, cp_ = tab.at(T)
        V = float((nn * vm_).sum()); m = float((nn * tab.M).sum())
        D = (6 * V / math.pi) ** (1 / 3); rho_d = m / V
        Tf = 0.5 * (T + Ta); a_ = air_props(Tf, P)
        v = math.hypot(u, w)
        Re = air["rho"] * v * D / a_["mu"]
        Cd = 24 / max(Re, 1e-9) * (1 + 0.15 * Re ** 0.687) if Re < 1000 else 0.44
        K = 0.75 * air["rho"] / rho_d * Cd * v / D
        ys = xs * ps_ / P
        drive = np.maximum(ys - y_inf, 0.0)
        ystot, yinf = min(float(ys.sum()), 0.999), float(y_inf.sum())
        dvm = float((drive * Dv).sum() / drive.sum()) if drive.sum() > 0 else Dv.mean()
        Sc = a_["mu"] / (air["rho"] * dvm); Pr = a_["cp"] * a_["mu"] / a_["k"]
        Sh = 2 + 0.552 * math.sqrt(Re) * Sc ** (1 / 3); Nu = 2 + 0.552 * math.sqrt(Re) * Pr ** (1 / 3)
        c = P / (R * Tf)
        Ntot = math.pi * D * Sh * c * dvm * math.log((1 - yinf) / (1 - ystot)) if ystot > yinf else 0.0
        Ni = Ntot * drive / drive.sum() if drive.sum() > 0 else np.zeros_like(drive)
        Q = math.pi * D * Nu * a_["k"] * (Ta - T)
        dT = (Q - float((Ni * hv_).sum())) / float((nn * cp_).sum())
        return np.concatenate(([u, w, -K * u, -K * w - G * (1 - air["rho"] / rho_d), dT], -Ni / N0))

    def ground(t, s): return s[1]
    ground.terminal, ground.direction = True, -1

    def gone(t, s): return float((np.maximum(s[5:], 0) * N0 * tab.M).sum()) / m0 - 1e-6
    gone.terminal, gone.direction = True, -1

    s0 = np.concatenate(([0.0, z0, u0, w0, T1], n1 / N0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = solve_ivp(rhs, (0.0, t_max), s0, method="LSODA", events=(ground, gone), rtol=1e-6,
                        atol=np.concatenate(([1e-5, 1e-5, 1e-5, 1e-5, 1e-4], np.full(len(n1), 1e-10))), dense_output=False)
    s = sol.y[:, -1]
    nn = np.maximum(s[5:], 0.0) * N0
    m_end = float((nn * tab.M).sum())
    hit = len(sol.t_events[0]) > 0
    V = float((nn * tab.at(s[4])[2]).sum())
    D_end = (6 * V / math.pi) ** (1 / 3) if V > 0 else 0.0
    idx = np.linspace(0, sol.t.size - 1, min(sol.t.size, 60)).astype(int)
    path = [[float(sol.y[0, i]), float(sol.y[1, i])] for i in idx]
    if hit and m_end > 1e-6 * m0:
        return {"m0": m0, "rain_frac": m_end / m0, "fate": "rains out", "t_flight": float(sol.t[-1]), "x_impact": float(s[0]),
                "T_impact": float(s[4]), "n_rain": nn / m0, "D_final": D_end, "m_flash_frac": m_flash / m0, "path": path}
    fate = "evaporated" if not hit and len(sol.t_events[1]) > 0 else ("airborne at time limit" if not hit else "evaporated")
    return {"m0": m0, "rain_frac": 0.0, "fate": fate, "t_flight": float(sol.t[-1]), "x_impact": None, "T_impact": None,
            "n_rain": np.zeros_like(n0), "D_final": D_end, "m_flash_frac": m_flash / m0, "path": path}


def lognormal_bins(smd: float, sigma_g: float, n: int):
    """Mass-weighted bins of a log-normal number distribution about the SMD (ADAM eq 78), +/- 3 ln(sigma_g)."""
    xi = np.linspace(-3, 3, n)
    D = smd * np.exp(xi * math.log(sigma_g))
    wnum = np.exp(-0.5 * xi ** 2)
    wm = wnum * D ** 3
    return D, wm / wm.sum()


# ---------------- droplet size ----------------
MU_W, SIG_W, RHO_W = 1.792e-3, 0.0757, 999.8      # water at 273.16 K, 1 atm (JIP property reference)


def droplet_size(method: dict, d_h: float, liq: dict, u_o: float, u_e: float, sigma_e: float, rho_air: float) -> dict:
    """Initial SMD (m). See module docstring. liq: orifice liquid properties and superheat."""
    rhoL, sig, mu = liq["rho"], liq["sigma"], liq["mu"]
    We = rhoL * u_o ** 2 * d_h / sig
    Re = rhoL * u_o * d_h / mu
    Oh = math.sqrt(We) / Re
    LD = min(max(method["flow_length_mm"] / 1000.0 / d_h, 0.1), 50.0)
    smd_ray = 1.89 * d_h * (1 + 3 * Oh) ** (1 / 6)                              # Rayleigh break-up limit
    smd_jip = 74 * d_h * We ** -0.85 * Re ** 0.44 * LD ** 0.114 * (mu / MU_W) ** 0.97 * (sig / SIG_W) ** -0.37 * (rhoL / RHO_W) ** -0.11
    smd_web = method["We_crit"] * sigma_e / (rho_air * u_e ** 2)                 # critical Weber (aerodynamic)
    smd_m = min(smd_web if method["droplet_size"] == "weber" else smd_jip, smd_ray)
    out = {"We_orifice": We, "Re_orifice": Re, "Oh": Oh, "L_over_d": LD, "SMD_mechanical_m": smd_m,
           "SMD_mech_jip_m": smd_jip, "SMD_mech_weber_m": smd_web, "SMD_rayleigh_m": smd_ray,
           "superheat_K": liq["dT_sh"], "Ja": None, "phi": None, "dT_A_K": None, "dT_B_K": None}
    if method["droplet_size"] == "user":
        out.update(SMD_m=method["smd_um"] * 1e-6, regime="user-specified"); return out
    if liq["dT_sh"] <= 0:
        out.update(SMD_m=smd_m, regime="mechanical (liquid subcooled at 1 atm)"); return out
    phi = 1 - math.exp(-2300 * liq["rhoV"] / rhoL)
    k = liq["cpL"] * rhoL / (liq["hv"] * liq["rhoV"])                 # Ja per K of superheat
    Ja = k * liq["dT_sh"]
    JaA, JaB = 48 * We ** (-1 / 7) / phi, 108 * We ** (-1 / 7) / phi
    dA, dB = JaA / k, JaB / k
    out.update(Ja=Ja, phi=phi, dT_A_K=dA, dT_B_K=dB)
    if liq["dT_sh"] <= dA:
        smd, reg = smd_m, "mechanical (superheat below transition A)"
    elif liq["dT_sh"] >= dB:
        smd, reg = max(80e-6 - 0.1e-6 * (liq["dT_sh"] - dB), 10e-6), "fully flashing (beyond B)"
    else:
        a = (liq["dT_sh"] - dA) / (dB - dA)
        smd, reg = smd_m + a * (80e-6 - smd_m), "transition (between A and B)"
    out.update(SMD_m=min(smd, smd_m), regime=reg)
    return out


# ---------------- case handling ----------------
def load(path) -> dict:
    d = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    st = d.get("source_term")
    if isinstance(st, str) and not Path(st).is_absolute():
        d["source_term"] = str((Path(path).resolve().parent / st).resolve())
    return d


def resolve(spec: dict) -> dict:
    errs = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _V.iter_errors(spec)]
    if errs:
        raise RainoutError("Schema errors:\n  " + "\n  ".join(errs))
    s = copy.deepcopy(spec); applied = []
    p = Path(s["source_term"])
    if not p.exists():
        raise RainoutError(f"Source term file not found: {p}")
    st = json.loads(p.read_text(encoding="utf-8"))
    if st.get("schema") != "source_term":
        raise RainoutError(f"{p.name} is not a source-term results file")
    amb = s.setdefault("ambient", {}); meth = s.setdefault("method", {})
    for k in ("T_C", "RH_pct", "P_kPa"):
        if k not in amb:
            amb[k] = DEFAULTS["ambient"][k]["value"]; applied.append({"field": f"ambient.{k}", "value": amb[k], "source": DEFAULTS["ambient"][k]["source"]})
    for k in ("droplet_size", "flow_length_mm", "We_crit", "sigma_g", "n_bins", "t_flight_max_s"):
        if k not in meth:
            meth[k] = DEFAULTS["method"][k]["value"]; applied.append({"field": f"method.{k}", "value": meth[k], "source": DEFAULTS["method"][k]["source"]})
    if meth["droplet_size"] == "user" and "smd_um" not in meth:
        raise RainoutError("method.droplet_size = user requires method.smd_um")
    orient = st["inputs"]["release"].get("orientation", "horizontal")
    if "impingement" not in s:
        s["impingement"] = orient == "vertical_down"
        applied.append({"field": "impingement", "value": s["impingement"], "source": "default: true only for vertical-down releases"})
    holes = [h["hole_mm"] for h in st["holes"]]
    if "holes_mm" in s:
        miss = [h for h in s["holes_mm"] if h not in holes]
        if miss:
            raise RainoutError(f"Hole sizes {miss} are not in the source term (available: {holes})")
    canon = json.dumps({k: s[k] for k in sorted(s) if k not in ("title",)}, sort_keys=True) + st["meta"].get("results_sha256", "")
    return {"spec": s, "st": st, "defaults_applied": applied, "input_sha256": hashlib.sha256(canon.encode()).hexdigest()}


def _sat_liquid_pure(fluid: Fluid, P: float):
    from .path import _sat_pure
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        T, lo, _ = _sat_pure(fluid, P)
    return fluid._wrap(lo).phases[0], T


def _liquid_at_orifice(fluid: Fluid, T: float, P: float, w_liq: float, T_jet: float):
    """Liquid at the stagnation state (HC liquid preferred, else water) and its superheat properties.
    Superheat: pure component T - T_sat(1 atm); mixture T - T_jet (temperature drop on flashing to 1 atm,
    equal to the pure-component definition and not over-stating flashing of wide-boiling mixtures)."""
    st = fluid.flash_TP(T, P)
    ph = st.phase("liquid") or st.phase("water")
    if ph is None and len(fluid.ids) == 1 and w_liq > 1e-4:
        ph, _ = _sat_liquid_pure(fluid, P)
    if ph is None:
        return None
    zs = {k: v for k, v in ph.zs.items() if v > 1e-12}
    lf = Fluid(fluid.registry, zs)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        Tb, _, _ = lf.bubble_point_T(P_ATM)
        sb = lf.flash_TP(Tb + 0.05, P_ATM)
    gas = sb.phase("gas")
    rhoV = gas.rho if gas else P_ATM * lf.MW / 1000 / (R * Tb)
    hv = sum(lf.zs[i] * lf.corr.EnthalpyVaporizations[i].T_dependent_property(min(Tb, 0.99 * lf.consts.Tcs[i]))
             for i in range(len(lf.ids))) / (lf.MW / 1000.0)
    dT = (T - Tb) if len(lf.ids) == 1 else min(T - Tb, T - T_jet)
    return {"rho": ph.rho, "sigma": ph.sigma or 0.02, "mu": ph.mu or 2e-4, "cpL": ph.Cp, "T_bub_K": Tb,
            "dT_sh": dT, "superheat_basis": "T - T_sat(1 atm)" if len(lf.ids) == 1 else "T - T_jet (mixture: temperature drop on flashing)",
            "rhoV": rhoV, "hv": hv, "kind": ph.kind}


def _expanded_liquid(fluid: Fluid, T_e: float):
    if len(fluid.ids) == 1:                       # pure component: saturated liquid at 1 atm
        ph, _ = _sat_liquid_pure(fluid, P_ATM)
        return {fluid.ids[0]: 1.0}, ph.sigma
    st = fluid.flash_TP(T_e, P_ATM)
    tot = {}
    for ph in st.phases:
        if ph.kind in ("liquid", "water"):
            for k, v in ph.zs.items():
                tot[k] = tot.get(k, 0.0) + ph.fraction_mol * v
    s = sum(tot.values())
    sig = st.phase("liquid").sigma if st.phase("liquid") else (st.phase("water").sigma if st.phase("water") else None)
    return ({k: v / s for k, v in tot.items()} if s > 0 else None), sig


def evaluate(res: dict, registry) -> dict:
    s, st = res["spec"], res["st"]
    meth, ambi = s["method"], s["ambient"]
    amb = {"T": ambi["T_C"] + 273.15, "P": ambi["P_kPa"] * 1000.0, "RH": ambi["RH_pct"] / 100.0}
    air = air_props(amb["T"], amb["P"])
    inp = st["inputs"]; opt = inp["options"]; rel = inp["release"]
    T0 = inp["conditions"]["T_C"] + 273.15; P0 = inp["conditions"]["P_barg"] * 1e5 + P_ATM
    fluid = Fluid(registry, {k: v for k, v in st["fluid"]["released_composition"].items() if v > 0})
    path = Isentrope(fluid, T0, P0)
    tab = LiquidTables(fluid)
    Cd = {"gas": opt["Cd_gas"], "two_phase": opt["Cd_two_phase"], "liquid": opt["Cd_liquid"]}
    orient = rel.get("orientation", "horizontal"); z0 = rel.get("elevation_m", 1.0)
    ang = {"horizontal": 0.0, "vertical_up": 90.0, "vertical_down": -90.0, "angled": 45.0}.get(orient, 0.0)
    warn, qa, holes_out = [], [], []
    if orient == "angled":
        warn.append("Orientation 'angled' taken as 45 degrees upward")
    if amb["T"] < 273.15:
        warn.append("Ambient below 0 C: free-water droplets would freeze (not modelled)")
    for h in st["holes"]:
        if "holes_mm" in s and h["hole_mm"] not in s["holes_mm"]:
            continue
        ser = h["series"]; ts = ser["t_s"]; dur = h["totals"]["duration_s"]
        cand = {0.0}
        for e in h.get("events", []):
            if 0 < e["t_s"] < dur: cand.add(round(e["t_s"], 6))
        for f_ in (0.25, 0.5, 0.75):
            cand.add(round(f_ * dur, 3))
        for t in s.get("times_s", []):
            if t <= dur: cand.add(float(t))
        rows = []
        bins0 = None
        for t in sorted(cand):
            Ps = _value_at(ts, ser["P_Pa"], t)
            rate = _value_at(ts, ser["rate_kg_s"], t)
            reg = dis.regime(path, Ps)
            rg = "two-phase" if (reg == "liquid" and opt.get("liquid_model") == "hem") else reg
            fl = dis.mass_flux(path, Ps, rg, rel.get("liquid_head_m", 0.0))
            exp = dis.expanded_state(path, Ps, fl, rate, rg)
            row = {"t_s": t, "P_stag_Pa": Ps, "T_stag_K": path.T_at(Ps), "rate_kg_s": rate, "regime": rg,
                   "jet_velocity_m_s": exp["velocity_m_s"], "jet_T_K": exp["temperature_K"], "jet_liquid_mass_fraction": exp["liquid_mass_fraction"]}
            if t == 0.0:
                ref = h["expanded"]
                dv = max(abs(exp["velocity_m_s"] - ref["velocity_m_s"]) / ref["velocity_m_s"],
                         abs(exp["temperature_K"] - ref["temperature_K"]) / ref["temperature_K"],
                         abs(exp["liquid_mass_fraction"] - ref["liquid_mass_fraction"]))
                qa.append({"status": "pass" if dv < 1e-6 else "fail", "check": f"{h['hole_mm']:g} mm: t = 0 jet state matches the source-term file",
                           "detail": f"max relative difference {dv:.1e}"})
            wl = exp["liquid_mass_fraction"]
            if wl < 1e-4 or rate <= 0:
                row.update(liquid_rainout_fraction=0.0, rainout_fraction=0.0, note="no liquid in the jet" if wl < 1e-4 else "release ended")
                rows.append(row); continue
            if s["impingement"]:
                row.update(liquid_rainout_fraction=1.0, rainout_fraction=wl, note="impinging jet: all jet liquid rains out",
                           pool_T_K=exp["temperature_K"])
                comp, _ = _expanded_liquid(fluid, exp["temperature_K"]); row["pool_composition_mol"] = comp
                rows.append(row); continue
            liq = _liquid_at_orifice(fluid, path.T_at(Ps), Ps, path.wliq_at(Ps), exp["temperature_K"])
            comp, sig_e = _expanded_liquid(fluid, exp["temperature_K"])
            if liq is None or comp is None:
                row.update(liquid_rainout_fraction=0.0, rainout_fraction=0.0, note="condensate mist formed in expansion only (no liquid at the orifice): treated as airborne")
                rows.append(row); continue
            ds = droplet_size(meth, h["hole_mm"] / 1000.0, liq, exp["throat_velocity_m_s"], exp["velocity_m_s"], sig_e or liq["sigma"], air["rho"])
            Ds, wts = lognormal_bins(ds["SMD_m"], meth["sigma_g"], meth["n_bins"])
            xc = np.array([comp.get(i, 0.0) for i in tab.ids])
            u0 = exp["velocity_m_s"] * math.cos(math.radians(ang)); w0 = exp["velocity_m_s"] * math.sin(math.radians(ang))
            res_b = [droplet(tab, D, xc, exp["temperature_K"], u0, w0, z0, amb, meth["t_flight_max_s"]) for D in Ds]
            fr = float(sum(w * r["rain_frac"] for w, r in zip(wts, res_b)))
            rain_n = sum(w * r["n_rain"] for w, r in zip(wts, res_b))
            row.update(liquid_rainout_fraction=fr, rainout_fraction=wl * fr, droplet=ds, superheat_K=liq["dT_sh"], superheat_basis=liq["superheat_basis"],
                       T_bubble_1atm_K=liq["T_bub_K"], flash_fraction_on_release=float(sum(w * r["m_flash_frac"] for w, r in zip(wts, res_b))))
            if fr > 0:
                row["pool_T_K"] = float(sum(w * r["rain_frac"] * r["T_impact"] for w, r in zip(wts, res_b) if r["T_impact"] is not None) / fr)
                row["pool_centre_m"] = float(sum(w * r["rain_frac"] * r["x_impact"] for w, r in zip(wts, res_b) if r["x_impact"] is not None) / fr)
                nm_ = rain_n / rain_n.sum()
                row["pool_composition_mol"] = {i: float(v) for i, v in zip(tab.ids, nm_) if v > 1e-9}
            if t == 0.0:
                bins0 = [{"D0_um": float(D * 1e6), "mass_weight": float(w), "fate": r["fate"], "rain_frac": r["rain_frac"],
                          "D_final_um": r["D_final"] * 1e6, "t_flight_s": r["t_flight"], "x_impact_m": r["x_impact"],
                          "T_impact_K": r["T_impact"], "flash_off_frac": r["m_flash_frac"], "path_xz": r["path"]}
                         for D, w, r in zip(Ds, wts, res_b)]
            rows.append(row)
        # time series on the source-term grid
        te = [r["t_s"] for r in rows]; fe = [r["rainout_fraction"] for r in rows]
        frac = [float(np.interp(t, te, fe)) if t <= dur else 0.0 for t in ts]
        rain = [r_ * f_ for r_, f_ in zip(ser["rate_kg_s"], frac)]
        cum, acc = [0.0], 0.0
        for i in range(1, len(ts)):
            acc += 0.5 * (rain[i] + rain[i - 1]) * (ts[i] - ts[i - 1]); cum.append(acc)
        tot_rel = h["totals"]["mass_released_hole_kg"]
        r0 = rows[0]
        laut = None
        if path.wliq_at(P0) > 0.9 and r0.get("droplet") and r0["droplet"].get("Ja") is not None:
            laut = max(0.0, 0.6 * (1 - (r0["droplet"]["Ja"] / 93) ** 1.36))
        holes_out.append({
            "hole_mm": h["hole_mm"], "evaluations": rows, "droplet_bins_t0": bins0,
            "t0": {"rainout_fraction": r0["rainout_fraction"], "liquid_rainout_fraction": r0["liquid_rainout_fraction"],
                   "airborne_fraction": 1 - r0["rainout_fraction"], "jet_liquid_mass_fraction": r0["jet_liquid_mass_fraction"],
                   "SMD_um": r0["droplet"]["SMD_m"] * 1e6 if r0.get("droplet") else None,
                   "pool_T_K": r0.get("pool_T_K"), "pool_centre_m": r0.get("pool_centre_m"),
                   "pool_composition_mol": r0.get("pool_composition_mol")},
            "bounds_t0": {"no_rainout": 0.0, "all_jet_liquid": r0["jet_liquid_mass_fraction"], "lautkaski": laut},
            "totals": {"mass_released_kg": tot_rel, "mass_rained_out_kg": cum[-1], "mass_airborne_kg": tot_rel - cum[-1],
                       "rained_out_fraction_of_release": cum[-1] / tot_rel if tot_rel else 0.0},
            "series": {"t_s": ts, "rate_kg_s": ser["rate_kg_s"], "rainout_fraction": frac, "rainout_rate_kg_s": rain,
                       "airborne_rate_kg_s": [a - b for a, b in zip(ser["rate_kg_s"], rain)], "rained_out_cum_kg": cum},
        })
        tr = abs(tot_rel - sum(0.5 * (ser["rate_kg_s"][i] + ser["rate_kg_s"][i - 1]) * (ts[i] - ts[i - 1]) for i in range(1, len(ts))))
        qa.append({"status": "pass" if tr <= 0.02 * max(tot_rel, 1e-9) + 1e-6 else "warn", "check": f"{h['hole_mm']:g} mm: released mass from series vs source-term total",
                   "detail": f"difference {tr:.3g} kg ({tr / max(tot_rel, 1e-9):.2%}) - trapezoid on the 10 s output grid"})
        if r0.get("droplet") and laut is not None:
            d = abs(r0["rainout_fraction"] - laut)
            qa.append({"status": "warn" if d > 0.10 else "info", "check": f"{h['hole_mm']:g} mm: droplet model vs Lautkaski correlation (t = 0)",
                       "detail": f"{r0['rainout_fraction']:.3f} vs {laut:.3f} of release (difference {d:.3f})"
                                 + ("; rainout is uncertain here - consider the bounding 'all jet liquid' case" if d > 0.10 else "")})
    m = st["meta"]
    return {
        "schema": "rainout", "schema_version": SCHEMA_VERSION,
        "meta": {"engine": f"ps_source {ps_source.__version__}", "rainout_id": s["rainout_id"], "title": s.get("title", ""),
                 "input_sha256": res["input_sha256"], "registry": registry.stamp(),
                 "source_term": {"case_id": m["case_id"], "results_sha256": m.get("results_sha256"), "file": Path(s["source_term"]).name,
                                 "fluid_ref": m.get("fluid_ref"), "fluid_preset": m.get("fluid_preset")}},
        "inputs": s, "defaults_applied": res["defaults_applied"], "ambient": {**ambi, "air_density_kg_m3": air["rho"]},
        "release": {"orientation": orient, "elevation_m": z0, "location": rel.get("location"), "angle_deg": ang},
        "component_names": {i: registry.get(i).name for i in tab.ids},
        "holes": holes_out, "qa": qa, "warnings": warn + [w for w in st.get("warnings", []) if "PRESET" in w],
        "assumptions": ASSUMPTIONS,
    }
