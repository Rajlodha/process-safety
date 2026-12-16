"""Phase equilibrium on the fast PR EOS: TP flash with a free-water phase, PH flash.

Model
-----
* Hydrocarbon (+ gas) phases: vapour V and hydrocarbon liquid L by PR fugacity equality,
  successive substitution from Wilson K-values (warm start from the previous call when given),
  Rachford-Rice by safeguarded Newton.
* Free water (when water is in the feed): pure liquid water W, immiscible with L ("free-water"
  approach used by process simulators). Water in V follows y_w = f_w,pure-liq / (phi_w^V P).
  Water is not dissolved in L. If the vapour can hold all the water, W = 0 and water stays in V.
* Single-phase results are checked with Michelsen's tangent-plane stability test (vapour-like
  and liquid-like trials) so that a missed split is caught.

Result: dict(T, P, beta={'V','L','W'} mole fractions of feed, y, x (arrays, sum 1), h (J/mol feed),
v (m3/mol feed), K (for warm start)).
"""
from __future__ import annotations

import math

import numpy as np

from .eos import PRMix

EPS = 1e-12


def wilson_K(eos: PRMix, T, P):
    return eos.Pc / P * np.exp(5.373 * (1 + eos.omega) * (1 - eos.Tc / T))


def rachford_rice(z, K):
    """Return beta (vapour fraction), unrestricted (negative flash). z, K arrays (z>0 entries)."""
    Km1 = K - 1.0
    if np.all(Km1 > 0): return 1.0e9
    if np.all(Km1 < 0): return -1.0e9
    lo = 1.0 / (1.0 - K.max()); hi = 1.0 / (1.0 - K.min())
    lo, hi = lo + 1e-12 * abs(lo), hi - 1e-12 * abs(hi)
    f = lambda b: float(np.sum(z * Km1 / (1.0 + b * Km1)))
    b = 0.5 * (max(lo, -1.0) + min(hi, 2.0)) if lo < 0.5 < hi else 0.5 * (lo + hi)
    for _ in range(100):
        d = 1.0 + b * Km1
        fv = float(np.sum(z * Km1 / d)); dv = -float(np.sum(z * Km1 ** 2 / d ** 2))
        if fv > 0: lo = b
        else: hi = b
        bn = b - fv / dv if dv != 0 else 0.5 * (lo + hi)
        if not (lo < bn < hi): bn = 0.5 * (lo + hi)
        if abs(bn - b) < 1e-13: b = bn; break
        b = bn
    return b


def single_phase_label(eos: PRMix, z, T, P):
    """'V' or 'L' for a single-phase mixture: the PR root with the lower Gibbs energy; with one root,
    vapour-like if T is above the Kay pseudo-critical temperature or Z > 0.3."""
    z = np.asarray(z, float); z = z / z.sum()
    try:
        sv = eos.state(z, T, P, "V"); sl = eos.state(z, T, P, "L")
    except ValueError:
        return "V"
    if sv["nroots"] >= 2 and abs(sv["Z"] - sl["Z"]) > 1e-9:
        zz = np.maximum(z, EPS)
        gv = float(zz @ sv["lnphi"]); gl = float(zz @ sl["lnphi"])
        return "V" if gv <= gl else "L"
    return "V" if (T > float(z @ eos.Tc) or sv["Z"] > 0.3) else "L"


def _stability(eos: PRMix, z, T, P, phase_of_z):
    """Michelsen tangent-plane test. Returns (stable, best trial K) for feed z at (T, P)."""
    zf = np.maximum(z, EPS)
    d = np.log(zf) + eos.state(zf, T, P, phase_of_z)["lnphi"]
    Kw = wilson_K(eos, T, P)
    best = None
    for trial, ph in ((zf * Kw, "V"), (zf / Kw, "L")):
        W = trial.copy()
        bad = False
        for _ in range(60):
            if not np.all(np.isfinite(W)) or W.sum() <= 0 or W.sum() > 1e8:
                bad = True; break
            Wn = W / W.sum()
            try:
                lnphi = eos.state(Wn, T, P, ph)["lnphi"]
            except ValueError:
                bad = True; break
            Wnew = np.exp(np.minimum(d - lnphi, 50.0))
            if np.max(np.abs(np.log(Wnew + EPS) - np.log(W + EPS))) < 1e-8: W = Wnew; break
            W = Wnew
        if bad: continue
        tm = 1.0 - W.sum()
        Wn = W / W.sum()
        trivial = np.max(np.abs(Wn - zf / zf.sum())) < 1e-4
        if tm < -1e-8 and not trivial:
            K = (Wn / zf) if ph == "V" else (zf / Wn)
            best = K
            return False, best
    return True, None


def _vl_flash(eos: PRMix, z, T, P, K0=None, water_fixed=None):
    """Two-phase V/L successive substitution on components in mask (water excluded when water_fixed).
    water_fixed: (iw, y_w_fun) -> water held only in vapour at y_w (free water present).
    Returns beta_hc (vapour fraction on the HC-only basis), x, y (full arrays), K."""
    n = eos.n
    K = wilson_K(eos, T, P) if K0 is None else K0.copy()
    iw = water_fixed[0] if water_fixed else None
    mask = np.ones(n, bool)
    if iw is not None: mask[iw] = False
    zh = z * mask; tot = zh.sum(); zh = zh / tot
    yw = 0.0
    beta = 0.5
    x = zh.copy(); y = zh.copy()
    for it in range(120):
        Ke = K / (1.0 - yw) if iw is not None else K           # effective K on HC-only vapour basis
        Ke = np.where(mask, Ke, 1.0)
        beta = rachford_rice(zh[mask], Ke[mask])
        bc = min(max(beta, 0.0), 1.0)
        xh = np.where(mask, zh / (1.0 + bc * (Ke - 1.0)), 0.0)
        if not np.isfinite(xh.sum()) or xh.sum() <= 0:
            return (1e9 if beta > 0.5 else -1e9), x, y, K, yw
        yh = xh * Ke * mask
        x = xh / xh.sum(); yh = yh / yh.sum()
        if iw is not None:
            y = yh * (1.0 - yw); y[iw] = yw
        else:
            y = yh
        lv = eos.state(y, T, P, "V")["lnphi"]
        ll = eos.state(np.where(mask, x, 0.0) if iw is not None else x, T, P, "L")["lnphi"]
        Kn = np.exp(ll - lv)
        if iw is not None:
            ywn = water_fixed[1](lv[iw])
        else:
            ywn = 0.0
        if not np.all(np.isfinite(Kn[mask])) or np.max(np.abs(np.log(np.maximum(Kn[mask], EPS)))) < 1e-4:
            # trivial solution: single hydrocarbon phase - label it by the lower Gibbs energy root
            beta = 1e9 if single_phase_label(eos, zh, T, P) == "V" else -1e9
            return beta, x, y, K, yw
        err = float(np.max(np.abs(np.log(np.maximum(Kn[mask], EPS)) - np.log(np.maximum(K[mask], EPS)))))
        K = np.where(mask, Kn, K)
        dyw = abs(ywn - yw); yw = ywn
        if err < 1e-9 and dyw < 1e-10:
            break
    return beta, x, y, K, yw


def _ok_K(K):
    return K is not None and np.all(np.isfinite(K)) and np.all(K > 0) and np.max(np.abs(np.log(K))) > 1e-2


def gibbs(eos: PRMix, r) -> float:
    """Dimensionless Gibbs energy G/RT per mole feed of an assembled flash result (for choosing between solutions)."""
    g = 0.0
    for b, comp, key in ((r["beta"]["V"], r["y"], "sV"), (r["beta"]["L"], r["x"], "sL")):
        if b > 0 and key in r:
            c = np.maximum(np.asarray(comp), EPS); g += b * float(np.asarray(comp) @ (np.log(c) + r[key]["lnphi"]))
    if r["beta"]["W"] > 0 and "sW" in r:
        g += r["beta"]["W"] * float(r["sW"]["lnphi"][eos.iw])
    return g


def flash_TP(eos: PRMix, z, T, P, K0=None):
    """TP flash; a warm-started result with free water and a single hydrocarbon phase is recomputed from
    a cold (Wilson) start (warm starts can lock onto a spurious clipped solution)."""
    if K0 is not None and _ok_K(K0):
        r = _flash_TP(eos, z, T, P, K0)
        b = r["beta"]
        if not (b["W"] > 0 and (b["V"] <= 0 or b["L"] <= 0)):
            return r
        # free water with a single hydrocarbon phase: a warm start can stall on a clipped (non-equilibrium)
        # Rachford-Rice solution, so the cold (Wilson) start is used
        return _flash_TP(eos, z, T, P, None)
    return _flash_TP(eos, z, T, P, None)


def _flash_TP(eos: PRMix, z, T, P, K0=None):
    z = np.asarray(z, float); z = z / z.sum()
    if not _ok_K(K0): K0 = None
    iw = eos.iw
    has_water = iw is not None and z[iw] > 1e-10
    res = None
    if has_water and z[iw] < 1.0 - 1e-10 and T < 0.995 * eos.Tc[iw]:
        # pure liquid water fugacity
        xw = np.zeros(eos.n); xw[iw] = 1.0
        try:
            stw = eos.state(xw, T, P, "L")
            lnfw = stw["lnphi"][iw]        # ln(f/P) of pure liquid water
            yw_fun = lambda lnphi_v_w: min(math.exp(lnfw - lnphi_v_w), 0.999)
            beta_h, x, y, K, yw = _vl_flash(eos, z, T, P, K0, (iw, yw_fun))
            zh_tot = 1.0 - z[iw]
            bh = min(max(beta_h, 0.0), 1.0)
            liquid_like = False
            if bh >= 1.0:
                # 'all hydrocarbon in the vapour' is only valid if that phase is vapour-like; a clipped
                # Rachford-Rice solution can return a liquid-like root here -> HC liquid + free water
                liquid_like = single_phase_label(eos, y, T, P) == "L" or eos.state(y, T, P, "V")["Z"] < 0.3
            if liquid_like or bh <= 0.0:              # no vapour: liquid HC + free water
                x = z * 1.0; x[iw] = 0.0; x = x / x.sum()
                res = _assemble(eos, T, P, 0.0, zh_tot, z[iw], np.zeros(eos.n), x, K)
            else:
                V = bh * zh_tot / (1.0 - yw)
                W = z[iw] - V * yw
                if W > 1e-12:
                    L = 0.0 if bh >= 1.0 else 1.0 - V - W
                    res = _assemble(eos, T, P, V, L, W, y, x, K)
        except ValueError:
            res = None
    if res is None:
        beta, x, y, K, _ = _vl_flash(eos, z, T, P, K0, None)
        if 0.0 < beta < 1.0:
            res = _assemble(eos, T, P, beta, 1.0 - beta, 0.0, y, x, K)
        else:
            # single phase: label by Gibbs energy of the roots, then check stability
            ph = single_phase_label(eos, z, T, P) if abs(beta) > 1e8 else ("V" if beta >= 1.0 else "L")
            stable, Kt = _stability(eos, z, T, P, ph)
            if not stable:
                beta, x, y, K, _ = _vl_flash(eos, z, T, P, Kt, None)
                if 0.0 < beta < 1.0:
                    return _assemble(eos, T, P, beta, 1.0 - beta, 0.0, y, x, K)
            if ph == "V":
                res = _assemble(eos, T, P, 1.0, 0.0, 0.0, z, np.zeros(eos.n), K)
            else:
                res = _assemble(eos, T, P, 0.0, 1.0, 0.0, np.zeros(eos.n), z, K)
    return res


def _assemble(eos, T, P, V, L, W, y, x, K):
    h = 0.0; v = 0.0
    out = {"T": T, "P": P, "beta": {"V": V, "L": L, "W": W}, "y": y, "x": x, "K": K}
    if V > 0:
        s = eos.state(y, T, P, "V"); h += V * s["h"]; v += V * s["v"]; out["sV"] = s
    if L > 0:
        s = eos.state(x, T, P, "L"); h += L * s["h"]; v += L * s["v"]; out["sL"] = s
    if W > 0:
        xw = np.zeros(eos.n); xw[eos.iw] = 1.0
        s = eos.state(xw, T, P, "L"); h += W * s["h"]; v += W * s["v"]; out["sW"] = s
    out["h"] = h; out["v"] = v
    return out


def flash_PH(eos: PRMix, z, P, h_target, T_guess, K0=None, tol=None, spec="h"):
    """Find T with h(T, P) = h_target (J/mol feed) - or u = h - P v when spec='u' (energy-conserving
    phase split at fixed P). Secant/bisection on T with TP flashes."""
    val = (lambda r: r["h"]) if spec == "h" else (lambda r: r["h"] - P * r["v"])
    if tol is None: tol = 0.05 + 1e-6 * abs(h_target)        # J/mol
    K = K0
    T0 = T_guess
    r0 = flash_TP(eos, z, T0, P, K); K = r0["K"]
    f0 = val(r0) - h_target
    if abs(f0) < tol: return r0
    cp = max(abs(eos.cp_ig(T0) @ (np.asarray(z) / np.sum(z))), 20.0)
    T1 = T0 - f0 / (cp * 1.5)
    T1 = min(max(T1, T0 - 80), T0 + 80)
    lo = hi = None
    if f0 > 0: hi = (T0, f0, r0)
    else: lo = (T0, f0, r0)
    rb = r0
    for _ in range(80):
        r1 = flash_TP(eos, z, T1, P, K); K = r1["K"]
        f1 = val(r1) - h_target
        if abs(f1) < tol:
            return r1
        if f1 > 0: hi = (T1, f1, r1)
        else: lo = (T1, f1, r1)
        if lo and hi and abs(hi[0] - lo[0]) < 1e-5:
            break
        dT = (T1 - T0)
        Tn = T1 - f1 * dT / (f1 - f0) if f1 != f0 else T1 + 1.0
        if lo and hi:
            a_, b_ = sorted((lo[0], hi[0]))
            if not (a_ < Tn < b_) or abs(Tn - T1) < 1e-7:
                Tn = 0.5 * (a_ + b_)
        else:
            Tn = min(max(Tn, T1 - 100), T1 + 100)
        T0, f0, T1 = T1, f1, max(Tn, 30.0)
        rb = r1
    if lo and hi:
        # u(T) (or h) jumps inside a vanishing bracket: three-phase / saturated boiling at ~fixed T.
        # Lever rule between the two bracketing equilibrium states (conserves mass and energy exactly).
        return _blend(eos, lo[2], hi[2], -lo[1] / (hi[1] - lo[1]))
    return rb


def _blend(eos, ra, rb, w):
    """Mixture (1-w)*ra + w*rb of two flash results at (almost) the same T and P, per mole of feed."""
    w = min(max(w, 0.0), 1.0)
    out = {"T": (1 - w) * ra["T"] + w * rb["T"], "P": ra["P"], "beta": {}, "K": rb["K"], "blended": True}
    for ph, comp, key in (("V", "y", "sV"), ("L", "x", "sL"), ("W", None, "sW")):
        na, nb = (1 - w) * ra["beta"][ph], w * rb["beta"][ph]
        out["beta"][ph] = na + nb
        if na + nb <= 0:
            continue
        if comp:
            ca = np.asarray(ra[comp]) if na > 0 else 0.0; cb = np.asarray(rb[comp]) if nb > 0 else 0.0
            out[comp] = (na * ca + nb * cb) / (na + nb)
        sa, sb = ra.get(key), rb.get(key)
        s_ = {}
        for q in ("h", "u", "v"):
            s_[q] = ((na * sa[q] if na > 0 else 0.0) + (nb * sb[q] if nb > 0 else 0.0)) / (na + nb)
        ref = sb if nb > 0 else sa
        s_["lnphi"] = ref["lnphi"]; s_["Z"] = ref["Z"]; s_["nroots"] = ref["nroots"]
        out[key] = s_
    out.setdefault("y", np.zeros(eos.n)); out.setdefault("x", np.zeros(eos.n))
    out["h"] = (1 - w) * ra["h"] + w * rb["h"]; out["v"] = (1 - w) * ra["v"] + w * rb["v"]
    return out
