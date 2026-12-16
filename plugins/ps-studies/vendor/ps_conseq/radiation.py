"""Thermal radiation from a solid-flame surface: numerical view factor, transmissivity, dose and probits.

Coordinates: x = East, y = North, z = up (m). A flame is a frustum of a cone (base centre C0, unit axis f,
length R_L, base / tip widths W1 / W2) meshed into surface patches. Flux at a point target:
    q = SEP * sum_i tau_i * cos(theta_s,i) * cos(theta_t,i) * dA_i / (pi d_i^2)
over patches facing the target (cos theta_s > 0) and above ground (z > 0). For the maximum (optimally oriented)
target the sum is taken as the magnitude of the vector sum of tau_i cos(theta_s,i) dA_i (P_i - R) / (pi d_i^3).
A target inside the flame receives the SEP (engulfment).
Transmissivity: tau = min(1, 2.02 (P_w X)^-0.09)   (CCPS Guidelines for Consequence Analysis; P_w in Pa, X in m)
"""
from __future__ import annotations

import math

import numpy as np


def psat_water(T_K: float) -> float:
    """Saturation pressure of water, Pa (Magnus form, -40..50 C)."""
    t = T_K - 273.15
    return 610.94 * math.exp(17.625 * t / (t + 243.04))


def basis(f: np.ndarray):
    a = np.array([0.0, 0.0, 1.0]) if abs(f[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(f, a); e1 /= np.linalg.norm(e1)
    e2 = np.cross(f, e1)
    return e1, e2


def frustum_mesh(C0, f, R_L, W1, W2, n_ax=40, n_circ=48, n_cap=8):
    """Patch centres P (N,3), outward normals N (N,3), areas A (N,)."""
    C0, f = np.asarray(C0, float), np.asarray(f, float) / np.linalg.norm(f)
    e1, e2 = basis(f)
    r0, r1 = W1 / 2, W2 / 2
    drds = (r1 - r0) / R_L if R_L > 0 else 0.0
    s = (np.arange(n_ax) + 0.5) * R_L / n_ax
    ph = (np.arange(n_circ) + 0.5) * 2 * math.pi / n_circ
    S, PH = np.meshgrid(s, ph, indexing="ij")
    r = r0 + drds * S
    radial = np.cos(PH)[..., None] * e1 + np.sin(PH)[..., None] * e2
    P = C0 + S[..., None] * f + r[..., None] * radial
    nrm = radial - drds * f
    nrm /= np.linalg.norm(nrm, axis=-1, keepdims=True)
    A = r * (2 * math.pi / n_circ) * (R_L / n_ax) * math.sqrt(1 + drds ** 2)
    Ps, Ns, As = [P.reshape(-1, 3)], [nrm.reshape(-1, 3)], [A.reshape(-1)]
    for C, R_, n in ((C0, r0, -f), (C0 + R_L * f, r1, f)):          # end caps (rings)
        rr = (np.arange(n_cap) + 0.5) * R_ / n_cap
        RR, PP = np.meshgrid(rr, ph, indexing="ij")
        pc = C + RR[..., None] * (np.cos(PP)[..., None] * e1 + np.sin(PP)[..., None] * e2)
        Ps.append(pc.reshape(-1, 3)); Ns.append(np.tile(n, (pc.size // 3, 1)))
        As.append((RR * (R_ / n_cap) * (2 * math.pi / n_circ)).reshape(-1))
    return np.vstack(Ps), np.vstack(Ns), np.concatenate(As)


def inside_frustum(R, C0, f, R_L, W1, W2, tol: float = 0.0) -> np.ndarray:
    R = np.atleast_2d(R)
    d = R - C0
    s = d @ f
    rad = np.linalg.norm(d - s[:, None] * f, axis=1)
    rs = W1 / 2 + (W2 - W1) / 2 * np.clip(s / R_L, 0, 1)
    return (s >= -tol) & (s <= R_L + tol) & (rad <= rs + tol)


def flux(targets: np.ndarray, mesh, SEP: float, Pw: float, orientation: str = "maximum", chunk: int = 400) -> np.ndarray:
    """Incident flux (W/m2) at target points (M,3). orientation: maximum | horizontal (facing up) | vertical (facing flame)."""
    P, N, A = mesh
    keep = P[:, 2] > 0
    P, N, A = P[keep], N[keep], A[keep]
    T = np.atleast_2d(np.asarray(targets, float))
    out = np.zeros(len(T))
    for i0 in range(0, len(T), chunk):
        R = T[i0:i0 + chunk]
        D = P[None, :, :] - R[:, None, :]                         # target -> patch
        d = np.linalg.norm(D, axis=2)
        d = np.maximum(d, 1e-6)
        cs = -(np.einsum("mpk,pk->mp", D, N)) / d                 # patch normal vs patch -> target
        vis = cs > 0
        tau = np.minimum(1.0, 2.02 * np.maximum(Pw * d, 1e-9) ** -0.09)
        w = np.where(vis, tau * cs * A / (math.pi * d ** 3), 0.0)  # vector weight for (P - R)
        if orientation == "horizontal":
            out[i0:i0 + chunk] = np.maximum((w * D[:, :, 2]).sum(1), 0.0)
        elif orientation == "vertical":
            Vh = (w[..., None] * D * np.array([1.0, 1.0, 0.0])).sum(1)
            out[i0:i0 + chunk] = np.linalg.norm(Vh, axis=1)
        else:
            V = (w[..., None] * D).sum(1)
            out[i0:i0 + chunk] = np.linalg.norm(V, axis=1)
    return SEP * out


def lethality(dose_si: float) -> dict:
    """dose_si = integral q^(4/3) dt with q in W/m2 and t in s."""
    if dose_si <= 0:
        return {"tdu": 0.0, "probit_tno": None, "P_tno": 0.0, "probit_eisenberg": None, "P_eisenberg": 0.0}
    pr_t = -36.38 + 2.56 * math.log(dose_si)
    pr_e = -14.9 + 2.56 * math.log(dose_si / 1e4)
    Phi = lambda pr: 0.5 * (1 + math.erf((pr - 5) / math.sqrt(2)))  # noqa: E731
    return {"tdu": dose_si / 1000.0 ** (4 / 3), "probit_tno": pr_t, "P_tno": Phi(pr_t), "probit_eisenberg": pr_e, "P_eisenberg": Phi(pr_e)}
