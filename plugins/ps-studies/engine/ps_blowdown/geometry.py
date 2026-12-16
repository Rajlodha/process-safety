"""Vessel geometry: inner volume, wall area, liquid volume / wetted area / interface area vs level.

Shapes: horizontal or vertical cylinder with heads 'hemispherical', 'ellipsoidal_2to1' (also used for
torispherical, flagged), 'flat'; sphere. Level h is measured from the lowest inner point.
All curves are tabulated once by numerical integration (2 000 level points, 400 axial slices per
head) and interpolated. Checked against closed-form total volume and area in the tests (< 0.2 %).
Interface area A_i(h) = dV_liq/dh (exact for any shape).
"""
from __future__ import annotations

import math

import numpy as np


def _seg_area(r, h):
    """Area of a circle segment of radius r below chord at height h above its bottom (vectorised)."""
    h = np.clip(h, 0.0, 2 * r)
    return r * r * np.arccos(np.clip((r - h) / np.where(r > 0, r, 1), -1, 1)) - (r - h) * np.sqrt(np.maximum(2 * r * h - h * h, 0.0))


def _wet_arc(r, h):
    """Wetted arc length of a circle radius r filled to h."""
    h = np.clip(h, 0.0, 2 * r)
    return 2 * r * np.arccos(np.clip((r - h) / np.where(r > 0, r, 1), -1, 1))


class Vessel:
    def __init__(self, orientation: str, D: float, L: float, head: str = "ellipsoidal_2to1", n_level: int = 2000):
        self.orientation, self.D, self.L, self.head = orientation, D, L, head
        R = D / 2
        self.R = R
        if orientation == "sphere":
            depth = R
        else:
            depth = {"hemispherical": R, "ellipsoidal_2to1": D / 4, "torispherical": D / 4, "flat": 0.0}[head]
        self.head_depth = depth
        self.H = D if orientation in ("horizontal", "sphere") else L + 2 * depth
        hs = np.linspace(0.0, self.H, n_level)
        V = np.zeros_like(hs); A = np.zeros_like(hs)
        if orientation == "sphere":
            # slices along vertical axis
            for k, h in enumerate(hs):
                zz = np.linspace(0, h, 401)
                r = np.sqrt(np.maximum(R * R - (zz - R) ** 2, 0))
                V[k] = np.trapezoid(math.pi * r * r, zz)
                A[k] = 2 * math.pi * R * h
        elif orientation == "horizontal":
            V = L * _seg_area(R, hs)
            A = L * _wet_arc(R, hs)
            if depth > 0:
                xs = np.linspace(0.0, depth, 401)          # axial position in head, 0 at tangent line
                r = R * np.sqrt(np.maximum(1 - (xs / depth) ** 2, 0.0))
                drdx = np.gradient(r, xs); drdx[-1] = drdx[-2]
                dl = np.sqrt(1 + np.minimum(drdx ** 2, 1e6))
                for k, h in enumerate(hs):
                    hp = h - (R - r)                       # level relative to the bottom of local circle
                    V[k] += 2 * np.trapezoid(_seg_area(r, hp), xs)
                    # surface element: wetted arc * slant length
                    A[k] += 2 * np.trapezoid(_wet_arc(r, hp) * dl, xs)
            else:
                A = A + 2 * _seg_area(R, hs)
        else:  # vertical
            for k, h in enumerate(hs):
                v = a = 0.0
                if depth > 0:
                    hb = min(h, depth)                     # bottom head
                    zz = np.linspace(0.0, hb, 301)         # height from bottom
                    r = R * np.sqrt(np.maximum(1 - ((depth - zz) / depth) ** 2, 0.0))
                    v += np.trapezoid(math.pi * r * r, zz)
                    drdz = np.gradient(r, zz) if hb > 0 else np.zeros_like(zz)
                    a += np.trapezoid(2 * math.pi * r * np.sqrt(1 + np.minimum(drdz ** 2, 1e6)), zz) if hb > 0 else 0.0
                else:
                    a += math.pi * R * R if h > 0 else 0.0
                hc = min(max(h - depth, 0.0), L)
                v += math.pi * R * R * hc; a += math.pi * D * hc
                if h > depth + L:
                    ht = h - depth - L
                    if depth > 0:
                        zz = np.linspace(0.0, ht, 301)
                        r = R * np.sqrt(np.maximum(1 - (zz / depth) ** 2, 0.0))
                        v += np.trapezoid(math.pi * r * r, zz)
                        drdz = np.gradient(r, zz)
                        a += np.trapezoid(2 * math.pi * r * np.sqrt(1 + np.minimum(drdz ** 2, 1e6)), zz)
                if depth == 0 and h >= self.H:
                    a += math.pi * R * R
                V[k] = v; A[k] = a
        self.h_tab, self.V_tab, self.A_tab = hs, V, A
        self.V_total = float(V[-1])
        self.A_total = float(A[-1])
        self.Ai_tab = np.gradient(V, hs)

    def V_liq(self, h):
        return float(np.interp(h, self.h_tab, self.V_tab))

    def level(self, V):
        return float(np.interp(V, self.V_tab, self.h_tab))

    def A_wet(self, h):
        return float(np.interp(h, self.h_tab, self.A_tab))

    def A_interface(self, h):
        return float(np.interp(h, self.h_tab, self.Ai_tab))

    def closed_form(self) -> dict:
        """Closed-form total volume and inner area (for QA)."""
        R, L, D = self.R, self.L, self.D
        if self.orientation == "sphere":
            return {"V": 4 / 3 * math.pi * R ** 3, "A": 4 * math.pi * R * R}
        cyl_V, cyl_A = math.pi * R * R * L, math.pi * D * L
        if self.head in ("ellipsoidal_2to1", "torispherical"):
            a = R; c = D / 4
            e = math.sqrt(1 - (c / a) ** 2)
            A_head = 2 * math.pi * a * a + math.pi * c * c / e * math.log((1 + e) / (1 - e))   # oblate spheroid, both halves
            return {"V": cyl_V + 4 / 3 * math.pi * R * R * c, "A": cyl_A + A_head}
        if self.head == "hemispherical":
            return {"V": cyl_V + 4 / 3 * math.pi * R ** 3, "A": cyl_A + 4 * math.pi * R * R}
        return {"V": cyl_V, "A": cyl_A + 2 * math.pi * R * R}


# ---------------------------------------------------------------------------------------------
# Axial radius profile and fire-spot geometry (also used by the 3-D vessel view)
# Axial coordinate s runs from the left (horizontal) / bottom (vertical) extreme of the vessel.
def profile(v: "Vessel", n_head: int = 24):
    """Inner radius profile [(s, r)] along the axis: head, shell, head."""
    R, d, L = v.R, v.head_depth, v.L
    if v.orientation == "sphere":
        s = np.linspace(0, 2 * R, 2 * n_head + 1)
        return [(float(a), float(np.sqrt(max(R * R - (a - R) ** 2, 0.0)))) for a in s]
    pts = []
    if d > 0:
        for a in np.linspace(0, d, n_head + 1):
            pts.append((float(a), float(R * np.sqrt(max(1 - ((d - a) / d) ** 2, 0.0)))))
    else:
        pts.append((0.0, 0.0))
    pts.append((d, R)); pts.append((d + L, R))
    if d > 0:
        for a in np.linspace(0, d, n_head + 1)[1:]:
            pts.append((float(d + L + a), float(R * np.sqrt(max(1 - (a / d) ** 2, 0.0)))))
    else:
        pts.append((L, 0.0))
    return pts


def total_axial(v: "Vessel") -> float:
    return 2 * v.R if v.orientation == "sphere" else v.L + 2 * v.head_depth


def spot_area(v: "Vessel", s0: float, s1: float, arc_deg: float) -> float:
    pr = profile(v, 60); ss = np.array([p[0] for p in pr]); rr = np.array([p[1] for p in pr])
    s = np.linspace(s0, s1, 200); r = np.interp(s, ss, rr)
    dr = np.gradient(r, s) if s1 > s0 else np.zeros_like(s)
    return float(np.trapezoid(r * np.sqrt(1 + np.minimum(dr ** 2, 1e4)), s) * np.radians(arc_deg))


def spot_elevation(v: "Vessel", s0: float, s1: float, theta_c_deg: float) -> float:
    """Height of the spot centre above the lowest inner point."""
    sm = 0.5 * (s0 + s1)
    if v.orientation == "vertical":
        return sm
    pr = profile(v, 60); r = float(np.interp(sm, [p[0] for p in pr], [p[1] for p in pr]))
    if v.orientation == "sphere":
        return sm
    return v.R + r * np.cos(np.radians(theta_c_deg))


def make_spots(v: "Vessel", fire: dict, level0: float) -> list[dict]:
    """Peak-load spots: user list (axial_start_pct / axial_end_pct of the T-T length,
    angle_from_top_deg = start of the arc, arc_deg) or defaults from peak_location and peak_area_fraction."""
    spots = []
    Lax = total_axial(v); d = v.head_depth
    user = fire.get("peak_spots")
    if user:
        for i, sp in enumerate(user):
            s0 = d + sp["axial_start_pct"] / 100 * v.L; s1 = d + sp["axial_end_pct"] / 100 * v.L
            th0 = sp.get("angle_from_top_deg", 0.0); arc = sp.get("arc_deg", 35.0)
            spots.append({"name": sp.get("name", f"Peak spot {i + 1}"), "s0": s0, "s1": s1, "theta0": th0, "arc": arc})
    else:
        loc = fire.get("peak_location", "both")
        f = fire.get("peak_area_fraction", 0.01)
        A = f * v.A_total
        if v.orientation == "horizontal":
            s0, s1 = d + 0.45 * v.L, d + 0.55 * v.L
            arc = min(np.degrees(A / max(spot_area(v, s0, s1, 1.0) / np.radians(1.0), 1e-9)), 360.0) if s1 > s0 else 30.0
            if loc in ("gas", "both"):
                spots.append({"name": "Peak - gas zone (top)", "s0": s0, "s1": s1, "theta0": -arc / 2, "arc": arc})
            if loc in ("liquid", "both"):
                spots.append({"name": "Peak - liquid zone (bottom)", "s0": s0, "s1": s1, "theta0": 180 - arc / 2, "arc": arc})
        else:
            h = 0.1 * (v.L if v.orientation == "vertical" else 2 * v.R)
            arc = 60.0
            def place(zc):
                s0 = max(zc - h / 2, 0.0); s1 = min(s0 + h, Lax)
                a = np.degrees(A / max(spot_area(v, s0, s1, 1.0) / np.radians(1.0), 1e-9))
                return s0, s1, min(a, 360.0)
            if loc in ("gas", "both"):
                s0, s1, a = place(d + 0.9 * v.L if v.orientation == "vertical" else 1.8 * v.R)
                spots.append({"name": "Peak - gas zone (top)", "s0": s0, "s1": s1, "theta0": -a / 2, "arc": a})
            if loc in ("liquid", "both"):
                zc = max(0.5 * level0, 0.06 * v.H) if level0 > 0 else 0.06 * v.H
                s0, s1, a = place(zc)
                spots.append({"name": "Peak - liquid zone (bottom)", "s0": s0, "s1": s1, "theta0": -a / 2, "arc": a})
    for sp in spots:
        sp["area_m2"] = spot_area(v, sp["s0"], sp["s1"], sp["arc"])
        sp["z_m"] = spot_elevation(v, sp["s0"], sp["s1"], sp["theta0"] + sp["arc"] / 2)
    return spots
