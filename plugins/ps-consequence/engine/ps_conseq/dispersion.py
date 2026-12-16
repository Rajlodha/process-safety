"""Screening dispersion and flash fire (skill 'flash-fire'): momentum jet + Gaussian plume.

Source: airborne release rate m_a(t) = release rate x (1 - rainout fraction), expanded-jet diameter d_e, velocity u_e and
density rho_e from the source-term engine; LFL / UFL of the released fluid (Le Chatelier with inert dilution).
Near field - free turbulent jet (Chen & Rodi 1980 form):
    axis mass fraction  Y_m = min(1, K_c d_e sqrt(rho_e / rho_a) / x),  K_c = 5.4
    radial profile      Y = Y_m exp(-K_r (r / x)^2),  K_r = 57  (concentration half-width ~ 0.11 x)
    axis velocity       u_m = 6.2 u_e d_e sqrt(rho_e / rho_a) / x
  valid until u_m = 2 u_wind (jet momentum dominates) - transition distance x_t.
Far field - Gaussian plume with ground reflection from a virtual source matched to the jet axis concentration at x_t:
    C = m_a / (2 pi u sigma_y sigma_z) exp(-y^2 / 2 sigma_y^2) [exp(-(z - H)^2 / 2 sigma_z^2) + exp(-(z + H)^2 / 2 sigma_z^2)]
    sigma_y, sigma_z: Briggs (1973) open-country / urban formulas for Pasquill classes A-F.
Concentrations as volume (mole) fraction; distances to fractions of the LFL (default 1 and 0.5; e.g. 0.6, 0.2 on request),
footprint at the evaluation height, flammable mass between LFL and UFL. Flash fire: everyone inside the envelope
(default the LFL contour) is a fatality; outside, no flash-fire fatality (thermal radiation from the cloud not modelled).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import yaml
from jsonschema import Draft202012Validator

import ps_conseq
from ps_core import mixture as mx
from .common import (M_AIR, R_GAS, apply_defaults, environment, read_json, sha, qa_section, inputs_section, assumptions_section,
                     LEVEL_COLOURS, SERIES)
from .source import Source

HERE = Path(__file__).resolve().parents[2]
DEFAULTS = yaml.safe_load((HERE / "data" / "dispersion_defaults.yaml").read_text(encoding="utf-8"))
K_C, K_R, K_U = 5.4, 57.0, 6.2
_n = {"type": "number"}
SCHEMA = {"type": "object", "additionalProperties": False, "required": ["dispersion_id", "source_term"], "properties": {
    "dispersion_id": {"type": "string", "pattern": "^[A-Za-z0-9_.-]{1,40}$"}, "title": {"type": "string"},
    "source_term": {"type": "string"}, "rainout": {"type": "string"}, "holes_mm": {"type": "array", "items": _n},
    "location": {"type": "object", "additionalProperties": False, "properties": {"E": _n, "N": _n, "bearing_deg": _n}},
    "weather": {"type": "object", "additionalProperties": False, "properties": {
        "stability": {"enum": list("ABCDEF")}, "wind_speed_m_s": {"type": "number", "minimum": 1, "maximum": 30},
        "from_deg": {"type": ["number", "null"]}, "surface": {"enum": ["rural", "urban"]}}},
    "ambient": {"type": "object"}, "lfl_fractions": {"type": "array", "items": {"type": "number", "exclusiveMinimum": 0, "maximum": 1}, "minItems": 1, "maxItems": 6},
    "flash_fire": {"type": "object"}, "evaluation_height_m": {"type": ["number", "null"]},
    "receptors": {"type": "array", "maxItems": 20, "items": {"type": "object", "required": ["name", "E", "N"], "properties": {"name": {"type": "string"}, "E": _n, "N": _n, "z": _n}}},
    "time_series": {"type": "object"}}}
_V = Draft202012Validator(SCHEMA)
ASSUMPTIONS = [
    "Airborne source = release rate x (1 - rainout fraction) from the rainout file if given (otherwise all released mass airborne); pool evaporation not included.",
    "Near field: free turbulent jet (Chen & Rodi form; axis constant 5.4, radial constant 57, velocity constant 6.2) along the release direction until the axis velocity falls to twice the wind speed.",
    "Far field: Gaussian plume with ground reflection, Briggs (1973) sigma_y / sigma_z for the Pasquill class and surface, virtual source matched to the jet axis concentration; passive (neutrally buoyant) - dense-gas slumping and buoyant rise are not modelled (flagged).",
    "Quasi-steady cloud at each time (continuous release); for short releases (travel time to the LFL distance longer than the release) the steady plume over-estimates the extent - flagged.",
    "Flammable limits of the released fluid by Le Chatelier with inert dilution (registry data); flammable mass = vapour mass between LFL and UFL.",
    "Flash fire: 100 % fatality inside the envelope (default LFL contour at the evaluation height), none outside; radiation from the burning cloud not modelled.",
]


def briggs(x, cls: str, surface: str):
    x = np.maximum(np.asarray(x, float), 1e-3)
    if surface == "urban":
        if cls in "AB": return 0.32 * x * (1 + 0.0004 * x) ** -0.5, 0.24 * x * (1 + 0.001 * x) ** 0.5
        if cls == "C": return 0.22 * x * (1 + 0.0004 * x) ** -0.5, 0.20 * x
        if cls == "D": return 0.16 * x * (1 + 0.0004 * x) ** -0.5, 0.14 * x * (1 + 0.0003 * x) ** -0.5
        return 0.11 * x * (1 + 0.0004 * x) ** -0.5, 0.08 * x * (1 + 0.0015 * x) ** -0.5
    sy = {"A": 0.22, "B": 0.16, "C": 0.11, "D": 0.08, "E": 0.06, "F": 0.04}[cls] * x * (1 + 0.0001 * x) ** -0.5
    sz = {"A": 0.20 * x, "B": 0.12 * x, "C": 0.08 * x * (1 + 0.0002 * x) ** -0.5, "D": 0.06 * x * (1 + 0.0015 * x) ** -0.5,
          "E": 0.03 * x * (1 + 0.0003 * x) ** -1, "F": 0.016 * x * (1 + 0.0003 * x) ** -1}[cls]
    return sy, sz


class Cloud:
    """Steady cloud for one source state. Coordinates: s along the cloud axis from the release point, n lateral, z height."""

    def __init__(self, m_a, d_e, u_e, rho_e, H, Mf, env, wx, horizontal=True):
        self.m, self.H, self.Mf, self.env, self.wx = m_a, H, Mf, env, wx
        self.rho_a = env["rho_air"]; self.rho_f = env["P"] * Mf / (R_GAS * env["T"])
        self.k = d_e * math.sqrt(max(rho_e, 1e-6) / self.rho_a)       # momentum-equivalent diameter
        u = wx["wind_speed_m_s"]
        self.u = u
        self.x_t = max(K_U * u_e * self.k / (2 * u), 0.0) if (horizontal and m_a > 0) else 0.0
        self.horizontal = horizontal
        if not horizontal:                                             # vertical / angled: plume from the jet top
            self.H = H + K_U * u_e * self.k / (2 * u)
        self.x_v = self._virtual()

    def _Yjet(self, s, r):
        s = np.maximum(s, 1e-6)
        Ym = np.minimum(1.0, K_C * self.k / s)
        return Ym * np.exp(-K_R * (r / s) ** 2)

    def _Cplume(self, x, n, z):
        sy, sz = briggs(x, self.wx["stability"], self.wx["surface"])
        return self.m / (2 * math.pi * self.u * sy * sz) * np.exp(-n * n / (2 * sy * sy)) * (np.exp(-(z - self.H) ** 2 / (2 * sz * sz)) + np.exp(-(z + self.H) ** 2 / (2 * sz * sz)))

    def _mass_frac_to_C(self, Y):
        rho_mix = 1.0 / (Y / self.rho_f + (1 - Y) / self.rho_a)
        return Y * rho_mix

    def _virtual(self):
        if self.x_t <= 0: return 1.0
        C_t = float(self._mass_frac_to_C(np.array(self._Yjet(np.array([self.x_t]), np.array([0.0]))))[0])
        lo, hi = 1e-3, 1e6
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if float(self._Cplume(np.array([mid]), 0.0, self.H)[0]) > C_t: lo = mid
            else: hi = mid
        return math.sqrt(lo * hi)

    def X(self, s, n, z):
        """Volume (mole) fraction of the released vapour."""
        s, n, z = np.broadcast_arrays(np.asarray(s, float), np.asarray(n, float), np.asarray(z, float))
        out = np.zeros(s.shape)
        if self.horizontal:
            jet = (s <= self.x_t) & (s > 0)
            r = np.sqrt(n ** 2 + (z - self.H) ** 2)
            Y = self._Yjet(s[jet], r[jet])
            out[jet] = (Y / self.Mf) / (Y / self.Mf + (1 - Y) / M_AIR)
            pl = s > self.x_t
        else:
            pl = s > 0
        C = self._Cplume(s[pl] - self.x_t + self.x_v, n[pl], z[pl])
        out[pl] = np.minimum(C / self.rho_f, 1.0)
        return out

    def reach(self, frac_X, z, s_max=None):
        """Furthest downwind distance on the axis (n = 0, height z) with X >= frac_X."""
        s_max = s_max or 1e5
        xs = np.unique(np.concatenate((np.geomspace(0.05, s_max, 1200), [self.x_t] if self.x_t > 0 else [])))
        X = self.X(xs, 0.0, z)
        idx = np.where(X >= frac_X)[0]
        if idx.size == 0: return None
        i = idx[-1]
        if i == len(xs) - 1: return float(xs[-1])
        x0, x1, a, b = xs[i], xs[i + 1], X[i], X[i + 1]
        return float(x0 + (math.log(a) - math.log(frac_X)) / (math.log(a) - math.log(max(b, 1e-30))) * (x1 - x0)) if b > 0 else float(x0)

    def flammable_mass(self, lfl, ufl, s_end):
        if not s_end: return 0.0
        xs = np.geomspace(0.05, s_end * 1.05, 160)
        tot = 0.0
        prev = None
        for x in xs:
            if self.horizontal and x <= self.x_t:
                rr = np.linspace(0, 0.6 * x, 80)
                Y = self._Yjet(np.full_like(rr, x), rr)
                Xv = (Y / self.Mf) / (Y / self.Mf + (1 - Y) / M_AIR)
                C = self._mass_frac_to_C(Y)
                m = float(np.trapezoid(np.where((Xv >= lfl) & (Xv <= ufl), C, 0.0) * 2 * math.pi * rr, rr))
            else:
                sy, sz = briggs(x - self.x_t + self.x_v, self.wx["stability"], self.wx["surface"])
                ny = np.linspace(-4 * sy, 4 * sy, 61); zz = np.linspace(0, self.H + 4 * sz, 61)
                NN, ZZ = np.meshgrid(ny, zz)
                C = self._Cplume(np.full_like(NN, x - self.x_t + self.x_v), NN, ZZ)
                Xv = C / self.rho_f
                m = float(np.trapezoid(np.trapezoid(np.where((Xv >= lfl) & (Xv <= ufl), C, 0.0), ny, axis=1), zz))
            if prev is not None:
                tot += 0.5 * (m + prev[1]) * (x - prev[0])
            prev = (x, m)
        return tot


def resolve(spec: dict, registry) -> dict:
    errs = [f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message}" for e in _V.iter_errors(spec)]
    if errs: raise ValueError("Schema errors:\n  " + "\n  ".join(errs))
    s = json.loads(json.dumps(spec)); applied = []
    apply_defaults(s, DEFAULTS, applied)
    st = read_json(s["source_term"], "source_term", "source-term")
    ro = read_json(s["rainout"], "rainout", "rainout") if s.get("rainout") else None
    s["lfl_fractions"] = sorted(set(s["lfl_fractions"]), reverse=True)
    return {"spec": s, "st": st, "ro": ro, "defaults_applied": applied,
            "input_sha256": sha([s, st["meta"].get("results_sha256"), ro and ro["meta"].get("results_sha256")])}


def evaluate(res: dict, registry) -> dict:
    s, st, ro = res["spec"], res["st"], res["ro"]
    env = environment(s["ambient"]); wx = s["weather"]
    src = Source(st, registry, ro)
    flam = mx.flammability(registry, src.comp)
    if not flam.get("flammable"):
        raise ValueError("Released fluid is not flammable - no flash fire (use a toxic dispersion skill)")
    LFL, UFL = flam["LFL_vol_pct"] / 100, (flam.get("UFL_vol_pct") or 100) / 100
    rel = src.rel
    loc = s.setdefault("location", {}); pos = rel.get("position") or {}
    loc.setdefault("E", pos.get("E", 0.0)); loc.setdefault("N", pos.get("N", 0.0)); loc.setdefault("bearing_deg", rel.get("bearing_deg", 90.0))
    b = math.radians(loc["bearing_deg"]); jet_h = np.array([math.sin(b), math.cos(b)])
    frm = wx.get("from_deg")
    ax_dir = jet_h if frm is None else -np.array([math.sin(math.radians(frm)), math.cos(math.radians(frm))])
    warn, qa = [], []
    orient = rel.get("orientation", "horizontal")
    if frm is not None and float(jet_h @ ax_dir) < math.cos(math.radians(10)) and orient == "horizontal":
        warn.append("Jet and wind are not aligned: the cloud is assumed to lie along the wind direction (near-field jet deflection not modelled)")
    elev = rel.get("elevation_m", 1.0)
    zr = s["evaluation_height_m"] if s.get("evaluation_height_m") is not None else elev
    fracs = s["lfl_fractions"]; env_frac = s["flash_fire"]["envelope_lfl_fraction"]
    if env_frac not in fracs: fracs = sorted(set(fracs + [env_frac]), reverse=True)
    Mf = src.fluid.MW / 1000.0
    origin = np.array([loc["E"], loc["N"]])
    perp = np.array([-ax_dir[1], ax_dir[0]])
    if src.fluid.MW > 1.15 * 28.96:
        warn.append(f"Released vapour is heavier than air (MW {src.fluid.MW:.1f}): dense-gas slumping not modelled - ground-level extent may be under-estimated")
    views, holes_out = [], []
    recs = s.get("receptors", [])
    for hm in [h["hole_mm"] for h in st["holes"] if ("holes_mm" not in s or h["hole_mm"] in s["holes_mm"])]:
        h = src.holes[hm]
        if h["initial"]["rate_kg_s"] <= 0: continue

        def cloud_at(t, m_override=None):
            js = src.state(hm, t, m_override)
            m_a = js["m"] * (1 - js["x_rain"])
            cl = Cloud(m_a, js["d_j"] or 0.01, js["u_j"], js["rho_j"], elev, Mf, env, wx, horizontal=(orient == "horizontal"))
            return js, m_a, cl
        js0, ma0, cl0 = cloud_at(0.0)
        if js0["T_j"] < env["T"] - 40 and js0["w_liq"] > 0.05:
            warn.append(f"{hm:g} mm: cold two-phase jet ({js0['T_j'] - 273.15:.0f} C, {100 * js0['w_liq']:.0f} wt% liquid) - initially dense cloud; passive model may under-estimate the ground-level extent")
        reach = {f"{f:g}": cl0.reach(f * LFL, zr) for f in fracs}
        far = max([v for v in reach.values() if v] + [5.0])
        # plan grid (local s, n) -> E/N
        smax = 1.15 * far
        sv = np.linspace(-0.1 * smax, smax, 121)
        nmax = 0.0
        for f in fracs:
            xs_ = np.geomspace(0.05, smax, 300)
            sy, _ = briggs(np.maximum(xs_ - cl0.x_t + cl0.x_v, 1e-3), wx["stability"], wx["surface"])
            nmax = max(nmax, float(np.max(np.where(xs_ <= (reach.get(f"{f:g}") or 0), np.where(xs_ <= cl0.x_t, 0.3 * xs_, 3 * sy), 0))))
        nmax = max(nmax * 1.3, 0.12 * smax, 2.0)
        nv = np.linspace(-nmax, nmax, 81)
        SS, NN = np.meshgrid(sv, nv)
        Xg = cl0.X(SS, NN, np.full_like(SS, zr))
        ratio = Xg / LFL
        E = origin[0] + SS * ax_dir[0] + NN * perp[0]; Nn = origin[1] + SS * ax_dir[1] + NN * perp[1]
        half = {}
        for f in fracs:
            mask = ratio >= f
            half[f"{f:g}"] = float(np.max(np.abs(NN[mask]))) if mask.any() else None
        area = {f"{f:g}": float(np.sum(ratio >= f) * (sv[1] - sv[0]) * (nv[1] - nv[0])) for f in fracs}
        fmass = cl0.flammable_mass(LFL, UFL, reach.get("1") or reach.get(f"{max(fracs):g}"))
        # axis profile
        xs_p = np.geomspace(0.2, smax * 1.5, 300)
        Xax = cl0.X(xs_p, 0.0, zr)
        # receptors
        rec_out = []
        for r in recs:
            d = np.array([r["E"], r["N"]]) - origin
            Xr = float(cl0.X(np.array([d @ ax_dir]), np.array([d @ perp]), np.array([r.get("z", zr)]))[0])
            rec_out.append({"name": r["name"], "X_vol_frac": Xr, "X_over_LFL": Xr / LFL, "inside_flash_fire": Xr >= env_frac * LFL})
        # time series
        grid_t = src.time_grid(hm, s["time_series"]["max_points"])
        tl = {"t_s": [], "airborne_kg_s": [], "flammable_mass_kg": [], "reach": {f"{f:g}": [] for f in fracs}}
        for t in grid_t:
            js, ma, cl = cloud_at(t)
            tl["t_s"].append(t); tl["airborne_kg_s"].append(ma)
            if ma <= 0:
                for f in fracs: tl["reach"][f"{f:g}"].append(None)
                tl["flammable_mass_kg"].append(0.0); continue
            rr_ = {f"{f:g}": cl.reach(f * LFL, zr) for f in fracs}
            for k, v in rr_.items(): tl["reach"][k].append(v)
            tl["flammable_mass_kg"].append(cl.flammable_mass(LFL, UFL, rr_.get("1") or rr_.get(f"{max(fracs):g}")) if len(tl["t_s"]) % 3 == 1 or t == grid_t[-1] else None)
        dur = h["totals"]["duration_s"]
        if reach.get("1") and reach["1"] / wx["wind_speed_m_s"] > dur:
            warn.append(f"{hm:g} mm: travel time to the LFL distance ({reach['1'] / wx['wind_speed_m_s']:.0f} s) exceeds the release duration ({dur:.0f} s) - steady plume over-estimates")
        qa.append({"status": "info", "check": f"{hm:g} mm: jet / plume transition", "detail": f"x_t = {cl0.x_t:.1f} m; virtual source {cl0.x_v:.1f} m; airborne {ma0:.4g} kg/s"})
        lines = _contours(E, Nn, ratio, fracs)
        holes_out.append({"hole_mm": hm, "airborne_kg_s": ma0, "x_transition_m": cl0.x_t, "distance_downwind_m": reach, "max_half_width_m": half,
                          "footprint_area_m2": area, "flammable_mass_kg": fmass, "receptors": rec_out, "contours": lines,
                          "flash_fire": {"envelope_lfl_fraction": env_frac, "distance_m": reach.get(f"{env_frac:g}"), "half_width_m": half.get(f"{env_frac:g}"),
                                         "area_m2": area.get(f"{env_frac:g}")},
                          "axis_profile": {"x_m": xs_p.tolist(), "X_over_LFL": (Xax / LFL).tolist()},
                          "grid": {"E": np.round(E, 3).tolist(), "N": np.round(Nn, 3).tolist(), "X_over_LFL": np.round(ratio, 5).tolist()},
                          "time_series": tl})
        # ---- view ----
        kp = [{"k": "Distance to LFL", "v": reach.get("1") or "–", "u": "m", "n": f"at {zr:g} m height, downwind"},
              {"k": "Distance to ½ LFL", "v": reach.get("0.5") or "–", "u": "m", "n": "flammable-range uncertainty"},
              {"k": "Flash fire envelope", "v": area.get(f"{env_frac:g}") or 0, "u": "m²", "n": f"{env_frac:g} LFL footprint area"},
              {"k": "Flammable mass", "v": fmass, "u": "kg", "n": "vapour between LFL and UFL (t = 0)"},
              {"k": "Airborne rate", "v": ma0, "u": "kg/s", "n": f"{wx['stability']} / {wx['wind_speed_m_s']:g} m/s"}]
        fr_cols = [f"{f:g} LFL" for f in fracs]
        tr_p = [{"type": "scatter", "mode": "lines", "x": xs_p.tolist(), "y": (Xax / LFL).tolist(), "name": "Axis concentration", "line": {"color": "--s2", "width": 2.4}}]
        shp = [{"type": "line", "xref": "paper", "x0": 0, "x1": 1, "y0": f, "y1": f, "line": {"color": LEVEL_COLOURS[i % 8], "width": 1, "dash": "dot"}} for i, f in enumerate(fracs)]
        if cl0.x_t > 0:
            shp.append({"type": "line", "x0": cl0.x_t, "x1": cl0.x_t, "yref": "paper", "y0": 0, "y1": 1, "line": {"color": "--muted", "dash": "dash", "width": 1}})
        ann = [{"xref": "paper", "x": 1, "y": math.log10(f), "text": f"{f:g} LFL", "showarrow": False, "xanchor": "right", "yanchor": "bottom", "font": {"size": 10, "color": LEVEL_COLOURS[i % 8]}} for i, f in enumerate(fracs)]
        tr_plan = [{"type": "scatter", "mode": "lines", "x": [p[0] for p in ln] + [None], "y": [p[1] for p in ln] + [None], "name": f"{f} LFL",
                    "line": {"color": LEVEL_COLOURS[i % 8], "width": 2}, "legendgroup": f, "showlegend": j == 0}
                   for i, (f, lns) in enumerate(lines.items()) for j, ln in enumerate(lns)]
        tr_plan.append({"type": "scatter", "mode": "markers", "x": [origin[0]], "y": [origin[1]], "name": "Release point", "marker": {"symbol": "x", "size": 11, "color": "--ink"}})
        if recs:
            tr_plan.append({"type": "scatter", "mode": "markers+text", "x": [r["E"] for r in recs], "y": [r["N"] for r in recs], "text": [r["name"] for r in recs],
                            "textposition": "top center", "name": "Receptors", "marker": {"size": 10, "color": "--s1", "symbol": "square"}})
        secs = [
            {"type": "table", "title": "Distances to fractions of the LFL", "full": True,
             "desc": f"LFL {100 * LFL:.2f} vol%, UFL {100 * UFL:.1f} vol% of the released fluid. Downwind along the cloud axis at {zr:g} m height; half-width and footprint area at the same height.",
             "cols": ["Fraction", "Concentration (vol%)", "Downwind (m)", "Max half-width (m)", "Footprint area (m²)"], "num": [False, True, True, True, True],
             "rows": [[f"{f:g} LFL", 100 * f * LFL, reach[f"{f:g}"], half[f"{f:g}"], area[f"{f:g}"]] for f in fracs]},
            {"type": "chart", "title": "Concentration along the cloud axis", "desc": "Axis concentration as a fraction of the LFL; dashed vertical line = jet / plume transition.",
             "traces": tr_p, "shapes": shp, "annotations": ann,
             "layout": {"x": {"title": "Downwind distance (m)", "type": "log"}, "y": {"title": "Concentration / LFL", "log_toggle": True, "floor": 1e-3}}},
            {"type": "chart", "title": "Flammable footprint (plan)", "desc": f"Contours of fractions of the LFL at {zr:g} m height (local E/N, m).", "traces": tr_plan, "square": True,
             "layout": {"x": {"title": "East (m)"}, "y": {"title": "North (m)"}}},
            {"type": "table", "title": "Flash fire", "cols": ["Quantity", "Value"], "num": [False, True], "rows": [
                ["Envelope", f"{env_frac:g} LFL"], ["Downwind extent (m)", reach.get(f"{env_frac:g}")], ["Max half-width (m)", half.get(f"{env_frac:g}")],
                ["Envelope area (m²)", area.get(f"{env_frac:g}")], ["Fatality inside envelope", "100 %"], ["Flammable mass (kg)", fmass],
                ["Jet / plume transition (m)", cl0.x_t], ["Airborne rate (kg/s)", ma0], ["Rainout fraction at t = 0", js0["x_rain"]]]},
            {"type": "table", "title": "Receptors", "desc": "Concentration at each receptor (t = 0) and whether it lies inside the flash-fire envelope." if recs else "No receptors given.",
             "cols": ["Receptor", "E (m)", "N (m)", "Concentration (vol%)", "Fraction of LFL", "Inside flash fire"], "num": [False, True, True, True, True, False],
             "rows": [[r["name"], r["E"], r["N"], 100 * x["X_vol_frac"], x["X_over_LFL"], "yes - fatality" if x["inside_flash_fire"] else "no"] for r, x in zip(recs, rec_out)]},
            {"type": "chart", "title": "Cloud extent over time", "desc": "Downwind distance to each LFL fraction as the release decays (quasi-steady).",
             "traces": [{"type": "scatter", "mode": "lines", "x": tl["t_s"], "y": tl["reach"][f"{f:g}"], "name": f"{f:g} LFL", "line": {"color": LEVEL_COLOURS[i % 8], "width": 2}}
                        for i, f in enumerate(fracs)],
             "layout": {"x": {"title": "Time (s)"}, "y": {"title": "Downwind distance (m)", "rangemode": "tozero"}, "hovermode": "x unified"}},
            {"type": "chart", "title": "Flammable mass over time", "desc": "Vapour mass between LFL and UFL (input for VCE).",
             "traces": [{"type": "scatter", "mode": "lines+markers", "x": [t for t, m in zip(tl["t_s"], tl["flammable_mass_kg"]) if m is not None],
                         "y": [m for m in tl["flammable_mass_kg"] if m is not None], "name": "Flammable mass", "line": {"color": "--s2", "width": 2}}],
             "layout": {"x": {"title": "Time (s)"}, "y": {"title": "kg", "rangemode": "tozero"}, "hovermode": "x unified"}},
        ]
        views.append({"label": f"{hm:g} mm", "kpis": kp, "sections": secs})
    out = {"schema": "dispersion", "schema_version": "1.0",
           "meta": {"engine": f"ps_conseq {ps_conseq.__version__}", "dispersion_id": s["dispersion_id"], "title": s.get("title", ""), "input_sha256": res["input_sha256"],
                    "registry": registry.stamp(), "source_term": {"case_id": st["meta"]["case_id"], "results_sha256": st["meta"].get("results_sha256")},
                    "upstream": {k: v for k, v in (("source term", st["meta"].get("results_sha256")), ("rainout", ro and ro["meta"].get("results_sha256"))) if v}},
           "inputs": s, "defaults_applied": res["defaults_applied"], "flammability": {"LFL_vol_pct": 100 * LFL, "UFL_vol_pct": 100 * UFL, "flags": flam.get("flags", [])},
           "fuel": {"MW": src.fluid.MW, "LHV_MJ_kg": src.fuel["LHV"] / 1e6, "composition": src.comp},
           "release": {"origin": origin.tolist(), "axis": ax_dir.tolist(), "elevation_m": elev, "orientation": orient, "evaluation_height_m": zr},
           "holes": holes_out, "qa": qa, "warnings": warn + [w for w in st.get("warnings", []) if "PRESET" in w], "assumptions": ASSUMPTIONS}
    out["summary"] = {f"{h['hole_mm']:g} mm": {"LFL_m": h["distance_downwind_m"].get("1"), "half_LFL_m": h["distance_downwind_m"].get("0.5"),
                                               "flammable_mass_kg": round(h["flammable_mass_kg"], 3)} for h in holes_out}
    out["report"] = {"eyebrow": "Process Safety · Dispersion & Flash Fire", "title": f"Flash fire {s['dispersion_id']}", "subtitle": s.get("title", ""),
                     "file_stem": f"{s['dispersion_id']}_dispersion", "view_label": "Hole", "default_view": min(1, len(views) - 1),
                     "badges": [["Weather", f"{wx['stability']} / {wx['wind_speed_m_s']:g} m/s, {wx['surface']}"], ["LFL", f"{100 * LFL:.2f} vol%"],
                                ["Evaluation height", f"{zr:g} m"], ["Source term", st["meta"]["case_id"]], ["Engine", out["meta"]["engine"]]],
                     "views": views,
                     "common": [qa_section(out), inputs_section(out, [(d["field"], d["value"], d["field"]) for d in res["defaults_applied"]]), assumptions_section(out)]}
    return out


def _contours(E, N, ratio, fracs):
    import contourpy
    gen = contourpy.contour_generator(E, N, ratio, line_type="Separate")
    return {f"{f:g}": [np.round(ln, 3).tolist() for ln in gen.lines(f)] for f in fracs}
