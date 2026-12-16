"""Steel strength and thermal properties vs temperature; insulation layers.

ATS(T) = UTS(T) * k_s * k_y   (Scandpower 2004, 5.2 / 5.6)
  k_s = 0.85 for typical data, 1.0 for guaranteed-minimum data; k_y = 1.0 for well-documented UTS.
UTS(T): either a Scandpower Appendix C table (default for the grades that have one) or
UTS20 * k(T) with EN 1993-1-2 factors (carbon: k_y,theta; stainless: k_u,theta).
Yield(T) for the 'yield' criterion: yield20 * k_y,theta (carbon) or k_0.2p,theta (stainless).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import yaml

DATA = Path(__file__).resolve().parents[2] / "data" / "materials.yaml"


def _cp_carbon(Tc):
    T = Tc
    if T < 600: return 425 + 0.773 * T - 1.69e-3 * T ** 2 + 2.22e-6 * T ** 3
    if T < 735: return 666 + 13002 / (738 - T)
    if T < 900: return 545 + 17820 / (T - 731)
    return 650.0


def _k_carbon(Tc):
    return 54 - 3.33e-2 * Tc if Tc < 800 else 27.3


def _cp_stainless(Tc):
    return 450 + 0.280 * Tc - 2.91e-4 * Tc ** 2 + 1.34e-7 * Tc ** 3


def _k_stainless(Tc):
    return 14.6 + 1.27e-2 * Tc


class Library:
    def __init__(self, path: Path = DATA):
        self.raw = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
        self.path = Path(path)

    def grade(self, name: str, overrides: dict | None = None) -> "Steel":
        g = self.raw["grades"].get(name)
        if g is None and name != "user":
            raise ValueError(f"Unknown steel grade '{name}'. Available: {', '.join(self.raw['grades'])} or 'user'.")
        return Steel(self, name, g, overrides or {})

    def insulation(self, typ: str, user: dict | None = None) -> dict:
        t = dict(self.raw["insulation"]["types"].get(typ, {}))
        if not t and not user:
            raise ValueError(f"Unknown insulation type '{typ}'. Available: {', '.join(self.raw['insulation']['types'])}")
        t.update(user or {})
        return t


class Steel:
    def __init__(self, lib: Library, name: str, g: dict | None, ov: dict):
        self.lib, self.name = lib, name
        g = dict(g or {})
        st = dict(g.get("strength", {})); st.update(ov.get("strength", {}))
        self.family = ov.get("family", g.get("family", "carbon"))
        self.density = ov.get("density", g.get("density", 7850))
        self.label = ov.get("name", g.get("name", name))
        self.strength = st
        th = dict(g.get("thermal", {})); th.update(ov.get("thermal", {}))
        self.thermal = th
        self.notes, self.status = [], []
        R = lib.raw
        m = st.get("method", "en1993")
        if m == "scandpower":
            tab = R["scandpower_uts_tables"]
            self._uts_T = np.array(tab["T_C"], float)
            self._uts = np.array(tab["tables"][st["table"]], float)
            self.notes.append(f"UTS(T): Scandpower 2004 App. C table {st['table']} (typical values, HydDown transcription)")
            if st.get("uts20"):          # keep the table's temperature shape, scale to the given room-temperature UTS
                self._uts = self._uts * float(st["uts20"]) / self._uts[0]
                self.notes.append(f"Table scaled to UTS20 = {st['uts20']} MPa ('material strength' convention)")
            self.status.append(("UTS(T) table", tab["status"]))
        elif m == "table":                       # user table
            self._uts_T = np.array(st["T_C"], float); self._uts = np.array(st["uts_MPa"], float)
            self.notes.append("UTS(T): user table"); self.status.append(("UTS(T) table", "user"))
        else:
            if self.family == "carbon":
                c = R["en1993_carbon"]
                self._uts_T = np.array(c["T_C"], float); self._uts = st["uts20"] * np.array(c["k_y"], float)
                self.notes.append("UTS(T) = UTS20 x k_y,theta (EN 1993-1-2 Table 3.1) - approximation (no UTS factor for carbon steel in EN 1993-1-2)")
                self.status.append(("EN 1993-1-2 Table 3.1", c["status"]))
            else:
                s = R["en1993_stainless"]; eg = st.get("en_grade", "1.4401")
                self._uts_T = np.array(s["T_C"], float); self._uts = st["uts20"] * np.array(s["grades"][eg]["k_u"], float)
                self.notes.append(f"UTS(T) = UTS20 x k_u,theta (EN 1993-1-2 Annex C, grade {eg})")
                self.status.append((f"EN 1993-1-2 Table C.1 ({eg})", s["status"]))
            if st.get("note"): self.notes.append(st["note"])
        # yield retention
        self.yield_retention = ov.get("yield_retention", st.get("yield_retention", "k_y"))
        if self.family == "carbon":
            c = R["en1993_carbon"]; self._y_T = np.array(c["T_C"], float)
            if self.yield_retention not in ("k_y", "k_p"):
                raise ValueError("yield_retention must be k_y (effective yield, 2 % strain) or k_p (proportional limit)")
            self._yk = np.array(c[self.yield_retention], float)
            if self.yield_retention == "k_p":
                self.notes.append("Yield(T) = yield20 x k_p,theta (EN 1993-1-2 proportional limit - conservative)")
        else:
            s = R["en1993_stainless"]; eg = st.get("en_grade", "1.4401" if self.family == "austenitic" else "1.4462")
            self._y_T = np.array(s["T_C"], float); self._yk = np.array(s["grades"][eg]["k_02p"], float)
        self.yield20 = st.get("yield20")
        self.k_s = float(ov.get("k_s", st.get("k_s", 0.85)))
        self.k_y = float(ov.get("k_y", 1.0))
        # thermal
        cp = th.get("cp", "carbon")
        if isinstance(cp, str) and cp.startswith("scandpower:"):
            t = R["scandpower_cp_tables"]; self._cp_T = np.array(t["T_C"], float); self._cp = np.array(t["tables"][cp.split(":")[1]], float)
            self.cp_fn = lambda Tc: float(np.interp(Tc, self._cp_T, self._cp))
            self.notes.append(f"cp(T): Scandpower table {cp.split(':')[1]}")
        elif cp == "stainless":
            self.cp_fn = _cp_stainless; self.notes.append("cp(T): EN 1993-1-2 Annex C stainless equation")
        else:
            self.cp_fn = _cp_carbon; self.notes.append("cp(T): EN 1993-1-2 3.4.1.2 carbon steel")
        self.k_fn = _k_stainless if th.get("k") == "stainless" else _k_carbon

    def uts(self, Tc):
        return np.interp(Tc, self._uts_T, self._uts)

    def ats(self, Tc):
        return self.uts(Tc) * self.k_s * self.k_y

    def yield_strength(self, Tc):
        return self.yield20 * np.interp(Tc, self._y_T, self._yk) if self.yield20 else None

    def allowable(self, Tc, criterion: str):
        return self.ats(Tc) if criterion == "uts" else self.yield_strength(Tc)

    def describe(self) -> dict:
        return {"grade": self.name, "name": self.label, "family": self.family, "density_kg_m3": self.density,
                "uts20_MPa": float(self.uts(20.0)), "yield20_MPa": self.yield20, "k_s": self.k_s, "k_y": self.k_y,
                "notes": self.notes, "data_status": [{"item": a, "status": b} for a, b in self.status]}


def k_layer(layer: dict, Tc: float) -> float:
    tab = layer["k_W_mK"]
    if isinstance(tab, (int, float)): return float(tab)
    xs = [p[0] for p in tab]; ys = [p[1] for p in tab]
    return float(np.interp(Tc, xs, ys))


def von_mises_cyl(dP_Pa, D_in, t, sigma_ext_Pa=0.0):
    """Membrane von Mises stress of a cylindrical shell under internal over-pressure dP (Pa).
    hoop = dP*Dm/(2t), longitudinal = dP*Dm/(4t) + external longitudinal stress, radial = -dP/2."""
    Dm = D_in + t
    sh = dP_Pa * Dm / (2 * t); sl = dP_Pa * Dm / (4 * t) + sigma_ext_Pa; sr = -0.5 * max(dP_Pa, 0.0)
    return math.sqrt(0.5 * ((sh - sl) ** 2 + (sl - sr) ** 2 + (sr - sh) ** 2))


def von_mises_sphere(dP_Pa, D_in, t):
    Dm = D_in + t
    s = dP_Pa * Dm / (4 * t); sr = -0.5 * max(dP_Pa, 0.0)
    return abs(s - sr)
