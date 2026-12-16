"""Component registry loader.

Usage
-----
>>> from ps_core.registry import Registry
>>> reg = Registry.load()
>>> reg.resolve("nC4").id
'n-butane'
>>> reg.map_names(["Methane", "i-Butane", "Mystery-X"])   # for H&MB import
{'Methane': 'methane', 'i-Butane': 'isobutane', 'Mystery-X': None}

Rules
-----
* Every component file is validated against schema/component.schema.json on load.
* Aliases are matched after normalisation (case, spaces, -, _, (, ), ',', '.').
  A normalised alias that points at two components is a load error, never a silent pick.
* Unknown names raise UnknownComponent with close-match suggestions; nothing is guessed.
* `Registry.fingerprint` is a SHA-256 over all registry files, stamped into every run.
"""
from __future__ import annotations

import difflib
import hashlib
import json
import math
import re
from statistics import NormalDist
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

import yaml
from jsonschema import Draft202012Validator

DEFAULT_ROOT = Path(__file__).resolve().parents[1] / "data" / "registry"
AEGL_DURATIONS_MIN = (10, 30, 60, 240, 480)
MOLAR_VOLUME_25C_L = 24.465  # L/mol, ideal gas at 25 C, 101.325 kPa


class RegistryError(Exception):
    """Registry files are inconsistent (schema, sources, aliases)."""


class UnknownComponent(KeyError):
    def __init__(self, name: str, suggestions: list[str]):
        self.name, self.suggestions = name, suggestions
        hint = f" Did you mean: {', '.join(suggestions)}?" if suggestions else ""
        super().__init__(f"Unknown component '{name}'.{hint} Add it to the registry or map it explicitly.")


def normalise(label: str) -> str:
    return re.sub(r"[\s\-_(),.]", "", str(label).lower())


def ppm_to_mg_m3(ppm: float, mw_g_mol: float) -> float:
    """Gas concentration conversion at 25 C and 1 atm."""
    return ppm * mw_g_mol / MOLAR_VOLUME_25C_L


@dataclass(frozen=True)
class AeglResult:
    """AEGL at an arbitrary exposure duration.

    method: 'tabulated' (one of 10/30/60/240/480 min), 'log-log interpolation' (between two tabulated
    durations, i.e. C^n t = k with n fitted locally), 'held at 10 min' or 'held at 8 h'.
    value None = not recommended (NR) / not available at that duration.
    """
    level: int
    t_min: float
    value: float | None
    method: str
    flags: tuple[str, ...] = ()
    lel_fraction: float | None = None   # value / LEL, when the registry holds the LEL


@dataclass(frozen=True)
class Component:
    data: dict = field(repr=False)

    # identity
    @property
    def id(self) -> str: return self.data["id"]
    @property
    def name(self) -> str: return self.data["name"]
    @property
    def cas(self) -> str: return self.data["cas"]
    @property
    def mw(self) -> float: return self.data["reference_constants"]["mw_g_mol"]
    @property
    def flags(self) -> dict: return self.data["flags"]

    # flammability
    def flam(self, key: str) -> float | None:
        v = self.data.get("flammability", {}).get(key)
        return None if v is None else v["value"]
    @property
    def lfl_vol_pct(self) -> float | None: return self.flam("lfl_vol_pct")
    @property
    def ufl_vol_pct(self) -> float | None: return self.flam("ufl_vol_pct")
    @property
    def lhv_MJ_kg(self) -> float | None: return self.flam("lhv_MJ_kg")

    # toxicity
    @property
    def toxicity(self) -> dict: return self.data.get("toxicity", {})

    def aegl(self, level: int, duration_min: int) -> float | None:
        """AEGL-1/2/3 in ppm at one of 10/30/60/240/480 min; None = not recommended / not available."""
        t = self.toxicity.get("aegl_ppm")
        if not t: return None
        if duration_min not in AEGL_DURATIONS_MIN:
            raise ValueError(f"AEGL durations are {AEGL_DURATIONS_MIN} min; interpolation is not done here.")
        return t[f"aegl{level}"][AEGL_DURATIONS_MIN.index(duration_min)]

    def aegl_at(self, level: int, t_min: float) -> AeglResult | None:
        """AEGL-1/2/3 (ppm) for any exposure duration.

        * 10-480 min: tabulated value or log-log interpolation between the bracketing durations.
        * < 10 min: the 10-min value is used (EPA does not derive shorter durations) - flagged; this is
          conservative for a threshold because tolerable concentrations rise as duration falls.
        * > 8 h: the 8-h value is used - flagged as NON-conservative.
        * A bracket containing NR gives value None (no value is invented).
        Returns None if the component has no AEGLs.
        """
        t = self.toxicity.get("aegl_ppm")
        if not t: return None
        if level not in (1, 2, 3): raise ValueError("AEGL level must be 1, 2 or 3")
        if t_min <= 0: raise ValueError("Exposure duration must be positive")
        row, d = t[f"aegl{level}"], AEGL_DURATIONS_MIN
        flags = [f"EPA status: {t['status']}"] if t["status"] != "final" else []
        if t_min < d[0]:
            v, method = row[0], "held at 10 min"
            flags.append("Duration below 10 min: 10-min AEGL used (conservative)")
        elif t_min > d[-1]:
            v, method = row[-1], "held at 8 h"
            flags.append("Duration above 8 h: 8-h AEGL used (NON-conservative)")
        elif t_min in d:
            v, method = row[d.index(t_min)], "tabulated"
        else:
            i = next(k for k in range(len(d) - 1) if d[k] < t_min < d[k + 1])
            c0, c1 = row[i], row[i + 1]
            method = "log-log interpolation"
            if c0 is None or c1 is None:
                v = None
            else:
                v = c0 * (t_min / d[i]) ** (math.log(c1 / c0) / math.log(d[i + 1] / d[i]))
        if v is None:
            flags.append("Not recommended (NR) by EPA at this duration")
        lel = t.get("lel_ppm")
        frac = None if (v is None or lel is None) else v / lel
        if frac is not None and frac > 0.1:
            flags.append(f"Value is {frac:.0%} of LEL ({lel:g} ppm): explosion hazard governs")
        return AeglResult(level, float(t_min), v, method, tuple(flags), frac)

    def aegl_table(self, durations_min: Iterable[float] = (10, 15, 20, 30, 60, 120, 240, 480)) -> dict[int, list[AeglResult]]:
        """AEGL-1/2/3 over a set of exposure windows (standard + interpolated)."""
        if not self.toxicity.get("aegl_ppm"): return {}
        return {lv: [self.aegl_at(lv, t) for t in durations_min] for lv in (1, 2, 3)}

    def probit(self, set_id: str | None = None) -> dict | None:
        """Probit constants; default set unless set_id is given."""
        sets = self.toxicity.get("probits", [])
        if set_id is None:
            d = [p for p in sets if p["default"]]
            return d[0] if d else None
        for p in sets:
            if p["id"] == set_id: return p
        raise KeyError(f"{self.id}: no probit set '{set_id}' (have: {[p['id'] for p in sets]})")

    def probit_for_basis(self, order: Iterable[str]) -> tuple[dict | None, bool]:
        """Pick the first available probit set from a project basis order, e.g. ['hse-derived', 'rivm'].
        Returns (set, fell_back). fell_back=True means none of the requested sets exists and the
        component default was used; the caller must report this in the run warnings."""
        ids = {p["id"]: p for p in self.toxicity.get("probits", [])}
        for sid in order:
            if sid in ids: return ids[sid], False
        return self.probit(), True

    def conc_for_probability(self, prob: float, t_min: float, set_id: str | None = None) -> float:
        """Inverse probit: concentration (ppm) giving fatality probability `prob` for exposure t_min."""
        p = self.probit(set_id)
        if p is None: raise KeyError(f"{self.id}: no probit relation in registry")
        pr = 5.0 + NormalDist().inv_cdf(prob)
        t = t_min if p["t_unit"] == "min" else t_min * 60.0
        c = (math.exp((pr - p["a"]) / p["b"]) / t) ** (1.0 / p["n"])
        return c if p["c_unit"] == "ppm" else c * MOLAR_VOLUME_25C_L / self.mw

    # UK HSE dangerous toxic loads
    @property
    def hse_dtl(self) -> dict | None: return self.toxicity.get("toxic_load_hse")

    def toxic_load(self, conc_ppm: float, t_min: float) -> float:
        """HSE toxic load C^n t (ppm^n.min) using the HSE exponent n."""
        d = self.hse_dtl
        if d is None: raise KeyError(f"{self.id}: no HSE SLOT/SLOD data in registry")
        return conc_ppm ** d["n"] * t_min

    def hse_level(self, conc_ppm: float, t_min: float) -> str:
        """'SLOD', 'SLOT' or 'below SLOT' for a constant exposure."""
        d, tl = self.hse_dtl, self.toxic_load(conc_ppm, t_min)
        return "SLOD" if tl >= d["slod_dtl"] else "SLOT" if tl >= d["slot_dtl"] else "below SLOT"

    def probit_value(self, conc_ppm: float, t_min: float, set_id: str | None = None) -> float:
        p = self.probit(set_id)
        if p is None: raise KeyError(f"{self.id}: no probit relation in registry")
        c = conc_ppm if p["c_unit"] == "ppm" else ppm_to_mg_m3(conc_ppm, self.mw)
        t = t_min if p["t_unit"] == "min" else t_min * 60.0
        return p["a"] + p["b"] * math.log(c ** p["n"] * t)


class Registry:
    def __init__(self, root: Path, meta: dict, sources: dict, components: dict[str, Component], fingerprint: str):
        self.root, self.meta, self.sources, self.components, self.fingerprint = root, meta, sources, components, fingerprint
        self._alias: dict[str, str] = {}
        for c in components.values():
            for a in [c.id, c.cas, c.name, *c.data["aliases"]]:
                k = normalise(a)
                if k in self._alias and self._alias[k] != c.id:
                    raise RegistryError(f"Alias '{a}' maps to both '{self._alias[k]}' and '{c.id}'")
                self._alias[k] = c.id

    # ---------- loading ----------
    @classmethod
    def load(cls, root: str | Path | None = None) -> "Registry":
        root = Path(root) if root else DEFAULT_ROOT
        meta = yaml.safe_load((root / "registry.yaml").read_text(encoding="utf-8"))
        sources = yaml.safe_load((root / "sources.yaml").read_text(encoding="utf-8"))
        schema = json.loads((root / "schema" / "component.schema.json").read_text(encoding="utf-8"))
        validator = Draft202012Validator(schema)
        comps, errors = {}, []
        files = sorted((root / "components").glob("*.yaml"))
        for f in files:
            d = yaml.safe_load(f.read_text(encoding="utf-8"))
            for e in validator.iter_errors(d):
                errors.append(f"{f.name}: {'/'.join(map(str, e.path)) or '(root)'}: {e.message}")
            if d.get("id") != f.stem:
                errors.append(f"{f.name}: id '{d.get('id')}' must equal file name")
            for s in cls._sources_used(d):
                if s not in sources:
                    errors.append(f"{f.name}: source '{s}' not defined in sources.yaml")
            if d.get("id") in comps:
                errors.append(f"{f.name}: duplicate id")
            comps[d.get("id")] = Component(d)
        if errors:
            raise RegistryError("Registry validation failed:\n  " + "\n  ".join(errors))
        h = hashlib.sha256()
        for f in [root / "registry.yaml", root / "sources.yaml", root / "schema" / "component.schema.json", *files]:
            h.update(f.relative_to(root).as_posix().encode()); h.update(b"\0"); h.update(f.read_bytes())
        return cls(root, meta, sources, comps, h.hexdigest())

    @staticmethod
    def _sources_used(obj: Any) -> Iterable[str]:
        if isinstance(obj, dict):
            if isinstance(obj.get("source"), str) and not obj["source"].startswith("chemicals-"):
                yield obj["source"]
            for v in obj.values(): yield from Registry._sources_used(v)
        elif isinstance(obj, list):
            for v in obj: yield from Registry._sources_used(v)

    # ---------- lookup ----------
    @property
    def version(self) -> str: return self.meta["version"]

    def get(self, cid: str) -> Component:
        return self.components[cid]

    def resolve(self, label: str) -> Component:
        k = normalise(label)
        if k in self._alias: return self.components[self._alias[k]]
        close = difflib.get_close_matches(k, list(self._alias), n=3, cutoff=0.75)
        raise UnknownComponent(label, sorted({self._alias[c] for c in close}))

    def map_names(self, labels: Iterable[str]) -> dict[str, str | None]:
        """Map simulator labels to registry ids; None where unknown (caller must ask the user)."""
        out = {}
        for lab in labels:
            try: out[lab] = self.resolve(lab).id
            except UnknownComponent: out[lab] = None
        return out

    def stamp(self) -> dict:
        """What a run records about the registry it used."""
        return {"registry": self.meta["name"], "version": self.version, "status": self.meta["status"],
                "fingerprint_sha256": self.fingerprint, "components": len(self.components)}
