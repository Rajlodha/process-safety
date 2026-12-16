"""Mixture property engine.

Design
------
* Phase equilibrium and gas-phase properties: Peng-Robinson EOS (thermo), binary interaction
  parameters from the ChemSep PR databank (missing pairs = 0, reported in `stamp()`).
* Liquid density, viscosity, thermal conductivity, surface tension: dedicated correlations
  (thermo correlation packages), NOT the cubic EOS. PR liquid densities are typically 5-15 % low
  (water ~15 %), and EOS transport values are not valid for liquids.
* Up to three phases: gas + hydrocarbon liquid + free water (FlashVLN).
* Bubble/dew points: full VLN flash first; if that fails with free water present, the point is
  computed on a water-free basis and the water saturation temperature is reported separately.
* Every derived quantity used downstream carries the method that produced it.

All units SI unless the key says otherwise (T in K, P in Pa absolute).
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from functools import lru_cache

from chemicals import combustion_stoichiometry, search_chemical
from chemicals.elements import simple_formula_parser
from thermo import CEOSGas, CEOSLiquid, ChemicalConstantsPackage, FlashVL, FlashVLN, PRMIX
from thermo.interaction_parameters import IPDB

from .registry import Component, Registry

R = 8.314462618
P_ATM = 101325.0
O2_IN_AIR = 0.20946
WATER = "water"


@lru_cache(maxsize=64)
def _package(cas: tuple[str, ...]):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        consts, corr = ChemicalConstantsPackage.from_IDs(list(cas))
    kij = IPDB.get_ip_asymmetric_matrix("ChemSep PR", consts.CASs, "kij")
    eos = dict(Tcs=consts.Tcs, Pcs=consts.Pcs, omegas=consts.omegas, kijs=kij)
    gas = CEOSGas(PRMIX, eos, HeatCapacityGases=corr.HeatCapacityGases)
    liq = CEOSLiquid(PRMIX, eos, HeatCapacityGases=corr.HeatCapacityGases)
    vln = FlashVLN(consts, corr, liquids=[liq, liq], gas=gas)
    vl = FlashVL(consts, corr, liquid=liq, gas=gas)
    n = len(cas)
    pairs = n * (n - 1) // 2
    have = sum(1 for i in range(n) for j in range(i + 1, n) if kij[i][j] != 0 or kij[j][i] != 0)
    return consts, corr, vln, vl, (have, pairs)


@dataclass
class PhaseProps:
    kind: str                 # 'gas' | 'liquid' | 'water'
    fraction_mol: float
    zs: dict[str, float]
    MW: float                 # g/mol
    rho: float                # kg/m3 (gas: EOS; liquid: correlation)
    rho_eos: float            # kg/m3 from EOS (for reference)
    Cp: float                 # J/kg/K
    Cv: float | None
    gamma_real: float | None  # Cp/Cv (real fluid)
    isentropic_exponent: float | None
    speed_of_sound: float | None
    Z: float | None
    mu: float | None          # Pa.s (correlation)
    k: float | None           # W/m/K (correlation)
    sigma: float | None = None  # N/m (liquids)


@dataclass
class State:
    T: float
    P: float
    VF: float
    H: float                  # J/mol, mixture
    S: float                  # J/mol/K, mixture
    phases: list[PhaseProps] = field(default_factory=list)
    method: str = "PR-VLN flash"
    notes: list[str] = field(default_factory=list)

    def phase(self, kind: str) -> PhaseProps | None:
        return next((p for p in self.phases if p.kind == kind), None)


class TwoPhasePure(Exception):
    """Specified-entropy/enthalpy state of a pure component lies inside its two-phase dome."""


class Fluid:
    """A mixture of registry components with mole fractions."""

    def __init__(self, registry: Registry, composition: dict[str, float], basis: str = "mole"):
        if not composition:
            raise ValueError("Empty composition")
        comps = [registry.resolve(k) for k in composition]
        ids = [c.id for c in comps]
        if len(set(ids)) != len(ids):
            raise ValueError("Composition lists the same component twice (after alias resolution)")
        vals = list(composition.values())
        if any(v < 0 for v in vals) or sum(vals) <= 0:
            raise ValueError("Fractions must be non-negative and sum to > 0")
        if basis == "mass":
            moles = [v / c.mw for v, c in zip(vals, comps)]
        elif basis == "mole":
            moles = vals
        else:
            raise ValueError("basis must be 'mole' or 'mass'")
        tot = sum(moles)
        self.registry = registry
        self.comps: list[Component] = comps
        self.ids = ids
        self.zs = [m / tot for m in moles]
        self.normalised_from = sum(vals)
        self.cas = tuple(c.data["thermo_key"] for c in comps)
        self.consts, self.corr, self.vln, self.vl, self.kij_coverage = _package(self.cas)
        self.MW = sum(z * c.mw for z, c in zip(self.zs, comps))

    # ---------------- bookkeeping ----------------
    @property
    def composition(self) -> dict[str, float]:
        return dict(zip(self.ids, self.zs))

    @property
    def ws(self) -> list[float]:
        m = [z * c.mw for z, c in zip(self.zs, self.comps)]
        t = sum(m)
        return [x / t for x in m]

    def stamp(self) -> dict:
        have, pairs = self.kij_coverage
        return {"components": self.composition, "MW_g_mol": self.MW, "eos": "Peng-Robinson (thermo PRMIX)",
                "kij_source": "ChemSep PR", "kij_pairs_with_data": f"{have}/{pairs}",
                "liquid_props": "correlations (density, viscosity, conductivity, surface tension)",
                "registry": self.registry.stamp()}

    # ---------------- flashes ----------------
    def _wrap(self, r, notes=None, method="PR-VLN flash") -> State:
        st = State(T=r.T, P=r.P, VF=r.VF, H=r.H(), S=r.S(), method=method, notes=list(notes or []))
        iw = self.ids.index(WATER) if WATER in self.ids else None
        if r.gas is not None:
            st.phases.append(self._phase_props(r.gas, "gas", r.VF, r.T, r.P))
        # betas_liquids are fractions of the total liquid; convert to fractions of the whole stream
        for L, beta in zip(r.liquids, r.betas_liquids):
            kind = "water" if (iw is not None and L.zs[iw] > 0.5) else "liquid"
            st.phases.append(self._phase_props(L, kind, (1.0 - r.VF) * beta, r.T, r.P))
        return st

    def _phase_props(self, ph, kind, beta, T, P) -> PhaseProps:
        zs = list(ph.zs)
        mw = sum(z * c.mw for z, c in zip(zs, self.comps))
        ws = [z * c.mw / mw for z, c in zip(zs, self.comps)]
        corr = self.corr
        def safe(fn):
            try:
                v = fn()
                return None if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))) else v
            except Exception:
                return None
        Cp = ph.Cp_mass()
        if kind == "gas":
            rho = ph.rho_mass()
            mu = safe(lambda: corr.ViscosityGasMixture(T, P, zs, ws))
            k = safe(lambda: corr.ThermalConductivityGasMixture(T, P, zs, ws))
            Cv = safe(lambda: ph.Cv_mass()); g = safe(lambda: ph.Cp_Cv_ratio())
            iso = safe(lambda: ph.isentropic_exponent()); a = safe(lambda: ph.speed_of_sound_mass()); Z = safe(lambda: ph.Z())
            sigma = None
        else:
            Vm = safe(lambda: corr.VolumeLiquidMixture(T, P, zs, ws))
            rho = (mw / 1000.0) / Vm if Vm else ph.rho_mass()
            # Transport mixing rules are applied to the components that exist as liquids at T
            # (z > 1e-4 and T < 0.98 Tc); dissolved supercritical gases otherwise corrupt the rules.
            keep = [i for i, z in enumerate(zs) if z > 1e-4 and T < 0.98 * self.consts.Tcs[i]] or list(range(len(zs)))
            zk = [zs[i] if i in keep else 0.0 for i in range(len(zs))]; tz = sum(zk); zk = [z / tz for z in zk]
            wk = [z * c.mw for z, c in zip(zk, self.comps)]; tw = sum(wk); wk = [w / tw for w in wk]
            mu = safe(lambda: corr.ViscosityLiquidMixture(T, P, zk, wk))
            k = safe(lambda: corr.ThermalConductivityLiquidMixture(T, P, zk, wk))
            sigma = safe(lambda: corr.SurfaceTensionMixture(T, P, zk, wk))
            Cv = g = iso = a = Z = None
        return PhaseProps(kind, beta, dict(zip(self.ids, zs)), mw, rho, ph.rho_mass(), Cp, Cv, g, iso, a, Z, mu, k, sigma)

    def flash_TP(self, T: float, P: float) -> State:
        return self._wrap(self.vln.flash(T=T, P=P, zs=self.zs))

    # ---- robust specified-entropy / specified-enthalpy flashes ----
    def _tp(self, T, P):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return self.vln.flash(T=T, P=P, zs=self.zs)

    def _spec_flash(self, P: float, spec: str, val: float, T_hint: float):
        """PS or PH flash, then re-flashed at (T, P) so phases are labelled by stability analysis
        (the specified-entropy solver can label a supercritical gas as liquid). Falls back to
        bisection on T with TP flashes. Raises TwoPhasePure for a pure component inside its dome."""
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = self.vln.flash(P=P, zs=self.zs, **{spec: val})
            return self._tp(r.T, P)
        except Exception:
            pass
        g = (lambda T: self._tp(T, P).S()) if spec == "S" else (lambda T: self._tp(T, P).H())
        lo, hi = max(20.0, 0.3 * T_hint), T_hint + 50.0
        k = 0
        while g(hi) < val and k < 40: hi *= 1.25; k += 1
        while g(lo) > val and lo > 20.0 and k < 80: lo = max(20.0, lo * 0.8); k += 1
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if g(mid) > val: hi = mid
            else: lo = mid
            if hi - lo < 1e-6: break
        r = self._tp(0.5 * (lo + hi), P)
        tol = 1e-4 * max(1.0, abs(val))
        if abs((r.S() if spec == "S" else r.H()) - val) > max(tol, 0.05):
            raise TwoPhasePure(f"{spec}-flash at P={P:.0f} Pa lies inside a pure-component two-phase dome")
        return r

    def flash_PS(self, P: float, S: float, T_hint: float = 300.0):
        return self._spec_flash(P, "S", S, T_hint)

    def flash_PH(self, P: float, H: float, T_hint: float = 300.0):
        return self._spec_flash(P, "H", H, T_hint)

    def mix_density_and_wliq(self, st: "State") -> tuple[float, float]:
        """Bulk density (gas EOS, liquids by correlation) and liquid mass fraction of a State."""
        inv, wl = 0.0, 0.0
        for ph in st.phases:
            w = ph.fraction_mol * ph.MW / self.MW
            inv += w / ph.rho
            if ph.kind != "gas": wl += w
        return 1.0 / inv, wl

    def isentropic_expand(self, T0: float, P0: float, P1: float = P_ATM) -> State:
        """Isentropic expansion from stagnation (T0, P0) to P1 - used for atmospheric expansion states."""
        s0 = self._tp(T0, P0).S()
        return self._wrap(self.flash_PS(P1, s0, T0), method="PR-VLN PS flash (isentropic)")

    def isenthalpic_flash(self, T0: float, P0: float, P1: float = P_ATM) -> State:
        """Adiabatic (isenthalpic) flash from (T0, P0) to P1 - flash fraction of a liquid release."""
        h0 = self._tp(T0, P0).H()
        return self._wrap(self.flash_PH(P1, h0, T0), method="PR-VLN PH flash (isenthalpic)")

    # ---------------- saturation points ----------------
    def _sat(self, P: float, VF: float) -> tuple[float, str, list[str]]:
        try:
            return self.vln.flash(P=P, VF=VF, zs=self.zs).T, "PR-VLN", []
        except Exception:
            pass
        if WATER in self.ids:
            iw = self.ids.index(WATER)
            dry = [0.0 if i == iw else z for i, z in enumerate(self.zs)]
            s = sum(dry)
            if s <= 0:
                raise ValueError("Mixture is all water")
            dry = [d / s for d in dry]
            T = self.vl.flash(P=P, VF=VF, zs=dry).T
            Tw = self.vln.flash(P=P, VF=VF, zs=[1.0 if i == iw else 0.0 for i in range(len(self.ids))]).T
            return T, "PR-VL on water-free basis", [f"Free water present: hydrocarbon {'bubble' if VF == 0 else 'dew'} point "
                                                     f"computed water-free; water saturation temperature at this pressure = {Tw:.2f} K"]
        T = self.vl.flash(P=P, VF=VF, zs=self.zs).T
        return T, "PR-VL", ["Three-phase solver did not converge; two-phase VL used"]

    def bubble_point_T(self, P: float = P_ATM) -> tuple[float, str, list[str]]:
        return self._sat(P, 0.0)

    def dew_point_T(self, P: float) -> tuple[float, str, list[str]]:
        return self._sat(P, 1.0)

    def weathered_liquid(self, T0: float, P0: float, P1: float = P_ATM) -> dict:
        """Liquid that remains after an adiabatic flash from (T0, P0) to P1 - the basis for pool fire /
        pool evaporation. A two-phase result is, by definition, at its bubble point at P1, so the pool
        temperature equals the weathered liquid's bubble point. Free water is reported separately."""
        st = self.isenthalpic_flash(T0, P0, P1)
        liq, wat = st.phase("liquid"), st.phase("water")
        if liq is None:
            return {"pool_forms": False, "flash_vapour_fraction": st.VF, "T_pool": st.T, "state": st,
                    "notes": ["No hydrocarbon liquid after flash: no pool (all vapour or water only)"]}
        notes = []
        if st.VF > 1e-9:
            T_bub, method = st.T, "flash temperature (residual liquid at its bubble point)"
        else:
            sub = Fluid(self.registry, {k: v for k, v in liq.zs.items() if v > 0})
            T_bub, method, n2 = sub.bubble_point_T(P1)
            notes += ["Subcooled at P1: no flash; liquid pool at release temperature"] + n2
        return {"pool_forms": True, "flash_vapour_fraction": st.VF, "T_pool": st.T, "T_bubble_weathered": T_bub,
                "bubble_method": method, "liquid": liq, "water": wat, "state": st, "notes": notes}

    # ---------------- pure-component helpers ----------------
    def hvap_at_Tb(self, i: int) -> float:
        """Enthalpy of vaporisation at the normal boiling point, J/kg (correlation package)."""
        Tb = self.consts.Tbs[i]
        hv = self.corr.EnthalpyVaporizations[i](Tb)
        if not hv or hv <= 0:
            raise ValueError(f"No valid Hvap at Tb for {self.ids[i]}")
        return hv / (self.comps[i].mw / 1000.0)

    def cp_liquid(self, i: int, T: float) -> float | None:
        """Liquid heat capacity, J/kg/K."""
        try:
            v = self.corr.HeatCapacityLiquids[i].T_dependent_property(T)
            return None if v is None else v / (self.comps[i].mw / 1000.0)
        except Exception:
            return None

    # ---------------- combustion ----------------
    def combustion(self) -> dict:
        """LHV, stoichiometric air and products for the mixture as released (inerts dilute)."""
        o2, lhv_kj, notes = 0.0, 0.0, []
        prods: dict[str, float] = {}
        for z, w, c in zip(self.zs, self.ws, self.comps):
            if not c.flags["flammable"]:
                continue
            st = combustion_stoichiometry(simple_formula_parser(c.data["formula"]))
            o2 += z * -st.get("O2", 0.0)
            for k, v in st.items():
                if k != "O2" and v > 0:
                    prods[k] = prods.get(k, 0.0) + z * v
            if c.lhv_MJ_kg is None:
                notes.append(f"{c.id}: no LHV in registry, contributes 0")
            else:
                lhv_kj += w * c.lhv_MJ_kg * 1000.0
        if o2 <= 0:
            return {"combustible": False, "notes": ["No combustible components"]}
        air_per_mol = o2 / O2_IN_AIR
        return {"combustible": True,
                "LHV_MJ_kg_mixture": lhv_kj / 1000.0,
                "O2_mol_per_mol": o2,
                "air_mol_per_mol": air_per_mol,
                "air_kg_per_kg": air_per_mol * 28.9647 / self.MW,
                "stoich_conc_vol_pct": 100.0 / (1.0 + air_per_mol),
                "products_mol_per_mol": prods, "notes": notes,
                "method": "Element balance (chemicals.combustion_stoichiometry); S -> SO2, N -> N2"}

    # ---------------- pool fire burning rate ----------------
    def burning_rate(self, liquid_zs: dict[str, float] | None = None, T_amb: float = 298.15) -> dict:
        """Large-pool mass burning rate (kg/m2/s).

        Uses tabulated Babrauskas m_inf from the registry when every combustible liquid component has one
        (mass-weighted); otherwise Burgess, Strasser & Grumer: m_inf = 1e-3 dHc / dH*, with
        dH* = dHvap(Tb) + integral Cp,l dT (T_amb -> Tb) for Tb > T_amb, else dHvap(Tb)
        (dHc, dH* in kJ/kg). Mixture: mass-weighted dHc and dH* over the liquid composition (water excluded).
        """
        zs = liquid_zs or self.composition
        items = [(self.ids.index(k), v) for k, v in zs.items() if k != WATER and v > 0]
        tot_m = sum(v * self.comps[i].mw for i, v in items)
        tab = [self.comps[i].data.get("fire", {}).get("pool", {}).get("m_inf_kg_m2s") for i, _ in items]
        if items and all(t is not None for t in tab):
            m = sum(v * self.comps[i].mw / tot_m * t for (i, v), t in zip(items, tab))
            return {"m_inf_kg_m2s": m, "method": "Babrauskas tabulated (registry), mass-weighted", "notes": []}
        dhc = dhs = 0.0
        notes = ["Burgess correlation used (no complete tabulated Babrauskas data)"]
        for i, v in items:
            w = v * self.comps[i].mw / tot_m
            c = self.comps[i]
            Tb = self.consts.Tbs[i]
            hv = self.hvap_at_Tb(i) / 1000.0
            sens = 0.0
            if Tb > T_amb:
                n = 20
                dT = (Tb - T_amb) / n
                cps = [self.cp_liquid(i, T_amb + (k + 0.5) * dT) for k in range(n)]
                if any(x is None for x in cps):
                    notes.append(f"{c.id}: liquid Cp unavailable, sensible heat omitted")
                else:
                    sens = sum(cps) * dT / 1000.0
            dhs += w * (hv + sens)
            dhc += w * ((c.lhv_MJ_kg or 0.0) * 1000.0)
        if dhs <= 0:
            raise ValueError("No combustible liquid components")
        if len(items) > 1:
            notes.append("Multicomponent liquid: mass-weighted dHc and dH* (boiling range not resolved)")
        return {"m_inf_kg_m2s": 1e-3 * dhc / dhs, "dHc_kJ_kg": dhc, "dH_star_kJ_kg": dhs,
                "method": "Burgess, Strasser & Grumer (1961)", "notes": notes}
