"""Unit tests for the shared ps_blowdown thermodynamics, geometry, fire-load and steel modules.  Run: pytest -q tests"""
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "engine"))
import ps_blowdown  # noqa: E402
from ps_core.registry import Registry  # noqa: E402
from ps_core.fluid import Fluid  # noqa: E402
from ps_blowdown.eos import build  # noqa: E402
from ps_blowdown.flash import flash_TP, flash_PH  # noqa: E402
from ps_blowdown.geometry import Vessel  # noqa: E402
from ps_blowdown.fire import flame_temperature, rulesets, build_fire  # noqa: E402
from ps_blowdown.materials import Library, von_mises_cyl  # noqa: E402

REG = Registry.load()
NG = {"C1": 0.7587, "C2": 0.1006, "C3": 0.0578, "iC4": 0.0052, "nC4": 0.0155, "iC5": 0.0023, "nC5": 0.0024, "nC6": 0.0005, "nC8": 0.0034, "nC10": 0.0035, "water": 0.05}


@pytest.fixture(scope="module")
def ng():
    fl = Fluid(REG, NG); eos, fit = build(fl); return fl, eos, fit


def test_eos_matches_thermo_pr(ng):
    """Phase split and gas density agree with thermo's PR (same kij) - independent implementation check."""
    fl, eos, _ = ng
    for T, P in [(320.5, 38.09e5), (250.0, 10e5), (300.0, 1.5e5)]:
        r = flash_TP(eos, np.array(fl.zs), T, P); st = fl.flash_TP(T, P)
        g = st.phase("gas")
        assert abs(r["beta"]["V"] - g.fraction_mol) < 2e-3
        assert abs(eos.mw(r["y"]) / r["sV"]["v"] / g.rho - 1) < 2e-3
        assert abs(r["h"] - st.H) < 60.0          # J/mol (Cp polynomial fit)


def test_liquid_density_with_translation():
    for name, T, rho in [("n-decane", 298.15, 726.4), ("propane", 250.0, 555.0), ("n-hexane", 298.15, 655.0), ("water", 298.15, 997.0)]:
        fl = Fluid(REG, {name: 1.0}); eos, _ = build(fl)
        s = eos.state(np.array([1.0]), T, 1e5 if name != "propane" else 5e5, "L")
        assert abs(eos.mw(np.array([1.0])) / s["v"] / rho - 1) < 0.03, name


def test_ph_and_pu_flash_roundtrip(ng):
    fl, eos, _ = ng
    z = np.array(fl.zs)
    r0 = flash_TP(eos, z, 280.0, 20e5)
    r = flash_PH(eos, z, 20e5, r0["h"], 300.0)
    assert abs(r["T"] - 280.0) < 0.05
    u0 = r0["h"] - 20e5 * r0["v"]
    r = flash_PH(eos, z, 20e5, u0, 260.0, spec="u")
    assert abs(r["T"] - 280.0) < 0.05


@pytest.mark.parametrize("o,h", [("horizontal", "ellipsoidal_2to1"), ("horizontal", "hemispherical"), ("vertical", "ellipsoidal_2to1"), ("vertical", "flat")])
def test_geometry_closed_form(o, h):
    v = Vessel(o, 1.6, 3.2, h); cf = v.closed_form()
    assert abs(v.V_total / cf["V"] - 1) < 2e-3 and abs(v.A_total / cf["A"] - 1) < 5e-3
    # interface area at mid-level of a horizontal vessel = L*D + head chords
    assert v.A_interface(v.H / 2) > 0


def test_scandpower_flame_temperatures_reproduce_table():
    sig = 5.670374419e-8
    for q, h in [(350, 100), (250, 100), (100, 100), (150, 30), (100, 30)]:
        Tf = flame_temperature(q * 1e3, 1.0, h)
        assert abs(sig * Tf ** 4 + h * (Tf - 293.15) - q * 1e3) < 1.0
    # documented values (Andreasen 2018 / HydDown): 1429.6 K jet peak, 908 K jet background, 1077 K pool background
    assert abs(flame_temperature(350e3, 1.0, 100) - 1429.6) < 1.0   # sigma / T_amb rounding in the published values
    assert abs(flame_temperature(100e3, 1.0, 30) - 1077.2) < 1.0


def test_rulesets_present_and_flagged():
    rs = rulesets()
    assert set(rs) >= {"api521", "scandpower", "norsok_s001"}
    assert rs["api521"].get("default") is True
    assert rs["scandpower"]["status"] == "verified"
    assert rs["api521"]["status"] == "unverified" and rs["norsok_s001"]["status"] == "unverified"
    f = build_fire({"ruleset": "scandpower", "type": "jet_large"}, rs)
    assert f["peak_kW_m2"] == 350 and f["background_kW_m2"] == 100


def test_materials_scandpower_and_en():
    L = Library()
    cs = L.grade("CS_360LT"); assert abs(cs.uts(20) - 545) < 1e-9 and abs(cs.ats(600) - 245 * 0.85) < 1e-6
    sa = L.grade("SA516_70"); assert abs(sa.uts(500) - 485 * 0.78) < 1e-6 and sa.k_s == 1.0
    dx = L.grade("DUPLEX22"); assert dx.uts(700) == pytest.approx(234)
    assert L.grade("SS316").allowable(20, "yield") == pytest.approx(205)
    # von Mises: thin cylinder, no external stress -> sqrt(3)/2 * hoop (plus radial term)
    s = von_mises_cyl(10e5, 1.0, 0.01) / 1e6
    assert 40 < s < 50
