"""ps_conseq QA for pool fire, dispersion / flash fire, VCE and BLEVE (run from engine/:  python -m pytest ../tests)."""
import json, math, sys, warnings
from pathlib import Path

import numpy as np
import pytest
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "engine"))
import ps_conseq  # noqa: E402
from ps_core.registry import Registry  # noqa: E402
from ps_conseq import poolfire as pf, dispersion as ds, vce, bleve  # noqa: E402
from ps_conseq.common import write_generic  # noqa: E402

REG = Registry.load()
EX = Path(__file__).resolve().parents[1] / "examples"
ST = str(EX / "EXAMPLE_lean_gas_source_term.json")


def test_pool_flame_correlations():
    env = {"rho_air": 1.2, "Pw": 1600.0, "u_w": 0.0}
    model = {"sep": "mudan-croce", "E_max_kW_m2": 140, "E_s_kW_m2": 20, "s_per_m": 0.12}
    fl = pf.pool_flame(5.0, None, None, "auto", 0.1, 3.0, 44e6, env, model, [0, 0], np.array([1.0, 0, 0]))
    D = math.sqrt(4 * 5.0 / (math.pi * 0.1))
    assert math.isclose(fl["D_m"], D) and math.isclose(fl["L_m"], 42 * D * (0.1 / (1.2 * math.sqrt(9.80665 * D))) ** 0.61)
    assert math.isclose(fl["SEP_kW_m2"], 140 * math.exp(-0.12 * D) + 20 * (1 - math.exp(-0.12 * D))) and fl["tilt_deg"] == 0
    b = pf.pool_flame(50.0, None, 50.0, "auto", 0.1, 3.0, 44e6, dict(env, u_w=5.0), model, [0, 0], np.array([1.0, 0, 0]))
    assert math.isclose(b["D_m"], math.sqrt(4 * 50 / math.pi)) and b["tilt_deg"] > 0          # bund-limited, tilted


def test_poolfire_end_to_end(tmp_path):
    spec = {"poolfire_id": "T-PF", "fluid": {"composition": {"n-Heptane": 100}}, "pool": {"mode": "bund", "bund_area_m2": 50, "duration_s": 300},
            "receptors": [{"name": "R1", "E": 20, "N": 0}], "time_series": {"max_points": 5}}
    out = pf.evaluate(pf.resolve(spec, REG), REG)
    p = out["pools"][0]
    downs = [p["profile"]["down"][f"{t:g}"] for t in sorted(out["inputs"]["thresholds_kW_m2"])]
    assert all(a >= b for a, b in zip(downs, downs[1:])) and 0.05 < p["flame"]["burning_rate_kg_m2s"] < 0.12
    files = write_generic(out, tmp_path, ["json", "html", "xlsx"], "T-PF_poolfire")
    assert len(files) == 3


def test_briggs_and_jet_reach():
    sy, sz = ds.briggs([100.0], "D", "rural")
    assert math.isclose(sy[0], 0.08 * 100 / math.sqrt(1.01)) and math.isclose(sz[0], 0.06 * 100 / math.sqrt(1.15))
    env = {"T": 293.15, "P": 101325.0, "rho_air": 1.204}
    cl = ds.Cloud(5.0, 0.1, 500.0, 1.0, 1.0, 0.016, env, {"stability": "D", "wind_speed_m_s": 5.0, "surface": "rural"})
    Y_lfl = 0.044 * 16 / (0.044 * 16 + 0.956 * 28.96)
    x_expected = ds.K_C * cl.k / Y_lfl
    assert x_expected < cl.x_t and abs(cl.reach(0.044, 1.0) - x_expected) / x_expected < 0.02     # LFL reached inside the jet region


def test_dispersion_end_to_end(tmp_path):
    spec = {"dispersion_id": "T-FF", "source_term": ST, "holes_mm": [25], "lfl_fractions": [1.0, 0.6, 0.5, 0.2], "time_series": {"max_points": 4}}
    out = ds.evaluate(ds.resolve(spec, REG), REG)
    h = out["holes"][0]; d = h["distance_downwind_m"]
    assert d["1"] < d["0.6"] < d["0.5"] < d["0.2"] and h["flammable_mass_kg"] > 0
    assert write_generic(out, tmp_path, ["json", "html"], "T-FF_dispersion")


def test_kinney_graham_and_curves():
    p, td = vce.kinney_graham([10.0])
    assert abs(p[0] * 101.325 - 9.98) < 0.3 and 2 < td[0] < 5
    assert math.isclose(float(vce.me_curve(5, [0.3])[0]), 0.2) and float(vce.me_curve(5, [3.0])[0]) < 0.05
    assert vce.CURVES["bst"]["flame_mach"]["3D"]["low"]["low"] < vce.CURVES["bst"]["flame_mach"]["2D"]["high"]["high"]


def test_vce_end_to_end(tmp_path):
    spec = {"vce_id": "T-VCE", "fuel": {"composition": {"Methane": 90, "Ethane": 10}}, "flammable_mass_kg": 100.0,
            "regions": [{"name": "A", "E": 0, "N": 0, "volume_m3": 1000, "confinement": "2D", "congestion": "high"}],
            "receptors": [{"name": "B", "E": 100, "N": 0}]}
    out = vce.evaluate(vce.resolve(spec, REG), REG)
    assert set(out["methods"]) == {"me", "bst", "tnt"} and out["meta"]["curve_data_status"] == "approximate"
    assert any("APPROXIMATE" in w for w in out["warnings"])
    for m in out["methods"].values():
        P = m["curves"][0]["P_kPa"]; assert all(a >= b - 1e-9 for a, b in zip(P, P[1:]))
    assert write_generic(out, tmp_path, ["json", "html"], "T-VCE_vce")


def test_bleve_propane():
    spec = {"bleve_id": "T-B", "vessel": {"composition": {"Propane": 100}, "P_barg": 15.0, "T_C": 45, "volume_m3": 20, "fill_fraction": 0.8}}
    out = bleve.evaluate(bleve.resolve(spec, REG), REG)
    M = out["contents"]["total_kg"]; fb = out["fireball"]
    assert math.isclose(fb["diameter_m"], 5.8 * M ** (1 / 3)) and math.isclose(fb["duration_s"], 0.45 * M ** (1 / 3))
    assert 0.3 < out["contents"]["flash_fraction_1atm"] < 0.6 and out["blast"]["expansion_energy_MJ"] > 0
    assert out["fireball"]["distance_to_lethality_m"]["50% (TNO)"] < out["fireball"]["distance_to_lethality_m"]["1% (TNO)"]
