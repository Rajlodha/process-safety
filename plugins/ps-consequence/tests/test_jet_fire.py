"""ps_conseq jet fire QA (run from plugins/ps-consequence/engine:  python -m pytest ../tests)."""
import json, math, sys, warnings
from pathlib import Path

import numpy as np
import pytest
warnings.filterwarnings("ignore")
ENG = Path(__file__).resolve().parents[1] / "engine"
sys.path.insert(0, str(ENG))
import ps_conseq  # noqa: E402
from ps_core.registry import Registry  # noqa: E402
from ps_conseq import jetfire as jf, radiation as rad  # noqa: E402

REG = Registry.load()
EX = Path(__file__).resolve().parents[1] / "examples"
ENV = {"rho_air": 1.204, "Pw": 1600.0, "u_w": 0.0, "w_hat": np.array([1.0, 0.0, 0.0])}
MODEL = {"wind_length_correction": False, "sep_cap_kW_m2": 400.0, "two_phase_rules": True, "two_phase_threshold": 0.5}


def _methane():
    return jf._fuel(REG, {"methane": 1.0})[1]


def test_flame_length_methane_benchmark():
    """1 kg/s methane at 400 m/s: Chamberlain still-air flame ~15-16 m (hand solution of the Y equation), close to API 521-type 15.6 m."""
    fl = jf.flame({"m": 1.0, "u_j": 400.0, "rho_j": 0.67, "w_liq": 0.0}, _methane(), ENV, MODEL, np.array([1.0, 0, 0]), np.array([0, 0, 1.0]))
    Ca, Cc = 0.024 * (9.80665 * fl["D_s_m"] / 400 ** 2) ** (1 / 3), (2.85 / fl["W_stoich"]) ** (2 / 3)
    assert abs(Ca * fl["Y"] ** (5 / 3) + 0.2 * fl["Y"] ** (2 / 3) - Cc) < 1e-9
    assert 14.5 < fl["L_B_m"] < 17.0 and abs(fl["W_stoich"] - 0.055) < 0.002
    assert math.isclose(fl["W1_m"], math.sqrt(4 * 1.0 / (math.pi * 400 * 0.67)), rel_tol=1e-9)    # still air: W1 = expanded diameter
    assert math.isclose(fl["F_s"], 0.21 * math.exp(-0.00323 * 400) + 0.11, rel_tol=1e-12)
    assert math.isclose(fl["liftoff_m"], 0.2 * fl["L_B_m"], rel_tol=1e-9)                         # K = 0.2 in still air


def test_two_phase_rules_and_threshold():
    fuel = jf._fuel(REG, {"propane": 1.0})[1]
    js = {"m": 10.0, "u_j": 60.0, "rho_j": 8.0, "w_liq": 0.7, "w_liq_stag": 1.0}
    fl = jf.flame(js, fuel, ENV, MODEL, np.array([1.0, 0, 0]), np.array([0, 0, 1.0]))
    assert fl["two_phase_rules"] and math.isclose(fl["m_flame_kg_s"], 9.0) and math.isclose(fl["liftoff_m"], 0.015 * fl["L_B_m"])
    assert math.isclose(fl["F_s"], (0.21 * math.exp(-0.00323 * 60) + 0.11) * math.sqrt(fuel["MW"] / 21), rel_tol=1e-9)
    gas = jf.flame(dict(js, w_liq_stag=0.1), fuel, ENV, MODEL, np.array([1.0, 0, 0]), np.array([0, 0, 1.0]))
    assert not gas["two_phase_rules"] and gas["m_flame_kg_s"] == 10.0


def test_view_factor_vs_analytical_cylinder():
    assert jf._vf_check()["status"] == "pass"


def test_flux_behaviour():
    fl = jf.flame({"m": 2.0, "u_j": 400.0, "rho_j": 0.67, "w_liq": 0.0}, _methane(), ENV, MODEL, np.array([1.0, 0, 0]), np.array([0, 0, 2.0]))
    pts = np.array([[x, 0.0, 1.5] for x in (30, 40, 60, 80, 120)])          # beyond the flame tip (L_B ~ 21 m)
    q = jf.q_at(pts, fl, ENV, "maximum")
    assert np.all(np.diff(q) < 0) and q.max() <= fl["SEP_kW_m2"] + 1e-9
    mid = np.array(fl["base"]) + 0.5 * fl["R_L_m"] * np.array(fl["axis"])
    assert math.isclose(jf.q_at(mid, fl, ENV, "maximum")[0], fl["SEP_kW_m2"])                     # engulfed
    far = jf.q_at([[500.0, 0, 1.5]], fl, ENV, "maximum")[0]
    assert far < 0.05


def test_probits():
    d = (10e3) ** (4 / 3) * 20                       # 10 kW/m2 for 20 s
    L = rad.lethality(d)
    assert math.isclose(L["probit_tno"], -36.38 + 2.56 * math.log(d)) and math.isclose(L["probit_eisenberg"], -14.9 + 2.56 * math.log(d / 1e4))
    assert math.isclose(L["tdu"], 10 ** (4 / 3) * 20, rel_tol=1e-12)


def test_end_to_end_example(tmp_path):
    from ps_conseq.report import write_outputs
    spec = jf.load(EX / "EXAMPLE-jetfire.yaml")
    spec.update(holes_mm=[25], time_series={"max_points": 12}, origin={"lat": 25.0, "lon": 55.0})
    out = jf.evaluate(jf.resolve(spec), REG)
    h = out["holes"][0]
    assert all(q["status"] in ("pass", "info") for q in out["qa"])
    c = h["cases"][0]
    downs = [c["profile"]["down"][f"{t:g}"] for t in sorted(spec.get("thresholds_kW_m2", [1.6, 4.7, 6.3, 12.5, 37.5]))]
    assert all(a >= b for a, b in zip(downs, downs[1:]))                                           # lower level reaches further
    assert len(c["receptors"]) == 2 and c["receptors"][0]["dose_time_varying"]["tdu"] >= 0
    assert out["geo"]["kml"] and out["geo"]["geojson"]["features"]
    a = write_outputs(out, tmp_path / "a", ["json", "html", "xlsx"])
    b = write_outputs(out, tmp_path / "b", ["json", "html"])
    pick = lambda fs, suf: next(p for p in fs if p.name.endswith(suf)).read_bytes()  # noqa: E731
    assert pick(a, "_jetfire.json") == pick(b, "_jetfire.json") and pick(a, ".html") == pick(b, ".html")
