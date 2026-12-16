"""Unit and regression tests for ps_studies (psv-fire-case and depressurisation-check skills).  Run: pytest -q tests"""
import copy
import math
import sys
import warnings
from pathlib import Path

import pytest

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "engine"))
import ps_studies  # noqa: E402,F401
from ps_core.registry import Registry  # noqa: E402
from ps_studies import common as C, psv, depress  # noqa: E402
from ps_studies.__main__ import main  # noqa: E402

REG = Registry.load()
EX = ROOT / "examples"


# ------------------------------------------------------------------ standard formulas
def test_api521_heat_input():
    """API 521 Q = 43 200 F A^0.82 (adequate drainage) / 70 900 F A^0.82 (inadequate), W with A in m2."""
    assert C.api521_Q_W(1.0, 100.0, "adequate") == pytest.approx(43200 * 100 ** 0.82, rel=1e-9)
    assert C.api521_Q_W(0.5, 100.0, "inadequate") == pytest.approx(0.5 * 70900 * 100 ** 0.82, rel=1e-9)


def test_api520_coefficient():
    """API 520 Part I SI coefficient C: 0.0270 at k = 1.40 (published table value)."""
    assert C.api520_C(1.4) == pytest.approx(0.02703, abs=5e-5)
    assert C.api520_C(1.1) < C.api520_C(1.4)


def test_api526_letters():
    assert C.api526_select(60.0)["letter"] == "D"
    assert C.api526_select(71.5)["letter"] == "E"
    assert C.api526_select(286.0)["letter"] == "G"
    big = C.api526_select(2.5 * 26 * 645.16)
    assert (big["letter"], big["n"]) == ("T", 3)


def test_environment_factor():
    """API 521: bare vessel F = 1 (tagged default); insulation F = k (904 - Tf) / (66 570 t)."""
    applied = []
    assert C.environment_factor({}, applied)[0] == 1.0 and applied[0]["field"] == "fire.F"
    F, _ = C.environment_factor({"insulation": {"k_W_mK": 0.05, "thickness_mm": 50, "T_process_C": 100.0}}, [])
    assert F == pytest.approx(0.05 * 804 / (66570 * 0.05), rel=1e-9)


def test_wetted_area_height_limit():
    """Horizontal 2.5 m x 8 m drum, 50 % level, 1 m above grade: the whole liquid region is below 7.6 m."""
    geo = C.vessel({"orientation": "horizontal", "id_m": 2.5, "length_tt_m": 8.0, "head": "ellipsoidal_2to1"})
    a = C.wetted_area(geo, 1.25, 1.0, 7.6)
    assert a == pytest.approx(geo.A_wet(1.25), rel=1e-9)
    assert C.wetted_area(geo, 2.5, 6.6, 7.6) == pytest.approx(geo.A_wet(1.0), rel=1e-9)


# ------------------------------------------------------------------ PSV fire case regressions
@pytest.fixture(scope="module")
def psv_ko():
    return psv.evaluate(psv.resolve(C.load(EX / "EXAMPLE-psv-gas-KO-drum.yaml")), REG)


def test_psv_gas_filled(psv_ko):
    s = psv_ko["summary"]
    assert s["basis"] == "gas_filled_unwetted"
    assert s["W_kg_h"] == pytest.approx(3725, rel=0.02)
    assert s["orifice"]["letter"] == "F"
    assert not [q for q in psv_ko["qa"] if q["status"] == "fail"]


def test_psv_ngl_drum():
    out = psv.evaluate(psv.resolve(C.load(EX / "EXAMPLE-psv-NGL-drum.yaml")), REG)
    s = out["summary"]
    assert s["basis"] == "differential_vaporisation"
    assert s["A_wetted_m2"] == pytest.approx(20.04, rel=0.01)          # changelog v0.1.0: 20.04 m2
    assert s["Q_MW"] == pytest.approx(0.505, rel=0.01)                 # changelog: 0.505 MW
    assert s["orifice"]["letter"] == "G"                               # changelog: G
    assert s["latent_kJ_kg"] >= 115.0


def test_psv_set_pressure_default():
    r = psv.resolve(C.load(EX / "EXAMPLE-psv-gas-KO-drum.yaml"))
    assert r["spec"]["relief"]["set_barg"] == 30
    assert any(d["field"] == "relief.set_barg" for d in r["defaults_applied"])


# ------------------------------------------------------------------ depressurisation regressions
def test_depress_jet_fire():
    out = depress.evaluate(depress.resolve(C.load(EX / "EXAMPLE-depress-V101-jetfire.yaml")), REG)
    s = out["summary"]
    assert s["P_at_target_barg"] == pytest.approx(9.94, abs=0.3)      # changelog v0.1.0: 10.1 barg, fail
    assert s["acceptance_overall"] == "fail"
    assert s["rupture"] is None
    assert 800 < s["max_T_wall_C"] < 950
    qa = {q["check"]: q for q in out["qa"]}
    assert qa["State solver"]["status"] == "pass"
    assert qa["Mass balance (released vs inventory change)"]["status"] == "pass"


def test_depress_fixed_orifice_empirical():
    spec = C.load(EX / "EXAMPLE-depress-V101-empirical.yaml")
    spec = copy.deepcopy(spec)
    spec["blowdown"].pop("size_orifice", None); spec["blowdown"]["orifice_mm"] = 37
    spec.pop("flare", None)
    out = depress.evaluate(depress.resolve(spec), REG)
    s = out["summary"]
    assert s["P_at_target_barg"] == pytest.approx(6.63, abs=0.15)
    assert s["peak_rate_kg_s"] == pytest.approx(13.5, rel=0.05)
    assert {q["check"]: q["status"] for q in out["qa"]}["State solver"] == "pass"


# ------------------------------------------------------------------ CLI
def test_cli_validate_and_invalid(tmp_path, capsys):
    assert main(["psv", str(EX / "EXAMPLE-psv-V101.yaml"), "--validate"]) == 0
    bad = tmp_path / "bad.yaml"
    bad.write_text("study_id: X\nfluid: {preset: lean_natural_gas}\nvessel: {orientation: horizontal}\noperating: {P_barg: 10, T_C: 20}\n")
    assert main(["psv", str(bad), "--validate"]) == 2
    assert main(["depress", str(EX / "EXAMPLE-depress-V101-jetfire.yaml"), "--validate"]) == 0
