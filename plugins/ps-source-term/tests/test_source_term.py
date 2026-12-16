"""ps_source benchmarks and QA (run from plugins/ps-source-term/engine:  python -m pytest ../tests)."""
import json, math, subprocess, sys, warnings
from pathlib import Path

import pytest
warnings.filterwarnings("ignore")
ENG = Path(__file__).resolve().parents[1] / "engine"
sys.path.insert(0, str(ENG))
import ps_source  # noqa: E402
from ps_core.registry import Registry  # noqa: E402
from ps_core.fluid import Fluid, P_ATM  # noqa: E402
from ps_source.path import Isentrope  # noqa: E402
from ps_source import discharge as d, blowdown as bd  # noqa: E402
from ps_source.case import resolve, CaseError, input_table  # noqa: E402

REG = Registry.load()
R = 8.314462618


@pytest.fixture(scope="module")
def n2():
    return Isentrope(Fluid(REG, {"N2": 1}), 300.0, 20e5)


def test_gas_flux_matches_ideal_gas(n2):
    fl = d.mass_flux(n2, 20e5, "gas")
    assert fl["choked"] and math.isclose(fl["G"], d.ideal_gas_flux(n2, 20e5), rel_tol=5e-3)
    assert 0.50 < fl["P_throat"] / 20e5 < 0.55          # critical ratio ~0.528 for k = 1.4


def test_tabulated_flux_equals_direct(n2):
    for P in (18e5, 9e5, 3e5, 1.5e5):
        assert math.isclose(n2.hem_flux(P)[0], n2._hem_direct(P)[0], rel_tol=1e-4)


def test_blowdown_matches_analytical_ideal_gas(n2):
    r = bd.simulate(n2, 1.0, 0.010, {"gas": 1, "two_phase": 1, "liquid": 1}, 0.0, None,
                    {"P_barg": 2.0, "rate_kg_s": 0.0, "t_max_s": 3600})
    k, M, T0, A = 1.4, 0.0280134, 300.0, math.pi / 4 * 0.01 ** 2
    C = k * A * (2 / (k + 1)) ** ((k + 1) / (2 * (k - 1))) * math.sqrt(k * R * T0 / M)
    s = r["series"]
    for tt in (20.0, 60.0):
        i = min(range(len(s["t_s"])), key=lambda j: abs(s["t_s"][j] - tt))
        x = (1 + (k - 1) / (2 * k) * C * s["t_s"][i]) ** (2 * k / (1 - k))
        assert math.isclose(s["P_Pa"][i], x * 20e5, rel_tol=0.015)
    assert abs(r["m0_kg"] - r["mass_released_hole_kg"] - r["inventory_end_kg"]) < 1e-9 * r["m0_kg"]


def test_liquid_bernoulli():
    p = Isentrope(Fluid(REG, {"Water": 1}), 298.15, 11e5)
    assert d.regime(p, 11e5) == "liquid"
    fl = d.mass_flux(p, 11e5, "liquid")
    assert math.isclose(fl["G"], math.sqrt(2 * p.rho_at(11e5) * (11e5 - P_ATM)), rel_tol=1e-12)
    fh = d.mass_flux(p, 11e5, "liquid", head_m=5.0)
    assert fh["G"] > fl["G"]


def test_two_phase_hem_vs_omega():
    f = Fluid(REG, {"Propane": 1})
    Tb, _, _ = f.bubble_point_T(8e5)
    p = Isentrope(f, Tb - 0.05, 8e5)
    hem, om = d.mass_flux(p, 8e5, "two-phase")["G"], d.omega_flux(p, 8e5)["G"]
    assert abs(hem - om) / om < 0.10


def test_bdv_increases_depressurisation(n2):
    end = {"P_barg": 2.0, "rate_kg_s": 0.0, "t_max_s": 3600}
    a = bd.simulate(n2, 1.0, 0.010, {"gas": .85, "two_phase": .85, "liquid": .61}, 5.0, None, end)
    b = bd.simulate(n2, 1.0, 0.010, {"gas": .85, "two_phase": .85, "liquid": .61}, 5.0, {"orifice_mm": 15, "delay_after_esd_s": 0}, end)
    assert b["duration_s"] < a["duration_s"] and b["mass_released_bdv_kg"] > 0


def test_window_average():
    s = {"t_s": [0, 10, 20], "rate_kg_s": [10, 10, 0]}
    assert math.isclose(bd.window_average(s, 0, 20), 7.5)


BASE = {"case_id": "T-1", "fluid": {"composition": {"C1": 90, "C2": 10}}, "conditions": {"P_barg": 20, "T_C": 20},
        "inventory": {"volume_m3": 2}}


def test_case_defaults_tagged():
    r = resolve(BASE, REG)
    tags = {row["field"]: row["tag"] for row in input_table(r)}
    assert tags["Hole sizes (mm)"] == "default" and tags["Pressure (barg)"] == "user"
    assert r["resolved"]["release"]["hole_mm"] == [5, 25, 100]


@pytest.mark.parametrize("bad,msg", [
    ({"fluid": {"composition": {"C1": 90, "Unobtainium": 10}}}, "Unknown component"),
    ({"release": {"hole_mm": [200], "pipe_id_mm": 150}}, "larger than pipe_id_mm"),
    ({"inventory": {}}, "volume_m3"),
    ({"conditions": {"P_barg": -1, "T_C": 20}}, "Schema"),
])
def test_case_rejections(bad, msg):
    c = json.loads(json.dumps(BASE)); c.update(bad)
    with pytest.raises(CaseError) as e:
        resolve(c, REG)
    assert msg in str(e.value)


def test_cli_end_to_end_deterministic(tmp_path):
    case = tmp_path / "c.yaml"
    import yaml
    case.write_text(yaml.safe_dump(dict(BASE, release={"hole_mm": [25]})))
    outs = []
    for k in range(2):
        o = tmp_path / f"o{k}"
        subprocess.run([sys.executable, "-m", "ps_source", "run", str(case), "--out", str(o), "--formats", "json,html,xlsx",
                        "--no-envelope"], cwd=ENG, check=True, capture_output=True)
        outs.append(o)
    a = (outs[0] / "T-1" / "T-1_source_term.json").read_bytes()
    b = (outs[1] / "T-1" / "T-1_source_term.json").read_bytes()
    assert a == b                                    # byte-identical results for identical input
    assert (outs[0] / "T-1" / "T-1_report.html").read_bytes() == (outs[1] / "T-1" / "T-1_report.html").read_bytes()
    res = json.loads(a)
    assert res["schema"] == "source_term" and all(q["status"] != "fail" for q in res["qa"])


def _fill_fluids(ws, col, stream, comp, P=None, T=None, basis="mole", desc=None):
    from ps_source.excel_io import R_STREAM, R_DESC, R_BASIS, R_P, R_T, R_C0, R_TOTAL
    ws.cell(R_STREAM, col, stream); ws.cell(R_BASIS, col, basis)
    if desc: ws.cell(R_DESC, col, desc)
    if P is not None: ws.cell(R_P, col, P)
    if T is not None: ws.cell(R_T, col, T)
    rows = {ws.cell(r, 1).value: r for r in range(R_C0, R_TOTAL)}
    free = [r for r in range(R_C0, R_TOTAL) if ws.cell(r, 1).value is None]
    for k, v in comp.items():
        r = rows.get(k)
        if r is None:
            r = free.pop(0); ws.cell(r, 1, k); rows[k] = r
        ws.cell(r, col, v)


def test_excel_template_round_trip(tmp_path):
    from ps_source.excel_io import write_template, read_template, CASE_COLS
    from openpyxl import load_workbook
    x = tmp_path / "t.xlsx"; write_template(x, REG)
    wb = load_workbook(x)
    assert wb.sheetnames[:2] == ["Fluids", "Cases"] and wb["Lists"].sheet_state == "hidden"
    _fill_fluids(wb["Fluids"], 3, 101, {"Methane": 95, "CO2": 5}, P=30, T=15, desc="Feed")
    _fill_fluids(wb["Fluids"], 4, "S-2", {"Methane": 0.9, "Ethane": 0.1}, P=50, T=20)
    ws = wb["Cases"]
    assert [k for k, _, _ in CASE_COLS][:5] == ["case_id", "title", "stream", "P_barg", "T_C"]
    for r, row in ((3, ["X-1", "t", 101, None, None, 4, "25", None, "pipe", "horizontal", 1, 30, 10, 30, "at 0; 0-600"]),
                   (4, ["X-2", "t", "S-2", 40, None, 4, "10", None, None, None, None, 30, None, None, "at 0"]),
                   (5, ["X-3", "t", "preset:lean_natural_gas", 70, 30, 4, "10", None, None, None, None, 30, None, None, "0-20"])):
        for j, v in enumerate(row, 1):
            ws.cell(r, j, v)
    wb.save(x)
    y = tmp_path / "c.yaml"
    assert read_template(x, y, REG) == 3
    from ps_source.case import load_cases
    cs = load_cases(y)
    r = resolve(cs[0], REG)["resolved"]
    assert r["conditions"] == {"P_barg": 30.0, "T_C": 15.0}                       # from stream
    assert r["fluid"]["composition"] == {"Methane": 95.0, "CO2": 5.0} and "stream 101" in r["fluid"]["source"]
    assert r["release"]["hole_mm"] == [25.0]
    assert r["isolation"]["bdv"] == {"orifice_mm": 10.0, "delay_after_esd_s": 30.0}
    assert r["options"]["representative"] == [{"at_s": 0.0}, {"from_s": 0.0, "to_s": 600.0}]
    r2 = resolve(cs[1], REG)["resolved"]
    assert r2["conditions"] == {"P_barg": 40.0, "T_C": 20.0} and r2["fluid"]["source"].endswith("T from stream")
    assert cs[2]["fluid"] == {"preset": "lean_natural_gas"}


def test_excel_errors_reported_together(tmp_path):
    from ps_source.excel_io import write_template, read_template
    from openpyxl import load_workbook
    x = tmp_path / "t.xlsx"; write_template(x, REG)
    wb = load_workbook(x)
    _fill_fluids(wb["Fluids"], 3, 1, {"Methane": 90, "C7+": 10}, P=30, T=15)
    _fill_fluids(wb["Fluids"], 4, 2, {"Methane": 90, "Ethane": 5}, P=30, T=15)
    ws = wb["Cases"]
    for r, sid in ((3, 1), (4, 2), (5, 9)):
        ws.cell(r, 1, f"C{r}"); ws.cell(r, 3, sid); ws.cell(r, 6, 1)
    wb.save(x)
    with pytest.raises(ValueError) as e:
        read_template(x, tmp_path / "c.yaml", REG)
    msg = str(e.value)
    assert "C7+" in msg and "pseudo-components" in msg and "sum to 95" in msg and "'9' is not on the Fluids sheet" in msg


def test_mixture_check():
    from ps_source.mixture_check import check, parse
    from ps_source.case import PRESETS
    assert parse("C1 82, C2=5.5; H2S: 4.5\n4 CO2") == [("C1", 82.0), ("C2", 5.5), ("H2S", 4.5), ("CO2", 4.0)]
    ok = check(REG, "C1 82, C2 5.5, CO2 2.5, H2S 4.5, N2 5.3")
    assert ok["status"] == "ok" and ok["notes"] and ok["summary"]["default_probit"].startswith("Hydrogen sulfide")
    assert math.isclose(sum(r["normalised_pct"] for r in ok["rows"]), 100.0, rel_tol=1e-12)
    assert check(REG, "C1 0.95, CO2 0.05")["status"] == "ok"                       # fractions
    assert check(REG, "C1 85, C2 6, CO2 4")["status"] == "error"                   # sum 95
    assert check(REG, "C1 50, Methane 50")["status"] == "error"                    # duplicate
    u = check(REG, "C1 90, Hydrogen sulphid 10")
    assert u["status"] == "needs_input" and u["unknown"][0]["suggestions"] == ["Hydrogen sulfide"]
    assert check(REG, "preset:sour_natural_gas_4.5pct_H2S", presets=PRESETS)["status"] == "ok"


def test_rate_stop_waits_for_bdv(n2):
    end = {"P_barg": 0.5, "rate_kg_s": 0.05, "t_max_s": 3600}
    r = bd.simulate(n2, 5.0, 0.002, CD, 30.0, {"orifice_mm": 20, "delay_after_esd_s": 120}, end)
    assert r["duration_s"] > r["t_bdv_s"] and r["mass_released_bdv_kg"] > 0
    assert r["stop_reason"].startswith(("pressure", "leak + BDV"))
    r0 = bd.simulate(n2, 5.0, 0.002, CD, 30.0, None, end)
    assert r0["stop_reason"].startswith("hole rate below")


END = {"P_barg": 0.5, "rate_kg_s": 0.0, "t_max_s": 3600}
CD = {"gas": .85, "two_phase": .85, "liquid": .61}


def test_bdv_opens_after_esd_and_depletion_steepens(n2):
    r = bd.simulate(n2, 1.0, 0.010, CD, 30.0, {"orifice_mm": 10, "delay_after_esd_s": 30}, END)
    s = r["series"]; tb = r["t_bdv_s"]
    assert tb == 60.0
    i = [k for k, t in enumerate(s["t_s"]) if t == tb]
    assert len(i) == 2 and s["bdv_rate_kg_s"][i[0]] == 0 and s["bdv_rate_kg_s"][i[1]] > 0     # step at opening
    assert all(b == 0 for t, b in zip(s["t_s"], s["bdv_rate_kg_s"]) if t < tb)                  # never before
    slope = lambda a, b: (bd._value_at(s["t_s"], s["inventory_kg"], b) - bd._value_at(s["t_s"], s["inventory_kg"], a)) / (b - a)
    before, after = -slope(tb - 2, tb), -slope(tb, tb + 2)
    assert after > 1.6 * before                       # equal orifices: depletion rate roughly doubles
    assert all(abs(a) < 1e-9 for a in [slope(0, 30)])  # fed period: inventory constant
    # cumulative bookkeeping: m0 = remaining + released after isolation
    k = len(s["t_s"]) - 1
    fed = s["released_atm_kg"][[j for j, t in enumerate(s["t_s"]) if t == 30.0][0]]
    assert abs(r["m0_kg"] - s["inventory_kg"][k] - (s["released_atm_kg"][k] - fed) - s["released_flare_kg"][k]) < 1e-9 * r["m0_kg"]


def test_bdv_at_esd_completion(n2):
    r = bd.simulate(n2, 1.0, 0.010, CD, 30.0, {"orifice_mm": 10, "delay_after_esd_s": 0}, END)
    s = r["series"]; i = [k for k, t in enumerate(s["t_s"]) if t == 30.0]
    assert len(i) == 2 and s["bdv_rate_kg_s"][i[0]] == 0 and s["bdv_rate_kg_s"][i[1]] > 0


def test_output_every_10_s(n2):
    r = bd.simulate(n2, 1.0, 0.010, CD, 30.0, {"orifice_mm": 10, "delay_after_esd_s": 25}, END)
    rs = bd.resample(r["series"], 10.0, [e["t_s"] for e in r["events"]])
    grid = [t for t in rs["t_s"] if t not in (55.0, rs["t_s"][-1])]
    assert all(abs(t / 10 - round(t / 10)) < 1e-9 for t in grid)
    assert rs["t_s"].count(55.0) == 2                 # BDV opening at 55 s: before/after rows
    assert all(b - a <= 10 + 1e-9 for a, b in zip(rs["t_s"], rs["t_s"][1:]))


def test_representative_forms():
    s = {"t_s": [0, 30, 30, 60], "rate_kg_s": [10, 10, 10, 4]}
    assert bd.rate_at(s, 0) == 10 and math.isclose(bd.rate_at(s, 45), 7.0)
    assert math.isclose(bd.window_average(s, 0, 60), (300 + 0.5 * (10 + 4) * 30) / 60)
    assert bd.window_average(s, 60, 120) == 0.0
    from ps_source.case import parse_representative
    assert parse_representative("at 0; 0-600; seg 0,30,120,600") == [
        {"at_s": 0.0}, {"from_s": 0.0, "to_s": 600.0}, {"segments_s": [0.0, 30.0, 120.0, 600.0]}]


@pytest.mark.parametrize("iso,msg", [
    ({"esd_s": 30, "bdv": {"orifice_mm": 10, "open_s": 20}}, "delay_after_esd_s"),
    ({"esd_s": None, "bdv": {"orifice_mm": 10}}, "needs ESD"),
])
def test_bdv_rules(iso, msg):
    c = json.loads(json.dumps(BASE)); c["isolation"] = iso
    with pytest.raises(CaseError) as e:
        resolve(c, REG)
    assert msg in str(e.value)


def test_run_reports_representative_and_slope_qa(tmp_path):
    import yaml
    case = tmp_path / "c.yaml"
    case.write_text(yaml.safe_dump(dict(BASE, release={"hole_mm": [10]}, isolation={"esd_s": 30, "bdv": {"orifice_mm": 10, "delay_after_esd_s": 30}},
                                        options={"representative": [{"at_s": 0}, {"from_s": 0, "to_s": 600}, {"segments_s": [0, 30, 120]}]})))
    o = tmp_path / "o"
    subprocess.run([sys.executable, "-m", "ps_source", "run", str(case), "--out", str(o), "--formats", "json", "--no-envelope"],
                   cwd=ENG, check=True, capture_output=True)
    res = json.loads((o / "T-1" / "T-1_source_term.json").read_text())
    h = res["holes"][0]
    assert [r["label"] for r in h["representative_rates"]] == ["Rate at t = 0 s", "Average 0-600 s", "Segment 1: 0-30 s", "Segment 2: 30-120 s"]
    assert math.isclose(h["representative_rates"][0]["rate_kg_s"], h["initial"]["rate_kg_s"])
    qa = [q for q in res["qa"] if "BDV opening" in q["check"]]
    assert qa and qa[0]["status"] == "pass"
    assert {"released_atm_kg", "released_flare_kg"} <= set(h["series"])


def test_preset_and_example_guard(tmp_path):
    ex = Path(__file__).resolve().parents[1] / "examples" / "EXAMPLE-sour-gas.yaml"
    from ps_source.case import load_cases
    r = resolve(load_cases(ex)[0], REG)
    tags = {row["field"]: row["tag"] for row in input_table(r)}
    assert tags["Composition (mole)"].startswith("PRESET") and tags["Pressure (barg)"] == "EXAMPLE"
    assert r["resolved"]["fluid"]["composition"]["H2S"] == 4.5
    p = subprocess.run([sys.executable, "-m", "ps_source", "run", str(ex), "--out", str(tmp_path), "--formats", "json"],
                       cwd=ENG, capture_output=True, text=True)
    assert p.returncode == 3 and "blocked" in p.stdout
    with pytest.raises(CaseError):
        resolve(dict(BASE, fluid={"preset": "no_such_fluid"}), REG)


# ---------------- fluid skill (v0.5) ----------------
@pytest.fixture(scope="module")
def sour_fluid(tmp_path_factory):
    from ps_source import fluid_def as fd
    from ps_source.fluid_report import write_fluid_outputs
    spec = {"fluid_id": "T-SOUR", "basis": "mole", "conditions": {"P_barg": 70, "T_C": 30},
            "composition": {"N2": 0.8, "CO2": 3.0, "H2S": 4.5, "H2O": 1.5, "C1": 74, "C2": 6, "C3": 3.5, "iC4": 0.8, "nC4": 1.4,
                            "iC5": 0.7, "nC5": 0.8, "n-Hexane": 1.0, "n-Heptane": 1.2, "n-Octane": 0.8},
            "extra_flashes": [{"label": "Sep", "P_barg": 20, "T_C": 40}], "options": {"envelope": False}}
    out = fd.evaluate(fd.resolve(spec, REG), REG, envelope=False)
    d = tmp_path_factory.mktemp("fluid")
    files = write_fluid_outputs(out, d, ["json", "html", "xlsx"])
    return out, files


def test_fluid_streams_and_balances(sour_fluid):
    out, _ = sour_fluid
    ids = [s["id"] for s in out["streams"]]
    assert ids[:7] == ["F0", "F1", "F2", "F3", "F4", "F5", "F6"] and any(i.startswith("X1-") for i in ids)
    assert all(q["status"] in ("pass", "info") for q in out["qa"])
    by = {s["id"]: s for s in out["streams"]}
    for grp in (("F1", "F2", "F3"), ("F4", "F5", "F6")):
        assert math.isclose(sum(by[i]["fraction_mol_of_feed"] for i in grp), 1.0, rel_tol=1e-9)
        assert math.isclose(sum(by[i]["fraction_mass_of_feed"] for i in grp), 1.0, rel_tol=1e-6)
    for s in out["streams"]:
        assert math.isclose(sum(s["composition_mol"].values()), 1.0, rel_tol=1e-9)
    assert by["F0"]["dew_point_K"] and by["F0"]["wet_dew_point_K"] and by["F0"]["saturation_basis"].startswith("hydrocarbon")
    assert by["F5"]["T_K"] == by["F4"]["T_K"] and by["F5"]["hazards"]["burning_rate_kg_m2s"] > 0
    assert by["F1"]["hazards"]["probit"]["governing_component"] == "hydrogen-sulfide"
    assert "probit" not in by["F3"]["hazards"] and by["F3"]["hazards"]["tox_note"]
    assert any("freeze" in n for n in by["F6"]["notes"])


def test_fluid_deterministic_outputs(sour_fluid, tmp_path):
    from ps_source.fluid_report import write_fluid_outputs
    out, files = sour_fluid
    again = write_fluid_outputs(out, tmp_path, ["json", "html"])
    a = {p.suffix: p.read_bytes() for p in files if p.suffix in (".json", ".html")}
    b = {p.suffix: p.read_bytes() for p in again}
    assert a == b


def test_fluid_rejects_bad_composition():
    from ps_source import fluid_def as fd
    with pytest.raises(fd.FluidError):
        fd.resolve({"fluid_id": "X", "conditions": {"P_barg": 10, "T_C": 20}, "composition": {"C1": 80, "C7+": 20}}, REG)
    with pytest.raises(fd.FluidError):
        fd.resolve({"fluid_id": "X", "conditions": {"P_barg": 10, "T_C": 20}, "composition": {"C1": 80, "C2": 5}}, REG)


def test_case_from_fluid_file(sour_fluid, tmp_path):
    from ps_source.case import load_cases
    _, files = sour_fluid
    fj = next(p for p in files if p.name.endswith("_fluid.json"))
    y = tmp_path / "c.yaml"
    y.write_text(f"case_id: FF-1\nfluid: {{file: {fj}, stream: F1}}\ninventory: {{volume_m3: 10}}\n"
                 "options: {representative: [{at_s: 0}]}\n", encoding="utf-8")
    r = resolve(load_cases(y)[0], REG)
    c = r["resolved"]
    assert c["conditions"] == {"P_barg": 70.0, "T_C": 30.0}
    assert c["fluid"]["fluid_ref"]["stream"] == "F1" and c["fluid"]["fluid_ref"]["results_sha256"]
    assert math.isclose(sum(c["fluid"]["composition"].values()), 100.0, rel_tol=1e-9)
    assert any("draft" in w for w in r["warnings"])
    y.write_text(f"case_id: FF-2\nfluid: {{file: {fj}, stream: F3}}\ninventory: {{volume_m3: 10}}\n", encoding="utf-8")
    with pytest.raises(CaseError):
        resolve(load_cases(y)[0], REG)


def test_liquid_full_inventory_does_not_stall():
    """Isolated liquid-full inventory: pressure collapses after ESD and the run stops (no stall at a constant rate)."""
    path = Isentrope(Fluid(REG, {"n-Heptane": 1}), 303.15, 6.01325e5)
    r = bd.simulate(path, 5.0, 0.005, CD, 60.0, None, {"P_barg": 0.5, "rate_kg_s": 0.1, "t_max_s": 1800})
    assert r["stop_reason"].startswith(("pressure", "hole rate")) and r["duration_s"] < 120
    s = r["series"]
    assert s["P_Pa"][-1] <= 1.6e5 and r["mass_released_hole_kg"] > 0


# ---------------- rainout skill (v0.6) ----------------
def test_droplet_size_regimes():
    from ps_source.rainout import droplet_size
    meth = {"droplet_size": "jip", "We_crit": 12.5, "flow_length_mm": 10.0}
    liq = {"rho": 600.0, "sigma": 0.012, "mu": 1.5e-4, "cpL": 2500.0, "hv": 4.0e5, "rhoV": 2.4}
    sub = droplet_size(meth, 0.01, dict(liq, dT_sh=-10.0), 40.0, 40.0, 0.012, 1.2)
    assert sub["regime"].startswith("mechanical") and sub["SMD_m"] <= sub["SMD_rayleigh_m"] + 1e-12
    hot = droplet_size(meth, 0.01, dict(liq, dT_sh=60.0), 40.0, 60.0, 0.012, 1.2)
    assert hot["regime"].startswith("fully flashing") and 10e-6 <= hot["SMD_m"] <= 80e-6
    mid_dT = 0.5 * (hot["dT_A_K"] + hot["dT_B_K"])
    mid = droplet_size(meth, 0.01, dict(liq, dT_sh=mid_dT), 40.0, 60.0, 0.012, 1.2)
    assert mid["regime"].startswith("transition") and hot["SMD_m"] <= mid["SMD_m"] <= sub["SMD_m"]
    usr = droplet_size(dict(meth, droplet_size="user", smd_um=250), 0.01, dict(liq, dT_sh=60.0), 40.0, 60.0, 0.012, 1.2)
    assert math.isclose(usr["SMD_m"], 250e-6)


def test_lognormal_bins_mass_weights():
    from ps_source.rainout import lognormal_bins
    D, w = lognormal_bins(100e-6, 1.4, 15)
    assert math.isclose(w.sum(), 1.0) and D[0] < 100e-6 < D[-1] and abs(D[7] - 100e-6) < 1e-12


def test_single_droplet_fates():
    import numpy as np
    from ps_source.rainout import LiquidTables, droplet
    f = Fluid(REG, {"n-Heptane": 1})
    tab = LiquidTables(f)
    amb = {"T": 293.15, "P": 101325.0, "RH": 0.7}
    big = droplet(tab, 2e-3, np.array([1.0]), 293.15, 30.0, 0.0, 1.0, amb, 600.0)
    small = droplet(tab, 20e-6, np.array([1.0]), 293.15, 30.0, 0.0, 1.0, amb, 600.0)
    assert big["fate"] == "rains out" and big["rain_frac"] > 0.9 and big["x_impact"] > 0
    assert small["rain_frac"] == 0.0
    # propane droplet at its boiling point cannot rain out of a 1 m release in 20 C air
    p = LiquidTables(Fluid(REG, {"Propane": 1}))
    pr = droplet(p, 100e-6, np.array([1.0]), 231.0, 50.0, 0.0, 1.0, amb, 600.0)
    assert pr["rain_frac"] == 0.0


def test_rainout_end_to_end(tmp_path):
    from ps_source import rainout as ro
    from ps_source.run import run_case
    from ps_source.report import write_outputs
    from ps_source.rainout_report import write_rainout_outputs
    case = {"case_id": "RO-T", "status": "confirmed", "fluid": {"composition": {"n-Heptane": 100}},
            "conditions": {"P_barg": 5, "T_C": 30}, "inventory": {"volume_m3": 2},
            "release": {"hole_mm": [10], "location": "pipe", "orientation": "horizontal", "elevation_m": 1.0},
            "isolation": {"esd_s": 30}, "options": {"representative": [{"at_s": 0}], "end_t_max_s": 300}}
    r = resolve(case, REG)
    res = run_case(r, REG, envelope=False); res["input_table"] = input_table(r)
    files = write_outputs(res, tmp_path / "st", ["json"])
    spec = {"rainout_id": "RO-T-RO", "source_term": str(files[0]), "method": {"n_bins": 7}}
    out = ro.evaluate(ro.resolve(spec), REG)
    h = out["holes"][0]
    assert all(q["status"] in ("pass", "info") for q in out["qa"])
    assert h["t0"]["rainout_fraction"] > 0.5 and h["t0"]["pool_T_K"] < 303.2          # subcooled heptane mostly rains out
    assert h["totals"]["mass_rained_out_kg"] <= h["totals"]["mass_released_kg"] * (1 + 1e-6)
    assert math.isclose(h["totals"]["mass_rained_out_kg"] + h["totals"]["mass_airborne_kg"], h["totals"]["mass_released_kg"], rel_tol=1e-9)
    imp = ro.evaluate(ro.resolve(dict(spec, impingement=True)), REG)["holes"][0]
    assert math.isclose(imp["t0"]["rainout_fraction"], imp["t0"]["jet_liquid_mass_fraction"])
    a = write_rainout_outputs(out, tmp_path / "a", ["json", "html", "xlsx"])
    b = write_rainout_outputs(out, tmp_path / "b", ["json", "html"])
    assert a[0].read_bytes() == b[0].read_bytes() and a[1].read_bytes() == b[1].read_bytes()
