---
name: depressurisation-check
description: API 521 depressurisation (blowdown) check of a vessel - single-node equilibrium depressurisation through a BDV orifice with fire (API 521 empirical or analytical flux with lumped wall nodes, stress vs allowable) or no fire, BDV orifice sizing for min(6.9 barg, 50 % design) at BDV opening + 15 min, minimum temperatures vs MDMT, optional flare radiation at grade (Chamberlain and API 521 point source, minimum stack height); HTML, Excel, PDF and JSON reports. Use for a quick 15-minute depressuring check, BDV orifice sizing, peak blowdown rate, or flare radiation from a blowdown.
---

# depressurisation-check (ps-studies)

Deterministic engine `ps_studies.depress`. The engine computes every number; never estimate pressures, rates,
temperatures or orifice sizes yourself. Every default applied is listed in the report and tagged "default".

## Setup
- Plugin root = two directories above this file. Engine = `<plugin root>/engine`; run commands from there.
- If imports fail: `pip install -r <plugin root>/requirements.txt`.

## When to use / not use
- Use: API 521 15-minute check, BDV orifice sizing, peak flare load, quick fire / no-fire depressuring, flare radiation.
- Not covered: non-equilibrium (gas / liquid) temperatures, through-wall heating with PFP, segment pipes, two-phase
  outflow through the BDV. Say so if the user needs these.

## Workflow
1. **Collect inputs** (ask only for what is missing):
   - Fluid: `composition` (H&MB) or `preset` (screening only).
   - Vessel: `orientation`, `id_m`, `length_tt_m`, `head`, `level_pct` / `level_m`, `design_pressure_barg`, `mdmt_C`,
     `elevation_m`; for the analytical fire also `wall_thickness_mm`, `corrosion_allowance_mm`, `material`
     (`python -m ps_studies materials` lists grades).
   - Operating: `P_barg`, `T_C`.
   - Fire: `mode` empirical (default; `F`, `drainage`) | analytical (`ruleset` api521 | scandpower | norsok_s001,
     `type` pool | jet_large | jet_small) | none.
   - Blowdown: `orifice_mm` or `size_orifice: true`; `opens_s` (BDV opens on completion of ESD, default 30 s), `Cd`,
     `back_pressure_barg`; optional `psv: {set_barg, area_mm2, Kd}`.
   - Flare (optional): `stack_height_m`, `wind_speed_m_s`, `tip_diameter_m` (else sized for Mach 0.5),
     `grade_limit_kW_m2` (6.31), `thresholds_kW_m2`.
   Defaults with sources: `data/depress_defaults.yaml`. Examples: `examples/EXAMPLE-depress-*.yaml`.
2. **Validate**: `python -m ps_studies depress SPEC.yaml --validate`.
3. **Run**: `python -m ps_studies depress SPEC.yaml --out OUTDIR --formats json,html,xlsx,pdf`
   (5-10 s with a given orifice; 30-60 s with orifice sizing).
4. **Report back**: orifice, P at BDV + 15 min vs target, peak rate, minimum fluid / wall temperature vs MDMT,
   maximum wall temperature and rupture (analytical), flare results, every QA warning. Deliver the HTML and other files.
5. **Always state**: the single-node equilibrium model under-predicts gas cooling and over-predicts liquid cooling
   (MDMT decisions need a non-equilibrium model); the flare tilt relation is flagged unverified; preset fluids are not design data.

## Method (short)
Single node in phase equilibrium (PR, ChemSep kij); (N, U, V) solved for (T, P) by damped Newton; Heun integration
sub-stepped to <= 2 % of the inventory per step, with step rejection when the state solve fails. BDV and PSV pass
vapour only (API 520-type real-gas nozzle). Empirical fire: API 521 Q on the wetted area at the current level, all
heat to the fluid. Analytical fire: incident flux -> fire temperature, lumped global wetted, global unwetted and local
peak wall nodes; von Mises membrane stress vs ATS = UTS(T) k_s k_y. Orifice sizing by bisection, rounded up to the
next mm. Flare: Chamberlain (1987) solid flame and API 521 point source at grade, minimum stack height by bisection.

## Files
- `engine/ps_studies/depress.py`, `flare.py`, `report_depress.py`; shares `ps_blowdown` (EOS, geometry, steels, fire
  loads, valves) and vendored `ps_conseq` (flame, radiation, report writer).
