---
name: psv-fire-case
description: API 521 / API 520 fire-case relief load and PSV orifice for a vessel - wetted area, heat input (empirical, environment factor), relief load by differential vaporisation, pseudo latent heat (supercritical) or the unwetted-wall equation (gas-filled), API 520 critical / sub-critical area with HEM cross-check, API 526 letter, back-pressure checks; HTML, Excel, PDF and JSON reports. Use when the user asks for a PSV fire case, fire relief load, wetted area, relief valve sizing for fire, or API 526 orifice for a vessel.
---

# psv-fire-case (ps-studies)

Deterministic engine `ps_studies.psv`. The engine computes every number; never estimate areas, heat inputs, relief loads
or orifice areas yourself. Every default applied is listed in the report and tagged "default"; presets are tagged PRESET.

## Setup
- Plugin root = two directories above this file. Engine = `<plugin root>/engine`; run commands from there.
- If imports fail: `pip install -r <plugin root>/requirements.txt` (playwright optional, for PDF).

## Workflow
1. **Collect inputs** (ask only for what is missing; offer defaults and say so):
   - Fluid: `composition` (mole or mass, registry names: C1, C2, nC4, n-Hexane, N2, CO2, H2S, water ...) from the H&MB,
     or a `preset` for screening only (`python -m ps_studies presets`).
   - Vessel: `orientation` horizontal | vertical | sphere, `id_m`, `length_tt_m`, `head`, `level_pct` or `level_m`,
     `mawp_barg`, `elevation_m` (bottom above grade).
   - Operating: `P_barg`, `T_C`.
   - Fire: `drainage` adequate | inadequate; `F` (environment factor) or `insulation: {k_W_mK, thickness_mm, T_process_C}`.
   - Relief: `set_barg` (default MAWP), `overpressure_pct` (21), back pressures, `valve_type`, `Kd`, `rupture_disk`, `k_basis` ideal | real.
   Defaults with sources: `data/psv_defaults.yaml`. Examples: `examples/EXAMPLE-psv-*.yaml`.
2. **Write the spec** next to the user's work; run `python -m ps_studies psv SPEC.yaml --validate` and fix errors.
3. **Run**: `python -m ps_studies psv SPEC.yaml --out OUTDIR --formats json,html,xlsx,pdf` (5-30 s).
4. **Report back** briefly: relief basis, wetted area, Q, relief load (kg/h), latent heat used, required area, API 526
   letter, HEM cross-check, and every QA warning. Deliver the HTML (and Excel / PDF / JSON).
5. **Always state**: preset fluids are not design data; supercritical (pseudo latent heat) results need a dynamic or
   simulator check; built-up back pressure is not computed - the user must confirm it.

## Method (short)
- Wetted area below min(level, 7.6 m above grade); spheres up to max(equator, 7.6 m). Numerical vessel surface.
- Q = 43 200 F A^0.82 W (adequate drainage) or 70 900 F A^0.82 W; insulation F = k (904 - Tf) / (66 570 t).
- Relief at P1 = set + overpressure. Two-phase at P1: differential vaporisation from the bubble point, vapour removed
  each step, W = Q / latent, the step with the largest area governs, latent heat >= 115 kJ/kg. No bubble point at P1
  (supercritical): pseudo latent heat W = Q (d ln v / dh)_P along the isochore. Gas-filled: API 521 unwetted-wall
  equation (Tw 593 C).
- API 520 Part I gas area (critical or sub-critical), Kb / Kc, API 526 letters D-T (multiple T if needed), HEM nozzle
  flux by direct integration as a cross-check.

## Files
- `engine/ps_studies/psv.py`, `common.py`, `report_psv.py`; data `data/psv_defaults.yaml`, `data/fluid_presets.yaml`.
- Tests: `pytest -q tests/test_ps_studies.py`.
