---
name: pool-fire
description: Models a pool fire - pool diameter (spill / burning balance, bund or fixed), burning rate (Babrauskas / Burgess), flame length (Thomas) and tilt (AGA), surface emissive power (Mudan & Croce), thermal radiation vs distance and over time, distances to radiation levels, receptors with dose and lethality - from a rainout result (pool feed), a fluid-file liquid stream or a user liquid, with interactive HTML, Excel and PDF reports. Use when the user asks for a pool fire, bund fire, tank or spill fire, burning rate, flame height or radiation from a liquid pool.
---

# Pool fire

The engine computes every number; never estimate pool sizes, flame lengths, fluxes or distances yourself.

## Paths
- Plugin root = two directories above this file's directory. Engine = `<plugin root>/engine`; run from there. Method: docstring of `engine/ps_conseq/poolfire.py`; defaults `data/poolfire_defaults.yaml`.

## Workflow
1. **Pool feed** - preferred: a rainout result (`<id>_rainout.json`, from the ps-source-term rainout skill) plus its source term; it gives the rained-out rate vs time, pool temperature, composition and pool centre. Otherwise a fluid file liquid stream (default F5 weathered liquid) or a user composition, with a spill rate, a bund area or a fixed diameter.
2. **Inputs** - ask once (one AskUserQuestion card) for what is missing: wind speed / direction (default 5 m/s along the release), bund area if bunded, receptors (name, E, N), radiation levels (default 4.7 / 6.3 / 12.5 / 37.5 kW/m2), reporting distances (default 5 / 10 / 20 / 30 / 50 m), exposure time (20 s).
3. **Write** `runs/<id>/<id>-PF.yaml`:
   ```yaml
   poolfire_id: ST-001-PF
   source_term: out/ST-001/ST-001_source_term.json
   rainout: ro/ST-001-RO/ST-001-RO_rainout.json
   # or: fluid: {file: ../fluids/out/C1/C1_fluid.json, stream: F5}
   pool: {mode: auto, bund_area_m2: 200, spill_rate_kg_s: 5, diameter_m: 10, centre: {E: 0, N: 0}, duration_s: 1800}   # as needed
   wind: {speed_m_s: 5, from_deg: 270}
   receptors: [{name: Pump house, E: 30, N: 10}]
   ```
   Validate: `python -m ps_conseq poolfire <file> --validate`; confirm the inputs with the user.
4. **Run** `python -m ps_conseq poolfire <file> --out <folder> --formats json,html,xlsx` (pdf on request).
5. **Report** per pool: diameter, burning rate and its basis, flame length, tilt, SEP, heat release; distances (downwind / upwind / half-width) to each level; flux, dose and lethality at the reporting distances and receptors; every QA warn and warning verbatim. Deliver HTML and Excel.

## Rules
- The pool is quasi-steady (burning = feed) and has no spreading dynamics; say so for instantaneous spills.
- Mudan & Croce SEP is for smoky hydrocarbon fires; for LNG / methanol / clean-burning fuels ask whether to use a fixed SEP (`model: {sep: fixed, sep_kW_m2: ...}`).
- Point-source values are a cross-check only (invalid close to the flame).
