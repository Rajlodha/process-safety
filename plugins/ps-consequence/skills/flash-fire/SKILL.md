---
name: flash-fire
description: Screening dispersion of a flammable release and flash fire - momentum jet near field plus Gaussian plume (Pasquill A-F, Briggs rural / urban), distances to fractions of the LFL (default LFL and 1/2 LFL; 0.6 and 0.2 LFL on request), flammable-cloud footprint, flammable mass for VCE, flash-fire envelope with fatality inside, cloud extent over time - from a ps-source-term result (and rainout), with interactive HTML, Excel and PDF reports. Use when the user asks for gas dispersion, distance to LFL, flammable cloud size, flash fire, cloud mass for explosion or a hazardous-area extent from a leak.
---

# Flash fire (with screening dispersion)

The engine computes every number; never estimate concentrations, distances or masses yourself.

## Paths
- Engine = `<plugin root>/engine`. Method: docstring of `engine/ps_conseq/dispersion.py`; defaults `data/dispersion_defaults.yaml`.

## Workflow
1. **Source term** required (`<case_id>_source_term.json`); pass the rainout file when the jet carries liquid (only the airborne part disperses).
2. **Inputs** - ask once: weather (stability class and wind speed; default D 5 m/s - offer F 2 m/s as the second case), wind direction (default along the release), surface (rural / urban), LFL fractions (default 1 and 0.5; the user may add 0.6, 0.2), evaluation height (default release height), flash-fire envelope (default LFL), receptors.
3. **Write** `runs/<id>/<id>-FF.yaml`:
   ```yaml
   dispersion_id: ST-001-FF-D5
   source_term: out/ST-001/ST-001_source_term.json
   rainout: ro/ST-001-RO/ST-001-RO_rainout.json      # optional
   weather: {stability: D, wind_speed_m_s: 5, surface: rural}
   lfl_fractions: [1.0, 0.6, 0.5, 0.2]
   receptors: [{name: Control room, E: 60, N: 15}]
   ```
   Validate with `python -m ps_conseq dispersion <file> --validate`; confirm inputs.
4. **Run** `python -m ps_conseq dispersion <file> --out <folder> --formats json,html,xlsx`.
5. **Report** per hole: distance to each LFL fraction, max half-width, footprint area, flammable mass, flash-fire envelope and receptors inside it, and every warning verbatim (dense gas, cold jet, short release). Hand-over: the dispersion JSON feeds the vce-overpressure skill (flammable mass).

## Rules
- The model is passive (neutral density). Always pass on the dense-gas and cold-jet warnings: heavier-than-air or cold two-phase clouds need a dense-gas model for design.
- Steady plume: for short releases the extent is over-estimated (flagged).
