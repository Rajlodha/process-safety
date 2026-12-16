---
name: rainout
description: Splits a two-phase or liquid release into airborne and rained-out parts over time - initial droplet size (JIP superheat-regime correlation), droplet trajectory and multicomponent evaporation, rainout fraction, rained-out mass, pool feed temperature, composition and pool centre - from a source-term result, with bounding cases and interactive HTML, Excel and PDF reports. Use when the user asks about rainout, liquid dropout, aerosol or droplet behaviour, airborne versus pool fraction, pool feed or pool input for a release, or after a source-term run whose jet contains liquid.
---

# Rainout

The engine computes every number; never estimate rainout fractions, droplet sizes or pool feed yourself.

## Paths

- Plugin root = two directories above this file's directory. Engine = `<plugin root>/engine`; run commands from there.
- If imports fail: `pip install -r <plugin root>/requirements.txt`.
- Method details: `<plugin root>/skills/source-term/references/method-spec.md` (section Rainout) - read only when the user asks how it is calculated or about a QA flag.

## Workflow

1. **Source term** - rainout needs a `<case_id>_source_term.json` from the source-term skill. If the user has none, run the source-term skill first. If the jet has no liquid at any time (all `expanded.liquid_mass_fraction` = 0), say rainout is zero and stop.

2. **Inputs** - ask once (AskUserQuestion, one card) for what is missing; everything else takes `data/rainout_defaults.yaml` (tagged default):
   - ambient temperature (default 20 C) and relative humidity (default 70 %);
   - whether the jet impinges on equipment or the ground (default: only vertical-down releases) - impinging jets rain out all jet liquid;
   - optional: flow path length through the hole (wall thickness, default 10 mm), droplet-size method (`jip` default; `weber` or a fixed `user` SMD for sensitivity), extra evaluation times.
   Release height and direction come from the source term (`release.elevation_m`, `orientation`).

3. **Write the rainout file** - `runs/<case_id>/<case_id>-RO.yaml`:
   ```yaml
   rainout_id: ST-001-RO
   title: Rainout, 25 mm condensate leak
   source_term: out/ST-001/ST-001_source_term.json   # relative to this file
   ambient: {T_C: 20, RH_pct: 70}
   impingement: false
   method: {droplet_size: jip, flow_length_mm: 10}      # optional
   holes_mm: [25]                                      # optional subset
   times_s: [120, 600]                                 # optional extra evaluation times
   ```
   Validate: `python -m ps_source rainout <file> --validate` and show the inputs (field, value, user/default) for confirmation.

4. **Run** - `python -m ps_source rainout <file> --out <run folder>/ro --formats json,html,xlsx` (add `pdf` on request). Typical 5-40 s.

5. **Report back** - from `<rainout_id>_rainout.json`, one table per hole: jet liquid fraction, SMD and break-up regime, superheat, rainout at t = 0 (of the release and of the jet liquid), the bounds (none / all jet liquid) and the Lautkaski value where given, rained-out and airborne mass, pool temperature and pool centre. Then every QA item that is not `pass` and every warning, verbatim. State in one line: droplets in still ambient air, no jet entrainment - evaporation tends to be over-estimated, so for design use consider the "all jet liquid" bound where the QA flags a large spread. Deliver the HTML report and the Excel workbook.

6. **Hand-over** - the rainout file gives, per hole and vs time, the rained-out rate (pool feed, with temperature and composition at t = 0) and the airborne rate: pool fire / pool evaporation use the rained-out part, dispersion uses the airborne part plus pool evaporation, jet fire uses the total release.

## Rules

- Never change the source-term file; rainout reads it and records its results fingerprint.
- Report the method spread honestly: when the droplet model and the Lautkaski correlation differ by more than 0.10 of the release, say rainout is uncertain and show both and the bounds.
- Free water in the jet is treated as part of the droplets; ice / hydrates below 0 C are not modelled - pass on the warning.
- Scope: no wind, no jet entrainment, no impingement geometry (impingement is all-or-nothing), no pool spreading (that is the pool skill's job).
