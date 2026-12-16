---
name: jet-fire
description: Models a jet fire from a ps-source-term result - flame length, lift-off, shape and surface emissive power (Chamberlain solid-flame model, Cook rules for liquid-dominated two-phase jets, API 521 point-source comparison), thermal radiation vs distance and over time, distances to radiation levels, flux at named receptors with dose and lethality, plan-view contours exportable as GeoJSON / KML - with interactive HTML, Excel and PDF reports. Use when the user asks for a jet fire, flame length, thermal radiation or heat flux from a leak, distances to kW/m2 levels, radiation at a building or receptor, or fire escalation / impingement distances.
---

# Jet fire

The engine computes every number; never estimate flame lengths, fluxes, distances or lethality yourself.

## Paths

- Plugin root = two directories above this file's directory. Engine = `<plugin root>/engine`; run commands from there.
- If imports fail: `pip install -r <plugin root>/requirements.txt`.
- Method details: `references/method.md` - read only when the user asks how something is calculated, or to explain a QA item.

## Workflow

1. **Source term** - the jet fire needs a `<case_id>_source_term.json` from the ps-source-term plugin (source-term skill). If the user has none, run that skill first. If the jet carries liquid, offer the rainout skill first and pass its `<id>_rainout.json` (it reduces the burning mass for liquid-dominated jets).

2. **Inputs** - ask once (one AskUserQuestion card, up to 4 questions) for what is missing; everything else takes `data/jetfire_defaults.yaml` (tagged default):
   - wind speed (default 5 m/s) and direction (default: blowing along the jet);
   - radiation levels of interest (default 1.6 / 4.7 / 6.3 / 12.5 / 37.5 kW/m2) and up to 5 reporting distances (default 10 / 20 / 30 / 50 / 100 m);
   - receptors (name, E, N, optional height) - e.g. control room, muster point, escape route - and the release point E / N and jet bearing if the source term has none;
   - optional: exposure time for dose (default 20 s, ignition at 0 s), receptor height (1.5 m) and orientation (maximum), origin latitude / longitude for KML / map overlay.

3. **Write the jet fire file** - `runs/<case_id>/<case_id>-JF.yaml`:
   ```yaml
   jetfire_id: ST-001-JF
   title: Jet fire, 25 mm gas leak, export header
   source_term: out/ST-001/ST-001_source_term.json        # relative to this file
   rainout: ro/ST-001-RO/ST-001-RO_rainout.json           # optional
   location: {E: 120, N: 45, bearing_deg: 90}             # release point (m) and jet bearing (deg from North)
   origin: {lat: 25.2048, lon: 55.2708}                   # optional: local (0,0) for GeoJSON / KML in WGS84
   wind: {speed_m_s: 5, from_deg: 270}
   thresholds_kW_m2: [4.7, 6.3, 12.5, 37.5]
   distances_m: [10, 25, 50, 75, 100]
   receptors:
     - {name: Control room, E: 180, N: 60, z: 1.5}
   exposure: {t_exposure_s: 20}
   ```
   Validate: `python -m ps_conseq jetfire <file> --validate`; show the inputs (field, value, user/default) and ask the user to confirm.

4. **Run** - `python -m ps_conseq jetfire <file> --out <run folder>/jf --formats json,html,xlsx` (add `pdf` on request). Typical 20-90 s (time series for every hole).

5. **Report back** - from `<jetfire_id>_jetfire.json`, per hole at t = 0 (and the representative-rate case): flame length, lift-off, SEP, heat release; the API 521 point-source flame length and distances beside Chamberlain (`api521` in each case); distances downstream to each radiation level; flux at the reporting distances and at each receptor with dose and lethality (TNO and Eisenberg). Then every QA item that is not `pass`, the flame-length cross-check line, and every warning verbatim (e.g. flame reaching grade). Deliver the HTML report, the Excel workbook and, when an origin was given, the KML for Google Earth / maps (GeoJSON otherwise, in local coordinates).

## Rules

- Never change the source-term or rainout files; the jet fire records their results fingerprints and refuses a rainout file made for another source term.
- Pass on warnings about ground interaction (flame half-width larger than the release height, vertical-down jets): the model ignores the flame below grade and does not model impingement.
- Two-phase (Cook) rules apply only to liquid-dominated releases (orifice liquid mass fraction >= 0.5 by default); say which holes used them.
- Radiation is for an unobstructed view (no shielding, no ground reflection); lethality probits are for unprotected people outdoors.
