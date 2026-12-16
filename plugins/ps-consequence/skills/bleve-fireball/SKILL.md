---
name: bleve-fireball
description: BLEVE and fireball consequences for a pressurised liquefied-gas vessel - fireball diameter, duration, height and SEP (CCPS correlations, Roberts radiated fraction), radiation and dose / lethality vs distance, burst overpressure from the isentropic expansion energy (TNT equivalence, Kinney & Graham) and fragment-range screening - with interactive HTML, Excel and PDF reports. Use when the user asks for a BLEVE, fireball, vessel burst, LPG / propane sphere or bullet failure in fire, fragment range or fireball radiation.
---

# BLEVE / fireball

The engine computes every number; never estimate fireball sizes, fluxes or overpressures yourself.

## Paths
- Engine = `<plugin root>/engine`. Method: docstring of `engine/ps_conseq/bleve.py`; defaults `data/bleve_defaults.yaml`.

## Workflow
1. **Vessel** - contents (fluid file stream or composition), burst pressure and temperature (for fire engulfment typically 1.21 x relief set pressure - ask), volume, liquid fill (default 0.8), vessel mass (estimated if not given), position E/N.
2. **Inputs** - ask once for anything missing plus receptors, radiation levels, overpressure levels and reporting distances.
3. **Write** `runs/<id>/<id>-BLEVE.yaml`:
   ```yaml
   bleve_id: V-101-BLEVE
   vessel: {composition: {Propane: 100}, P_barg: 20.2, T_C: 60, volume_m3: 50, fill_fraction: 0.8}
   receptors: [{name: Control room, E: 150, N: 50}]
   ```
   Validate (`python -m ps_conseq bleve <file> --validate`), confirm, run (`--out <folder> --formats json,html,xlsx`).
4. **Report**: contents, fireball D / duration / height / SEP, distances to flux levels and to 1 % / 50 % lethality, burst energy, TNT mass and distances to overpressure levels, fragment velocity and drag-free range (an upper bound), receptor values; every QA item and warning.

## Rules
- Pure components are taken saturated at the burst pressure (warned if the given temperature differs).
- The burst overpressure is a TNT-equivalence screening value; the fragment range has no drag and is an upper bound.
