---
name: vce-overpressure
description: Vapour cloud explosion overpressure and impulse vs distance for congested regions - TNO Multi-Energy and Baker-Strehlow-Tang (confinement / congestion / fuel reactivity scoring to flame Mach number and ME curve), with a TNT-equivalence cross-check; distances to overpressure levels, receptors and plan contours, from a flash-fire / dispersion result or a user flammable mass, with interactive HTML, Excel and PDF reports. Use when the user asks for a VCE, explosion overpressure, blast distances, BST or Multi-Energy, congestion assessment or building blast loads.
---

# VCE overpressure

The engine computes every number; never estimate energies, overpressures or distances yourself.

## Paths
- Engine = `<plugin root>/engine`. Method: docstring of `engine/ps_conseq/vce.py`; curve data `data/vce_curves.yaml`; defaults `data/vce_defaults.yaml`.

## Workflow
1. **Fuel and mass** - preferred: a dispersion result (`<id>_dispersion.json` from the flash-fire skill) and the hole size; it gives the flammable mass and composition. Otherwise `fuel.composition` and `flammable_mass_kg`.
2. **Congested regions** - for each region ask: name, centre E/N, volume (m3), confinement (2D, 2.5D, 3D) and congestion (low, medium, high); optional ME curve number or flame Mach number. Use one AskUserQuestion card per region at most (confinement, congestion; volume in "Other"). Fuel reactivity comes from the registry (override with `fuel.reactivity`).
3. **Write** `runs/<id>/<id>-VCE.yaml`:
   ```yaml
   vce_id: ST-001-VCE
   dispersion: ../FF/out/ST-001-FF/ST-001-FF_dispersion.json   # or fuel: {composition: {...}} + flammable_mass_kg
   hole_mm: 100
   regions:
     - {name: Compressor module, E: 40, N: 0, volume_m3: 3000, confinement: 2.5D, congestion: medium}
     - {name: Pipe rack, E: 80, N: 20, volume_m3: 1500, confinement: 3D, congestion: high, me_curve: 6}
   receptors: [{name: Control room, E: 60, N: 120}]
   ```
   Validate with `python -m ps_conseq vce <file> --validate`; confirm.
4. **Run** `python -m ps_conseq vce <file> --out <folder> --formats json,html,xlsx`.
5. **Report** per method (ME, BST, TNT): region energy, flame Mach / ME curve, distances to each overpressure level, overpressure and impulse at the reporting distances and receptors.

## Rules
- The ME and BST curve tables are APPROXIMATE until `data/vce_curves.yaml` has `status: verified`. Every report carries a banner and a QA warning - always tell the user, and offer to load verified digitisations of the Yellow Book Fig. 5.8 and BST curves if they have them.
- The total congested volume is capped by the stoichiometric volume of the flammable mass (reported).
- Overpressure at a point is the maximum over regions; no shielding or reflection.
