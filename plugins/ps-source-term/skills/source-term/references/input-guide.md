# Case file guide (schema 1.0)

```yaml
case_id: ST-001                 # letters, digits, _ . -  (max 40)
title: Sour gas export line     # optional
fluid:
  basis: mole                   # mole | mass
  composition: {C1: 80, C2: 7, C3: 4, iC4: 1, nC4: 1, n-Hexane: 0.5, N2: 1, CO2: 3, H2S: 2, H2O: 0.5}
  source: H&MB stream 105 rev C # optional, for traceability
# or, from a fluid file made by the fluid skill (recommended):
# fluid: {file: ../fluids/out/SOUR-1/SOUR-1_fluid.json, stream: F0}   # F0 feed, F1 gas, F2 HC liquid, X1-G ...
#   (path relative to this case file; 'conditions' may then be omitted - the stream's P and T are used)
conditions: {P_barg: 70, T_C: 40}
inventory:
  volume_m3: 15                 # or pipe: {length_m: 500, id_mm: 254}
release:
  hole_mm: [5, 25, 100]         # default [5, 25, 100]
  pipe_id_mm: 150               # optional; adds full bore to the default hole set
  location: pipe                # pipe | vapour_space | liquid_space
  orientation: horizontal       # horizontal | vertical_up | vertical_down | angled
  elevation_m: 1.0
  liquid_head_m: 0              # liquid releases only
  position: {E: 1250, N: 480}   # optional, passed through to downstream skills
  bearing_deg: 90               # optional
isolation:
  esd_s: 30                     # null = no isolation (continuous release to t_max)
  bdv: {orifice_mm: 50, delay_after_esd_s: 30, Cd: 0.85}   # or null; opens 30 s after ESD completion (0 = at ESD)
options:                        # all optional (defaults in data/defaults.yaml)
  Cd_gas: 0.85
  Cd_two_phase: 0.85
  Cd_liquid: 0.61
  representative:               # ASK the user; any combination of:
    - {at_s: 0}                 #   rate at a time (t = 0 is the initial rate)
    - {from_s: 0, to_s: 600}    #   average between two times
    - {segments_s: [0, 30, 120, 600]}   # one average per segment
  output_interval_s: 10         # time-series output step
  end_P_barg: 0.5
  end_rate_kg_s: 0.1
  end_t_max_s: 3600
  liquid_model: bernoulli       # bernoulli | hem
  low_T_flag_C: -29
```

Several cases: put them in a list under `cases:`.

## Component labels
Any registry alias is accepted (case, spaces and hyphens ignored): C1/Methane, C2, C3, iC4/i-Butane, nC4/n-Butane,
iC5, nC5, n-Hexane ... n-C20, Neopentane, 22-Mbutane, 2-Mpentane, Cyclohexane, Mcyclohexane, Benzene, Toluene,
E-Benzene, o/m/p-Xylene, 124-MBenzene, Naphthalene, N2, CO2, H2S, H2O, O2, Ar, He, H2, CO, NH3, SO2, Cl2, HCl, HF, NO2,
COS, CS2, M-Mercaptan, E-Mercaptan, DMS, Methanol, EGlycol/MEG, DEGlycol/DEG, TEGlycol/TEG, MDEA, DEA.
Ambiguous labels (C7, C7+, Butane, Xylene, Methylpentane) are rejected on purpose: ask the user which component
(or split a C7+ fraction into named components until pseudo-component support is added).

## Common validation errors
| Message | Fix |
|---|---|
| Unknown component 'X' (did you mean ...) | Ask the user which component is meant |
| hole_mm larger than pipe_id_mm | Correct hole or pipe size |
| inventory.volume_m3 required | Ask for inventory volume, or set `isolation: {esd_s: null}` for a continuous release |
| P_barg must be > 0 | Release needs positive gauge pressure |
| bdv.open_s is no longer used | Give `delay_after_esd_s` (BDV opens after ESD completion) |
| A BDV needs ESD isolation | Set `esd_s`; a BDV cannot open without isolation |

## Chat / Excel shorthand for representative rates
`at 0; 0-600; seg 0,30,120,600` -> rate at 0 s; average 0-600 s; segment averages 0-30, 30-120, 120-600 s.
