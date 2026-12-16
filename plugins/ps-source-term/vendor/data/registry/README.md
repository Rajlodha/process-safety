# Component registry

Curated pure-component data shared by all plugins. YAML files here are the **source of truth**;
the Excel review workbook is an exported view.

## Layout
| Path | Content |
|---|---|
| `registry.yaml` | Version, status (draft / reviewed / released), sign-off fields |
| `sources.yaml` | Bibliography; every `source:` id used in a component must exist here |
| `schema/component.schema.json` | JSON Schema each component file must pass |
| `components/<id>.yaml` | One file per component |

## What lives where
* **Thermodynamics** (EOS constants, Cp, vapour pressure, kij): computed live by `thermo`, keyed by `thermo_key` (CAS).
  `reference_constants` is an audit snapshot; tests fail if the library drifts.
* **Registry-only data**: simulator aliases, LFL/UFL/AIT/flash point/LHV, pool-fire burning rate,
  AEGL, IDLH, probit sets. Every value carries `source` (and `quality`).

## Rules
1. No value without a source id. Secondary sources are tagged `quality: secondary`.
2. No ambiguous aliases (e.g. `C7`, `Butane`, `Xylene`). Unknown labels must be mapped by the user.
3. Toxic components: exactly one `default: true` probit set; superseded sets stay for comparison.
4. Any change: edit YAML -> `pytest tests` -> bump `version` in `registry.yaml` -> re-export the review workbook.
5. Release: status `released` only after the Review sheet is complete and signed off.

## Adding a component
Add an entry in `core/tools/seed_registry.py` and run it (existing files are never overwritten without `--force`),
or write the YAML by hand from an existing file. Then run the tests.

## Toxic basis
Each toxic component can hold several probit sets: `rivm` (current, default), `hse-derived` (fitted through the
UK HSE SLOT = 1% and SLOD = 50% dangerous toxic loads), `greenbook-2003` (superseded). The native HSE values are
kept in `toxic_load_hse` for SLOT/SLOD reporting. The study basis is a project setting (e.g. `toxic_basis: [hse-derived, rivm]`);
`Component.probit_for_basis()` returns the set used and whether it fell back, which the run must report.

## AEGL at any exposure duration
`Component.aegl_at(level, t_min)` returns the AEGL-1/2/3 (ppm) for any duration with the method and flags:
tabulated at 10/30/60/240/480 min; log-log interpolation in between (C^n t = k, n fitted locally);
below 10 min the 10-min value is held (conservative); above 8 h the 8-h value is held (flagged NON-conservative);
NR stays NR; values above 10% LEL are flagged (flammability governs). `aegl_table()` gives a window set
(default 10, 15, 20, 30, 60, 120, 240, 480 min).

## Mixture engine (core/ps_core)
* `fluid.Fluid(registry, {id: frac}, basis)`: Peng-Robinson VLN flash (gas + hydrocarbon liquid + free water),
  isentropic and isenthalpic flashes, bubble/dew points (water-free fallback), gas properties (Cp/Cv, isentropic
  exponent, speed of sound, Z), liquid density/viscosity/conductivity/surface tension from correlations,
  Hvap at Tb, combustion (LHV, stoichiometric air and concentration, products), pool burning rate
  (Babrauskas if tabulated, else Burgess).
* `mixture.flammability`: Le Chatelier on combustible basis + inert dilution, with diluent/oxidiser flags.
* `mixture.vce_reactivity`: most reactive class holding >= 10 % of combustibles; mixture Su estimate.
* `mixture.toxicity`: default = most toxic component (lowest mixture-basis LC50 at 60 min), re-expressed on
  mixture basis; optional additive mixture probit (fitted, R2 reported).
* `mixture.aegl_mixture`: additive hazard-index AEGL for the mixture at any duration.

## Known gaps (v0.4.0)
* Pool-fire burning rates (Babrauskas / SFPE) pending a verified source; engine falls back to the Burgess correlation and flags it.
* ERPG values not included (AIHA licensed data).
* AEGLs exist for 21 components. EPA interim: benzene, COS, ethylbenzene, methanol. Xylene isomers use the mixed-xylenes AEGL.
* No EPA AEGL for methane, ethane, ethylene, propylene, isobutane, pentanes, C7+ alkanes, naphthenes, glycols, amines, DMS, H2, CO2.
* CO2: toxic via HSE SLOT/SLOD (n = 8) and NIOSH IDLH; no AEGL. Solid CO2 formation on expansion is not modelled (out of scope).
* VCE reactivity: BST classes from a secondary source (Cavanagh et al. 2009); burning velocities for 12 fuels only (secondary source).
* No LFL/UFL in the property library for n-C11 to n-C20, 2-/3-methylpentane, DMS, DEG, MDEA (flash points present where available).
* COS, CS2 and ethyl mercaptan have no probit from RIVM or HSE; toxic assessment falls back to AEGL/IDLH.
* Benzene has no probit (HSE: low acute toxicity).
* Pseudo-components (C7+ cuts) are defined per project in fluid cards, not here.
