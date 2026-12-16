# ps-source-term

Source-term plugin: release rate vs time, ESD/BDV blowdown, flash fraction, expanded jet state and pool basis for
gas, liquid and two-phase releases of multicomponent mixtures. Reports: interactive HTML (offline), Excel, PDF.

- Skill: `skills/source-term` (workflow, input guide, method specification)
- Engine: `engine/ps_source` (CLI `python -m ps_source validate|run|template|from-excel`)
- Shared core and component registry: `vendor/` (copied from the repository `core/` at build time)
- Defaults: `data/defaults.yaml`; example: `examples/ST-001_sour_gas.yaml`; tests: `tests/`
- Mixture check: `python -m ps_source mixture "C1 82, C2 5.5, H2S 4.5 ..." --md`
- Excel input: `python -m ps_source template cases.xlsx` (Fluids sheet = one column per H&MB stream; Cases sheet = one row per scenario)
- Third-party: plotly.js (MIT) embedded in reports; thermo / chemicals (MIT).

Results are screening-level engineering estimates and do not replace validated software or review by a competent person.
- Skills: fluid (stream table and flashes), source-term (discharge, entry point), rainout (airborne / rained-out split)
- Fluid: `python -m ps_source fluid fluid.yaml --out runs/fluids/out`
- Rainout: `python -m ps_source rainout case-RO.yaml --out runs/<case>/ro`
