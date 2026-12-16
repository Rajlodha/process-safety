# Process safety plugins - status and handover

Personal work by Rajlodha (neutral names, no organisation, client or project names). Apache-2.0 licence (see
LICENSE and NOTICE). Repository: github.com/Rajlodha/process-safety (public).

## 1. Plugins

| Plugin | Version | Skills | Tests |
|---|---|---|---|
| ps-source-term | 0.6.0 | fluid, source-term, rainout | 34 |
| ps-consequence | 0.2.0 | jet-fire, pool-fire, flash-fire, vce-overpressure, bleve-fireball | 13 |
| ps-studies | 0.3.0 | psv-fire-case, depressurisation-check | see `./run_tests.sh` |

Each plugin has its root at `plugins/<name>/` (`.claude-plugin/plugin.json`, `skills/`, `engine/`, `vendor/`, `data/`,
`templates/`, `examples/`, `tests/`). `./run_tests.sh` runs every suite.

## 2. Install and run
1. Claude Code: `/plugin marketplace add Rajlodha/process-safety`, then install ps-source-term, ps-consequence,
   ps-studies. Claude desktop app: zip a plugin folder (or rename the zip to `.plugin`) and add it from plugin settings.
2. Python 3.11+ with `pip install -r plugins/<name>/requirements.txt` (thermo 0.6.1, chemicals 1.5.2, numpy, scipy,
   pyyaml, jsonschema, openpyxl; contourpy for ps-consequence; playwright optional for PDF).
3. Without Claude, from a plugin's `engine/` folder:
   ```
   python -m ps_source run ../examples/ST-001_sour_gas.yaml --out ../out --formats json,html,xlsx
   python -m ps_studies psv ../examples/EXAMPLE-psv-V101.yaml --out ../out
   ```

## 3. Architecture in brief
- Plugins share one core (`ps_core`: component registry, PR flash, mixture hazards), vendored into each plugin so
  each installs alone. Plugins talk only through versioned JSON result files:
  fluid.json -> source_term.json -> rainout.json -> consequence results.
- Design rules: Claude never calculates (the engine computes every number); thin skills, thick engine; one CLI per
  plugin; no silent defaults (tagged "default"); unverified data flagged UNVERIFIED; deterministic JSON / HTML;
  HTML master report -> PDF; Excel working copy; every release recorded in its changelog.
- Full detail: `docs/Process Safety Plugins – Architecture.md`.
- The original core source repository (`build.py`, 291 core tests) is not in this repository; the vendored
  `ps_core` and registry are complete, so it can be rebuilt from them.

## 4. Status and open items

### ps-source-term 0.6.0
- Done: fluid stream table and flashes; HEM / Bernoulli discharge; ESD/BDV blowdown; expanded jet state; weathered
  pool basis; rainout (JIP droplet size, multicomponent droplet evaporation).
- Open: rainout jet-plume environment (still-air droplets under-predict rainout for volatile mixtures); automatic
  Bernoulli/HEM choice by flow length; vapour-space blanket for liquid-space inventories; C7+ pseudo-components
  (hmb-import); Phast comparison cases; registry items (Babrauskas data, IEC vs NFPA 497 basis, RIVM constants,
  burning velocities vs NFPA 68).

### ps-consequence 0.2.0
- Done: jet fire (Chamberlain + API 521), pool fire, flash fire / screening dispersion, VCE (ME, BST, TNT), BLEVE.
- Open: verified TNO ME / BST curve digitisations and Pierorazio 2005 flame-speed table (flagged APPROXIMATE);
  Brzustowski & Sommer; dense-gas dispersion; jet/plume transition smoothing; pool spreading / burn-out; Phast
  comparison cases.
- Planned: subsea and buried pipeline leak skill - see `docs/subsea-buried-release-research.md` and the full
  research document in `docs/`. Not yet decided: one vs two skills; TAMOC vs own deep-water model; onshore
  frequency set.

### ps-studies 0.3.0
- psv-fire-case and depressurisation-check rebuilt in 0.3.0. See
  `docs/ps-studies-changelog.md` for results against the earlier method record.
- Open: verify the Chamberlain flare tilt relation; Brzustowski & Sommer; two-phase relief, inlet loss and outlet
  piping not covered; non-equilibrium blowdown not covered; confirm API 521 Annex A, NORSOK S-001 values and
  EN 1993-1-2 stainless factors (UNVERIFIED).

## 5. Key decisions
Recorded with dates in the changelogs (`docs/*-changelog.md`):
toxicity basis, pool basis, BDV opens on completion of ESD, plugin structure, fire heat input (API 521 empirical
default, analytical option), flare radiation (API 521 point source + Chamberlain), fire rule sets and steel library.
