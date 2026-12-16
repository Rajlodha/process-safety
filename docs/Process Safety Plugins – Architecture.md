# Process Safety Plugins – Architecture

Nov 14, 2026 · Rajlodha · Draft v0.1

## Purpose and scope

Two independent plugins share one core library and talk only through versioned JSON files. All names in this draft are neutral placeholders; no organisation name appears in code, plugin manifests or reports.

| Plugin | Skills (v1) | Produces |
| --- | --- | --- |
| `ps-source-term` | `hmb-import`, `source-term` | Fluid card, release rate vs time, post-expansion state |
| `ps-consequence` | `jet-fire`, `pool-fire` (later: flash fire, VCE, toxic) | Radiation fields, hazard distances, receptor results |

Each plugin installs and runs on its own. Results are screening-level and do not replace validated software or a competent person's review.

## Naming

Every name lives in one file, `names.yaml`, so a rename later is one edit plus a rebuild. The build script stamps these values into plugin manifests, the marketplace listing, report headers and footers.

| Item | Placeholder | Where it appears |
| --- | --- | --- |
| Marketplace | `process-safety-toolkit` | Install listing |
| Plugin 1 | `ps-source-term` | Plugin manifest, skill prefix |
| Plugin 2 | `ps-consequence` | Plugin manifest, skill prefix |
| Core library | `ps_core` | Python package, vendored into both plugins |
| Engines | `ps_source`, `ps_conseq` | Python packages and CLI (`python -m ps_source …`) |
| Author | `<author>` | Manifests, report footer |
| Report branding | title prefix, logo, accent colour (all empty by default) | HTML, PDF and Excel headers |

Rule: no organisation, client or person name is hard-coded anywhere outside `names.yaml`. A build check fails if one is found.

## Repository and plugin layout

One repository holds the shared core, both plugins, tests and documents. The build copies the same core version into each plugin, so each plugin is self-contained but behaves identically.

```
process-safety-toolkit/
├─ names.yaml                   all names and branding (placeholders)
├─ core/ps_core/                shared, written once
│  ├─ units.py                  unit parsing → SI
│  ├─ schema.py                 JSON-Schema + physical-range checks
│  ├─ runio.py                  run folder, hashing, run log
│  ├─ qa.py                     PASS / WARN / FAIL framework
│  ├─ geo.py                    plant grid ↔ UTM ↔ lat/lon
│  └─ report/                   HTML master → PDF, PNG, Excel
│     ├─ theme.css, base.html, components/
│     └─ xlsx.py
├─ plugins/
│  ├─ ps-source-term/
│  │  ├─ .claude-plugin/plugin.json
│  │  ├─ skills/hmb-import/SKILL.md
│  │  ├─ skills/source-term/SKILL.md (+ references/method-spec.md)
│  │  ├─ engine/ps_source/         fluids, discharge, blowdown, expansion
│  │  ├─ data/                     component aliases, defaults, hole sizes
│  │  ├─ schemas/                  fluid_card.v1, source_term.v1
│  │  ├─ templates/                report sections, Excel input template
│  │  └─ vendor/ps_core/           copied at build, version-locked
│  └─ ps-consequence/
│     ├─ .claude-plugin/plugin.json
│     ├─ skills/jet-fire/, skills/pool-fire/
│     ├─ engine/ps_conseq/         jetfire, poolfire, radiation, receptors
│     ├─ schemas/                  jet_fire.v1, pool_fire.v1
│     ├─ templates/
│     └─ vendor/ps_core/
├─ tests/
│  ├─ benchmarks/               published worked examples (±2%)
│  ├─ golden/                   frozen results.json → regression
│  └─ contract/                 source_term fixtures read by ps-consequence
├─ docs/                        method specs, V&V reports, changelog
├─ build.py                     test → vendor core → stamp names → package
└─ marketplace.json             lists both plugins
```

## Design rules

1. **Claude never calculates.** Every number and chart comes from the engine. Skills gather inputs, validate, show the input table for confirmation, run the engine and present results.
2. **Thin skills, thick engine.** Each SKILL.md stays near 100 lines. Equations live in the engine; the method spec is a reference file loaded only when needed.
3. **One command-line entry per plugin.** `python -m ps_source validate case.yaml` and `python -m ps_source run case.yaml --out runs/ST-001 --formats html,xlsx,pdf`. An engineer can run the same commands without Claude and get the same result.
4. **No silent defaults.** Every value not given by the user comes from a defaults file with its reference, and is tagged "default" in every output.
5. **Plugins talk only through JSON files.** `ps-consequence` reads a `source_term.json` path. If `ps-source-term` is not installed, it accepts a manual constant rate, marked as user-specified in all outputs.
6. **Pinned environment.** A locked requirements file (numpy, scipy, thermo, openpyxl, plotly, playwright) is checked at each run start; a version mismatch stops the run.

## Data contract

The plugins never call each other: `source_term.json` is the only link, and its schema version is checked when it is read.

&#91;embedded content: data contract · 2 plugins, 3 JSON files\]

If Plugin 1 is not installed, a manual constant rate enters Plugin 2 instead and is flagged as user-specified in every output.

## Material data

A curated component registry (v0.4.0, draft, 67 components including oil, condensate and gas-plant species) sits in `core/data/registry/` and is shared by both plugins; thermodynamics come live from `thermo`.

| Layer | Maintained by | Holds |
| --- | --- | --- |
| Property databank | `thermo` 0.6.1 / `chemicals` 1.5.2 (pinned) | EOS constants, Cp, vapour pressure, kij |
| Component registry | Plugin author, YAML under review | Simulator aliases, LFL/UFL/AIT/flash point/LHV, AEGL, IDLH, UK HSE SLOT/SLOD, probit sets (RIVM, HSE-derived, Green Book), pool-fire burning rate |
| Fluid cards | `hmb-import`, per project | Stream compositions, C7+ pseudo-components, lumping, reconciliation |
| Representative fluids | Plugin author (later) | Screening fluids when no H&MB exists |

- Every value carries a source id defined in `sources.yaml`; a registry fingerprint (SHA-256) is stamped into every run.
- Ambiguous labels (C7, Butane, Xylene) are not aliases: the importer asks the user instead of guessing.
- Known gaps: pool-fire burning rates pending a verified Babrauskas/SFPE source; ERPG not included (licensed).

A mixture engine in `core/ps_core` turns a 5-10 component composition (water, inerts and toxics included) into the inputs every consequence model needs: three-phase flash, expansion and flash fraction, gas and liquid properties, combustion data, mixture LFL/UFL, VCE reactivity, burning rate, and mixture toxic criteria. For mixtures with more than one toxic, the default probit is the most toxic component's; an additive mixture probit is also computed for optional use.

## Output pipeline

`results.json` is the master record; every other output is a view of it. Charts are drawn once, in the HTML report, and the PDF and PNG files are produced from that page by a headless browser, so the PDF matches the screen.

| Output | Made from | Purpose |
| --- | --- | --- |
| `results.json` | Engine | Master record; input to the next skill |
| `report.html` | results.json + template | Interactive, offline, single file (Plotly embedded) |
| `report.pdf` | report.html, headless Chromium, A4 print CSS | Issue copy for reports and clients |
| `charts/*.png` | report.html chart elements, 300 dpi | Paste into Word reports |
| `results.xlsx` | results.json + chart PNGs | Engineers' working copy and sign-off |
| `.kml` / `.geojson` / `.dxf` | results.json (geo layer) | Google Earth, GIS, CAD plot plan |
| `.csv` | results.json | Radiation grid and receptor results |

**Excel sheets:** Summary, Inputs, Fluid (lumping table and H&MB reconciliation), Time series, Results, Receptors, QA, Assumptions, Charts, Sign-off. The batch input template is a separate workbook, one row per scenario, with validated dropdowns.

**Determinism:** `results.json` and `report.html` are byte-identical for the same input. Excel and PDF embed creation timestamps, so each carries the SHA-256 of its `results.json` instead, and any report can be checked against its data.

## Run folder

Each case writes one self-contained folder, so a study can be archived, re-run or audited from it alone.

```
runs/ST-001/
├─ inputs/    case.yaml, fluid card (e.g. FL-S105.json), H&MB extract used
├─ results/   results.json
├─ report/    ST-001_report.html | .pdf | .xlsx | charts/
├─ exports/   .kml .geojson .dxf .csv
└─ run.log    plugin, engine and schema versions; input and output hashes; Python environment
```

## Quality, versioning and release

A plugin is released only when every test passes in `build.py`.

| Gate | What it checks |
| --- | --- |
| Benchmarks | Engine against published worked examples (Crowl & Louvar, TNO Yellow Book, API 520/521, CCPS QRA), ±2% |
| Golden files | Same input still gives byte-identical `results.json`; any change must be deliberate and logged |
| Contract tests | `ps-consequence` reads every supported `source_term` fixture |
| Cross-check | About 10 cases compared with a commercial tool; differences documented, not forced to zero |
| Name check | No organisation or client name outside `names.yaml` |

- **Two version numbers:** the plugin version (semver) and the schema version of each JSON file. `ps-consequence` declares the `source_term` range it accepts, e.g. ≥1.0 and <2.0.
- **Each release ships** a changelog entry and an updated V&V note in `docs/`.

## Open decisions and next steps

- [ ] Final names and branding for `names.yaml`
- [ ] Fluid properties: `thermo` with Peng-Robinson (recommended) or curated library only
- [ ] v1 scope of `ps-source-term`: is pipeline full-bore rupture needed in v1?
- [ ] Conventions: representative hole sizes, Cd, ESD/BDV timings, rate-averaging rule (own standard or proposed defaults)
- [ ] Sample H&MB stream table (sanitised) for the importer and first test case
- [ ] Next: method specification for `ps-source-term`
