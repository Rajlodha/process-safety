# PS Skills: process safety plugins for Claude

Deterministic process safety calculation plugins. Claude gathers inputs and presents results; every number comes from the Python engine in each plugin. Reports are interactive HTML, Excel and PDF, with JSON result files that link the plugins.

| Plugin | Version | Skills |
|---|---|---|
| ps-source-term | 0.6.0 | fluid, source-term, rainout |
| ps-consequence | 0.2.0 | jet-fire, pool-fire, flash-fire, vce-overpressure, bleve-fireball |
| ps-studies | 0.3.0 | psv-fire-case, depressurisation-check |

Data flow: fluid.json -> source_term.json -> rainout.json -> consequence results.

## Install
Claude Code: `/plugin marketplace add Rajlodha/process-safety`, then `/plugin install ps-source-term@ps-skills` (and ps-consequence, ps-studies).

In Claude Code: `/plugin marketplace add Rajlodha/process-safety` then install the plugins in the order above. In the Claude desktop app, zip a plugin folder and add it from plugin settings.

Python 3.11+ and `pip install -r plugins/ps-consequence/requirements.txt`.

## Tests
`./run_tests.sh`

## Licence
Apache License 2.0 - see LICENSE and NOTICE. Author: Rajlodha.

## Status
Screening and study-support tools, not a replacement for validated commercial software. Values marked UNVERIFIED or APPROXIMATE in reports have not been checked against the licensed standards. See `docs/` for method specs, changelogs and open items.
