---
name: source-term
description: Calculates process safety source terms - release rate vs time, blowdown after ESD isolation, flash fraction, expanded jet conditions and pool basis - for gas, liquid and two-phase leaks of multicomponent mixtures (water, inerts and toxics included), and produces interactive HTML, Excel and PDF reports. Use when the user asks for a release rate, leak rate, discharge rate, source term, blowdown or depressurisation profile, hole-size release cases, QRA representative release rates, or inputs for jet fire, pool fire or dispersion modelling.
---

# Source term

Produce deterministic source terms with the bundled engine. The engine computes every number; never calculate, estimate or round release results yourself, and never edit engine output files by hand.

## Paths

- Plugin root = two directories above this file's directory. Engine = `<plugin root>/engine`; run commands from there.
- Python environment: `pip install -r <plugin root>/requirements.txt` once if imports fail (`python -c "import thermo, chemicals"`).
- Read `references/method-spec.md` only when the user asks how something is calculated, or when explaining a QA flag.
- Read `references/input-guide.md` when building a case file or when validation fails.
- Read `references/input-routes.md` for the route-picker card, the mixture card (Card 0), the guided cards and the Excel route.

## Workflow

0. **Choose the input route** - unless the user's message already contains the scenario data (or an attached H&MB / Excel file), open with ONE AskUserQuestion card (header "Input route"), options in this order:
   - "Guided cards (Recommended)" - Card 0 mixture, then Cards 1-3 in `references/input-routes.md`.
   - "Excel template" - create it with `python -m ps_source template <run folder>/cases_input.xlsx` (sheets: Fluids = one column per H&MB stream; Cases = one row per scenario referring to a stream number), deliver it, wait for the filled file, then `from-excel`.
   - "H&MB / stream table" - ask for the file, list its streams, let the user pick one, list the components and fractions for confirmation.
   Use the option previews in `references/input-routes.md`. After a completed run, offer "Re-run with changes" (same case, edit only what the user names, new case_id suffix).

   **Fluid file (preferred):** if the user already has a fluid file from the fluid skill (`<fluid_id>_fluid.json`), use it: `fluid: {file: <path>, stream: F0}` (F1 = gas phase, F2 = HC liquid, X<n>-G/L = extra-flash phases). P and T then default to the stream's. When the user defines a new composition, offer to save it as a fluid (fluid skill) so later cases and the consequence skills reuse the same confirmed definition.

   **Mixture check (every route that gives a composition by hand):** run `python -m ps_source mixture "<composition text>" --basis mole|mass --md` and show its table before anything else. Continue only when `status` is `ok`; for `needs_input` ask which component is meant (suggestions as options), for `error` ask for corrected values. Never map a label or fix a sum yourself.

1. **Collect inputs** - the minimum needed:
   - Fluid composition (labels such as C1, nC4, i-Butane, H2S, CO2, H2O; mole or mass basis). If the user gives an H&MB / stream table (Excel or PDF), read the stream column, list the components and fractions back to the user, and use those labels.
   - Pressure (barg) and temperature (C) at the release point.
   - Isolated inventory volume (m3), or pipe length and internal diameter. Required unless the user wants a continuous (unisolated) release.
   - Optional: hole sizes, pipe ID (adds full bore), release location (pipe / vapour space / liquid space), ESD time, BDV orifice, coordinates.
   - **BDV timing**: a BDV always opens after ESD completion. Ask for the delay after ESD (`delay_after_esd_s`; 0 = opens when ESD completes). Never accept an absolute BDV opening time earlier than ESD.
   - **Representative release rate - always ask, never assume.** Offer the four forms and record the user's choice:
     1. rate at t = 0 (initial rate) - `{at_s: 0}`
     2. rate at a given time t - `{at_s: t}`
     3. average between two times, from zero or otherwise - `{from_s: t1, to_s: t2}` (e.g. 0-20 s, 0-600 s)
     4. multiple rates / time segments - `{segments_s: [0, 30, 120, 600]}` (one averaged rate per segment), or several items of forms 1-3
     Several forms can be combined. Use the default (average 0-20 s) only if the user explicitly says to use the default.
   Ask once, in one message, for anything required that is missing. Do not invent values; if the user names a fluid without a composition (e.g. "natural gas"), propose a typical composition, label it ASSUMED in the input table and ask the user to confirm or replace it. Everything optional falls back to `data/defaults.yaml` and is tagged "default".
   For many scenarios or several streams, offer the Excel input template: `python -m ps_source template cases_input.xlsx`, then `python -m ps_source from-excel cases_input.xlsx cases.yaml` (exit 2 lists every problem with its cell; show them, let the user correct the workbook).

2. **Write the case file** - a YAML file (one case, or `cases:` list) in the run folder chosen with the user (default `runs/<case_id>/`). Follow `references/input-guide.md`. A fluid-file stream is written as `fluid: {file: <relative or absolute path>, stream: F0}` (paths relative to the case file; `conditions` may be omitted). A named preset fluid is written as `fluid: {preset: <key>}` (list keys with `python -m ps_source presets`); it is tagged PRESET in every output. Write `status: confirmed` only after the user confirms the input table (step 4); the engine refuses to run `status: example` cases (test fixtures only).

3. **Validate** - `python -m ps_source validate <case.yaml>`. On errors, show the error lines to the user in plain words and fix the case file only with information the user provides. Unknown component labels are never mapped by guessing: ask the user which registry component is meant.

4. **Confirm** - show the input table from the validate output as a markdown table (field, value, tag: user / default / PRESET / ASSUMED; the "Fluid source" row shows the Excel stream), including the BDV opening time (ESD + delay) and the representative-rate choice, and ask the user to confirm or change. Do not run before confirmation.

5. **Run** - `python -m ps_source run <case.yaml> --out <folder> --formats json,html,xlsx` (add `pdf` if the user wants a PDF and playwright is available; add `--no-envelope` to skip the phase envelope for speed). Typical run time 10-40 s per case.

6. **Report back** - read `<case_id>_source_term.json` and present:
   - one table per case: hole size, regime, initial rate, each representative rate (by its label), mass released to atmosphere, mass sent to flare (BDV), duration, stop reason, expanded jet velocity / temperature / liquid fraction;
   - the inventory-depletion QA line at BDV opening (leak-only rate -> leak + BDV rate);
   - every QA item with status warn or fail, and the warnings list, verbatim (this includes a representative rate requested after the release ended - reported as 0 with a note);
   - the output files (HTML report, Excel workbook, JSON, PDF), delivered to the user.
   Quote numbers exactly as in the JSON (sensible rounding for display only). State the release location and the main assumptions (isentropic inventory, HEM / Bernoulli) in one line.

7. **Hand-over** - tell the user the `<case_id>_source_term.json` file is the input for the jet fire, pool fire and dispersion skills (schema `source_term` 1.0). If the expanded jet contains liquid (`expanded.liquid_mass_fraction` > 0) for any hole, offer the rainout skill next (airborne vs rained-out split and pool feed).

## Rules

- Never compute or adjust rates, pressures, temperatures or masses in the conversation; re-run the engine with changed inputs instead.
- Never change `data/defaults.yaml` unless the user explicitly asks to change a standard default; report the change.
- Treat a QA `fail` as blocking: report it and do not present the affected results as valid.
- Low-temperature warnings (inventory below the flag temperature) must always be passed on to the user.
- Time series are output every 10 s (`options.output_interval_s`), with ESD and BDV times added exactly; a repeated time stamp shows the values just before and just after the event.
- Composition fractions are normalised by the engine; tell the user if their fractions did not sum to 100.
- Scope (v1): no rainout model, no heat input (fire case), no pipeline full-bore transient model (Bell/Wilson), no solid CO2. Say so if the user's case needs one of these.
