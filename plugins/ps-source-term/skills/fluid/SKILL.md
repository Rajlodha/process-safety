---
name: fluid
description: Defines and checks a process fluid (multicomponent mixture incl. water, inerts and toxics) and produces its stream table - phases at the stated pressure and temperature, flash to atmospheric pressure (flash vapour, weathered liquid / pool basis), optional extra flashes - with properties, dew/bubble points, phase envelope and per-stream hazard data (LFL/UFL, governing toxic probit, AEGL, VCE reactivity, burning rate). Use when the user wants to define, check or characterise a stream or mixture, asks for phase split, flash fraction, dew or bubble point, LFL or toxicity of a mixture, or wants a confirmed fluid for source term, fire, explosion or dispersion work.
---

# Fluid definition

The engine computes every number; never calculate, estimate or adjust compositions, phase fractions or properties yourself.

## Paths

- Plugin root = two directories above this file's directory. Engine = `<plugin root>/engine`; run commands from there.
- If imports fail: `pip install -r <plugin root>/requirements.txt`.
- Input cards and the Excel route: `<plugin root>/skills/source-term/references/input-routes.md` (Card 0 and the Fluids sheet apply here).

## Workflow

1. **Composition** - unless the user's message already gives it, ask Card 0 (AskUserQuestion: composition typed in "Other" or a preset; basis mol% / wt%). From an Excel Fluids sheet or an H&MB, take the stream column the user names.
   Always run `python -m ps_source mixture "<text or preset:<key>>" --basis mole|mass --md` and show the table. Continue only at `status: ok`; for `needs_input` ask which component is meant (suggestions as options; C7+ is not supported - ask for a defined component or removal); for `error` ask for corrected values. Never map a label or fix a sum yourself.

2. **Conditions** - pressure (barg) and temperature (C) of the stream (ask if missing; Card 1 pressure/temperature questions). Ask once whether to add extra flash conditions (e.g. separator, let-down; up to 5, each label + P + T) - optional, default none.

3. **Write the fluid file** - `runs/fluids/<fluid_id>.yaml`:
   ```yaml
   fluid_id: SOUR-1            # letters, digits, - _ .
   title: Inlet gas, stream 101
   status: draft               # set to confirmed after the user confirms the stream table
   source: H&MB rev B, stream 101   # optional
   basis: mole
   composition: {C1: 82, C2: 5.5, CO2: 2.5, H2S: 4.5, N2: 1, H2O: 0.5}   # or  preset: <key>
   conditions: {P_barg: 70, T_C: 30}
   extra_flashes: [{label: HP separator, P_barg: 20, T_C: 40}]          # optional
   options: {aegl_t_min: 60}                                             # optional, default 60
   ```
   Validate: `python -m ps_source fluid <file> --validate`.

4. **Run** - `python -m ps_source fluid <file> --out runs/fluids/out --formats json,html,xlsx` (add `pdf` on request; `--no-envelope` for speed). Typical 10-20 s.

5. **Report back** - from `<fluid_id>_fluid.json`:
   - one short stream table: stream, phase, P, T, mol% and wt% of feed, MW, density;
   - phase at P, T; dew / bubble point at P (water-free basis when free water is present - say so) and the wet dew point;
   - flash to 1 atm: temperature and liquid remaining (pool basis);
   - hazards: LFL/UFL of the feed and gas phase; governing toxic and LC50 for each stream that has one; where toxics concentrate (compare F1 vs F2); burning rate of F5;
   - every warning and every QA item that is not `pass`, verbatim;
   - deliver the HTML report and Excel workbook.
   Then ask the user to confirm the fluid; on confirmation set `status: confirmed` in the YAML and re-run (the results fingerprint changes).

6. **Hand-over** - the fluid file feeds the source-term skill: in a case, `fluid: {file: <path to <fluid_id>_fluid.json>, stream: F0}` (F1 gas, F2 HC liquid, F4/F5 after the 1 atm flash, X1-G ... extra flashes). Pressure and temperature default to the stream's own; the source term records the fluid's results fingerprint.

## Stream ids

F0 feed at P, T · F1 gas at P, T · F2 HC liquid at P, T · F3 free water at P, T · F4 flash vapour at 1 atm · F5 weathered liquid at 1 atm (pool basis) · F6 free water after flash · X<n>-G / -L / -W phases of extra flash n. Streams that do not exist (e.g. no liquid) are omitted.

## Rules

- F4-F6 are an adiabatic flash at rest (kinetic energy recovered). Jet / throat flashes depend on the leak: they belong to the source-term skill. Say this if the user compares the jet liquid fraction with F5.
- Free-water streams: amount and phase are reliable; dissolved H2S / CO2 are indicative only, and no vapour toxic values are given for water streams.
- Hazard data are per stream as vapour (liquid streams fully vaporised).
- Water below 0 C after the flash: ice / hydrates are not modelled - pass the note on.
- Presets are typical compositions: always say the fluid is not project data.
