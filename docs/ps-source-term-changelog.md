# ps-source-term - changelog

## v0.6.0 (2026-11-14)
Rainout skill (new, third skill of the plugin; built unattended with the recommended approach - for review)
- `python -m ps_source rainout <case-RO.yaml> --out DIR [--formats json,html,xlsx,pdf] [--validate]`; reads a source_term.json (never modifies it; records its results SHA-256) and writes <id>_rainout.json (schema rainout 1.0).
- Inputs: ambient T (default 20 C), RH (70 %), P; impingement (default only vertical-down = all jet liquid rains out); method {droplet_size: jip | weber | user, flow_length_mm 10, We_crit 12.5, sigma_g 1.4, n_bins 15, t_flight_max_s 600}; holes subset; extra evaluation times.
- Evaluation times: t = 0, ESD/BDV events, 25/50/75 % of duration, user times; discharge state re-created with the source-term engine (QA: t = 0 jet state matches the file to ~1e-10).
- Droplet size: JIP Phase III (Witlox et al. 2010) as documented in JRC ADAM technical guide (2017): mechanical eq 61 capped at the Rayleigh limit; superheat transitions A/B; fully flashing 80 um -0.1 um/K, min 10 um. Superheat for mixtures = min(T - T_bub(1 atm), T - T_jet).
- Log-normal distribution about SMD; per bin: ballistic droplet in still ambient air, drag, gravity, multicomponent Raoult evaporation (Stefan flow, Ranz-Marshall), energy balance, initial adiabatic flash-off above the Raoult boiling point.
- Outputs per hole: rainout fraction vs time, rained-out / airborne rates and masses, pool feed T, composition and pool centre, droplet fate and trajectories at t = 0; bounds (0 / all jet liquid); Lautkaski cross-check for liquid releases (QA warn if it differs from the model by > 0.10). HTML, Excel (Summary, Evaluations, Time series, Droplets t=0, Pool feed, QA, Assumptions, Inputs), PDF.
- Test results (t = 0, 1 m height, 20 C): subcooled n-heptane 5 barg 30 C: 89 % (5 mm) / 95 % (25 mm) rains out (SMD 1.0 / 2.2 mm). Propane 10 barg 15 C liquid: 0 % (fully flashing, SMD 75 um); Lautkaski 15 %. Condensate preset 10 barg 40 C liquid space: 1.1 % (SMD 79 um) vs Lautkaski 44 % - QA warn. RAG-001 rich gas: 0 % (fine mist, all airborne).
- Known limitation: still ambient air (no jet entrainment / cold vapour-laden plume) - evaporation over-estimated, rainout under-estimated for volatile mixtures (condensate). Candidate v0.7: jet-plume environment for droplets.

Source-term engine fix
- Isolated liquid-full inventories stalled after ESD (RK2 midpoint pressure collapse -> constant rate reported with no mass loss until t_max). Step now shrinks until the midpoint rate is representative; run stops on the pressure criterion. Affects liquid / liquid-space cases only; gas cases unchanged. New test.

Skills: fluid, source-term (offers rainout when the jet holds liquid), rainout. Tests: 291 core + 34 plugin.

## v0.5.0 (2026-11-14)
Structure decision: ps-source-term plugin = three skills sharing one engine and passing files - fluid (new), source-term (discharge, entry point), rainout (v0.6). Rainout is a separate stage inside the source-term plugin (rainout.json next to source_term.json) so all consequence skills share one mass balance.

Fluid skill (new)
- `python -m ps_source fluid <fluid.yaml> --out DIR [--formats json,html,xlsx,pdf] [--validate]`
- Fluid YAML: fluid_id, title, status (draft/confirmed), source, basis, composition or preset, conditions {P_barg, T_C}, extra_flashes (up to 5: label, P_barg, T_C), options {aegl_t_min, envelope}.
- Streams: F0 feed; F1 gas, F2 HC liquid, F3 free water at P, T; F4 flash vapour, F5 weathered liquid (pool basis), F6 free water after an adiabatic flash to 1 atm at rest; X<n>-G/L/W phases of extra flashes.
- Per stream: phase, P, T, mol% / wt% of feed, MW, density, Z, Cp, viscosity, bubble point at 1 atm, composition (mol and wt), hazards (flammable, LFL/UFL, LHV, VCE reactivity, toxic mol%, governing probit + LC50 60 min in ppm of stream with "not reachable" flag, AEGL-2/3 additive), burning rate on F5. Water streams: dissolved toxics shown, no vapour toxic values (indicative only).
- Feed: HC dew / bubble point at P (water-free basis when free water present) + wet dew point; phase envelope (water-free) with feed / extra-flash / 1 atm points and approximate cricondentherm.
- QA: component balances for every flash, enthalpy conservation of the 1 atm flash, kij coverage. Warnings: two-phase feed, free water indicative, water below 0 C (ice/hydrates not modelled).
- Outputs: <id>_fluid.json (schema fluid 1.0, input + results SHA-256), interactive HTML, Excel, PDF.

Source-term link
- Case fluid can be `{file: <fluid.json>, stream: F0|F1|F2|F4|F5|X1-G...}` (path relative to the case file). Conditions default to the stream's P and T; warning if a phase stream is used at other conditions; free-water streams rejected; draft / preset fluids warned. source_term meta records fluid_ref.

Findings from the test fluids
- SOUR-W (sour wet gas, 70 barg 30 C): gas + HC liquid + free water, 21.9 wt% HC liquid; H2S higher in the HC liquid (7.26 mol%) than in the gas (4.28 mol%); HC dew point 95.3 C (water-free), wet dew point 97.4 C; flash to 1 atm -21.4 C, free water would freeze.
- RAG (rich associated gas preset, 70 barg 30 C): 11.1 wt% liquid, HC dew point 53.6 C; HP separator 20 barg 40 C 99.5 wt% gas; CO2 the only toxic and its LC50 is not reachable.

Verification: 291 core + 29 plugin tests; deterministic JSON/HTML; RAG F0 and F2 discharge via fluid file reproduce the earlier direct runs (6.662 and 22.888 kg/s at 25 mm).

## v0.4.0 (2026-11-14)
Input routes
- Route picker: "Start from an example" removed. Options: Guided cards (Recommended), Excel template, H&MB / stream table (unchanged).
- Guided cards: Card 0 - Mixture (typed composition or preset; mol% / wt%). Card 1 = pressure, temperature, inventory.
- `python -m ps_source mixture "<text>" --basis mole|mass --md`: maps labels to the registry (never guesses), flags C7+ as unsupported, rejects duplicates / negatives / >15 components, normalises a sum within +/-0.5 % of 100 (or 1), otherwise error.
- Excel template: Fluids sheet in H&MB layout (one column per stream; component drop-down; OK / CHECK SUM row); Cases sheet refers to a stream number (or preset:<key>); blank P/T take the stream values. Reader reports all problems at once with cell references.
- Input table gains a "Fluid source" row.

Engine
- End criterion: with a BDV, the rate criterion never stops the run before the BDV opens; afterwards leak + BDV rate.
- Representative rate requested after the release ended: 0 with note and QA warning.

Verification: NG-002 re-run - 25 and 100 mm unchanged; 5 mm runs to 3600 s (20.6 barg remaining) instead of stopping at 2720 s; 100 mm rate at 600 s = 0 with warning (release ended at 317 s).

Open
- 13 mm BDV does not depressurise 100 m3 within 1 h (NG-002 5 mm) - user to decide on end_t_max_s.
- Next: rainout jet-plume environment, automatic Bernoulli/HEM choice by flow length for liquid leaks, vapour-space blanket for liquid-space inventories, C7+ pseudo-components, Phast comparison cases, ps-consequence.
