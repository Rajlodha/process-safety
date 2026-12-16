# ps-source-term plugin - status (current v0.3.0, 2026-11-14)

Delivered as `ps-source-term.plugin` (1.6 MB). Repository: process-safety-toolkit (core + plugins + build.py).

## v0.3.0 changes - input routes (user request)
- Step 0 route-picker card (AskUserQuestion): Start from an example (recommended) / Guided cards / Excel template / H&MB stream table. Spec in skills/source-term/references/input-routes.md.
- Guided cards: Card 1 fluid preset, P, T, inventory; Card 2 holes, location, ESD, BDV timing; Card 3 BDV size, representative rate (multi-select), orientation. "Other" gives free text for exact values.
- Fluid presets (data/fluid_presets.yaml): lean natural gas, sour natural gas 4.5 % H2S, rich associated gas, light condensate; `fluid: {preset: key}`; tagged PRESET in all outputs; CLI `python -m ps_source presets`; Excel accepts `preset:<key>`.
- Example scenario examples/EXAMPLE-sour-gas.yaml (status: example): values tagged EXAMPLE; engine refuses to run status: example (exit 3) until the user confirms (status: confirmed).
- After a run the skill offers "Re-run with changes".
- Tests 22/22 engine, 291/291 core.

## Live trial of the cards (NG-002)
User chose Guided cards: lean natural gas preset, 70 barg, 30 C, 100 m3, holes 5/25/100 mm, vapour space, ESD 60 s, BDV 60 s after ESD, BDV 13 mm (typed in Other), representative "at t = 600 s" (typed in Other), horizontal; default end criteria kept.
Results: initial 0.234 / 5.86 / 93.7 kg/s; rate at 600 s 0.196 / 2.85 / 0 kg/s (100 mm depleted at 317 s); 5 mm stopped at 2,720 s on the 0.1 kg/s leak-rate criterion with 3,015 kg still in the inventory; BDV depletion step x7.76 / x1.27 / x1.02; low-T warnings (-30.0, -130.1, -130.0 C).
Improvement noted: flag a point rate requested after the release has ended (currently 0 without a note); consider making the leak-rate stop criterion not end the run while the BDV is still blowing down.

## v0.2.0 changes
BDV opens after ESD (delay_after_esd_s); depletion step + QA check at BDV opening; "Where the inventory goes" chart (remaining vs atmosphere vs flare); representative rate forms (at t / average t1-t2 / segments); 10 s output; time-range zoom control.

## Defaults
Holes 5/25/100 mm (+ full bore with pipe ID); Cd gas 0.85, two-phase 0.85, liquid 0.61; ESD 30 s; no BDV (delay 0 when given); end 0.5 barg / 0.1 kg/s / 3600 s; representative average 0-20 s only if the user accepts the default; output 10 s; liquid Bernoulli; low-T flag -29 C.

## v1 limitations / next
No rainout, no wall/fire heat transfer (low-T conservative), no Bell/Wilson, homogeneous vessel, no C7+ pseudo-components (hmb-import pending). Next: Phast comparison cases; jet-fire skill reading source_term.json.
