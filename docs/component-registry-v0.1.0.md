# Component registry and mixture engine - status note (current: v0.4.2 draft)

Date: 2026-11-14. Core source: `process-safety-toolkit/core/` (not in this repository; vendored as `vendor/ps_core` in each plugin). Supersedes earlier notes of the same day.

## Registry (core/data/registry)
- 67 components (inerts, acid/toxic gases, C1-C20, iso-C4-C6, naphthenes, aromatics, sulfur species, H2, He, alcohols, glycols, amines).
- Per component: aliases, reference constants, LFL/UFL/AIT/flash point/LHV (IEC 60079-20-1 primary; Crowl & Louvar estimate where no tabulated value, flagged), VCE reactivity (BST class) and burning velocity (12 fuels), pool-fire block (Babrauskas pending), AEGL-1/2/3 (21 components, LEL markers), IDLH, probit sets (RIVM default, HSE-derived, Green Book superseded), HSE SLOT/SLOD (9 incl. CO2).
- CO2 is toxic (HSE n=8, SLOT 1.5e40, SLOD 1.5e41 ppm^8.min; IDLH 40,000 ppm) and remains a non-combustible diluent.

## Engine (core/ps_core)
- `registry.py`: loading/validation, alias resolution, AEGL at any duration (log-log interpolation, flags), probits, inverse probit, HSE toxic load.
- `fluid.py`: PR VLN flash incl. free water; isentropic/isenthalpic flashes; bubble/dew (water-free fallback); `weathered_liquid()` = residual liquid after adiabatic flash, used as the pool basis; gas properties; liquid density and transport from correlations; Hvap at Tb; combustion; pool burning rate (Babrauskas if tabulated else Burgess).
- `mixture.py`: flammability (Le Chatelier + inert dilution, flags); VCE reactivity rule; toxicity default = most toxic component, optional additive mixture probit; AEGL mixture by additive hazard index over toxic-flagged components only (scope='all' optional).
- Tests: 291 pass. Walkthrough `examples/walkthrough_sour_gas.py` (sour gas + condensate with water) 11/11 hand cross-checks pass; it found and fixed a phase-fraction reporting bug (v0.4.1).

## Decisions (user, 2026-11-14)
- Mixtures with more than one toxic: default probit = most toxic component; additive mixture probit also computed for optional use.
- Solid CO2 formation not required at this stage.
- Pool basis = weathered liquid after flash (pool temperature = its bubble point at 1 atm), not the live-fluid bubble point.
- Hydrocarbons such as propane and hexane are treated as flammable only: mixture AEGL counts toxic-flagged components only.

## Next
- Build the ps-source-term skill (plan proposed, awaiting confirmation of defaults).

## Open items
- Babrauskas pool-fire data; ERPG (licensed); verify burning velocities vs NFPA 68 Annex D and BST classes vs CCPS (secondary sources used).
- Default flammability basis (IEC vs NFPA 497) still to be decided.
- C7+ pseudo-components (hmb-import), real H&MB alias check, RIVM constant verification, engineering sign-off.
