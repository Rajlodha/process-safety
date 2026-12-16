# Subsea & buried pipeline leaks - research summary (2026-11-15)

Full research doc: `docs/Subsea & Buried Pipeline Leaks — Research for ps-consequence Skill.md`

## Conclusion
New physics needed (v1): (1) long-pipeline transient outflow, double-ended, with ESDV/SSIV; (2) discharge to back-pressure P_amb = P_atm + rho g h (option in existing discharge); (3) subsea integral bubble plume -> surfacing lag, boil zone R90, surface flux vs time (+ deep-water dissolution/hydrate/current module); (4) buried crater geometry + crater-exit source (vertical, reduced momentum, air entrainment, blanket vs free plume).
Reuse: flash-fire (+ area / low-momentum source, buoyant or dense), pool-fire (+ gas-fed sea-surface fire), jet-fire (+ vertical crater jet), bleve-fireball (+ rupture fireball, Fr 0.3), vce (cloud mass). Phase 2: subsea oil (droplets, slick, fire on water), buried liquid lines.

## Proposed architecture (not yet decided by user)
- ps-source-term: new `pipeline-outflow` skill; `ambient_pressure` / `water_depth` input; hydrate flag.
- ps-consequence: new `subsea-buried-release` skill, two modes; new `surface_source 1.0` result contract read by existing skills.
- Open decisions: one vs two skills; TAMOC dependency vs own deep-water model; onshore frequency set for buried hole classes.

## Key methods / sources
- Outflow: Newton (HSE) PolyPiRRaM, Hazards 34 2024; GasPiRRaM, Hazards 35 2025 (validated Isle of Grain, APIGEC, Norris). Bell/Wilson as cross-check only.
- Subsea plume: BSEE TAP 607 (SL Ross/SINTEF/Wellflow 2009): Fanneloep solution, entrainment 0.1, shape 0.65, slip 0.3 m/s, t_s = t_r + (1-0.333) t_p, q(t) ramp tau = t_p/3, R90/b_p - 1 = 0.68 (w_p/w_b)^0.29 (verify). DeepBlow (Johansen 2000); TAMOC; SINTEF SURE CFD (Havtil 2019).
- Field data: Jotun 2004 (25-30 kg/s, 80-100 m patch), Snorre A 2004 (26 kg/s, ~100 m boil) - Ptil 2006; Nord Stream 2022 (70-75 m depth, footprint up to ~0.7 km, ~2-3 % dissolved).
- Crater: Cleaver et al. Hazards 25 2015 (COOLTRANS); EFFECTS Brasser et al. CET 116 2025; Acton et al. Hazards 28 2018 (Battelle-DNV, puncture flux 150-290 kW/m2); accident regressions Ramirez-Camacho et al.
- Rupture fireball: Cowling et al. ISFEH9 2019 (Spadeadam 48 in, Fr 0.3 fits; OGP Fr 0.61 over-predicts).
- Gated / to obtain: IOGP 434-04 v2.00 (2019) and 434-07; Fanneloep & Sjoen 1980; Friedl & Fanneloep 2000; Engebretsen 1997; Cleaver Cumber Genillon 2001; HSE OTH 95 465; Phast buried-pipe and GasPipe notes.
