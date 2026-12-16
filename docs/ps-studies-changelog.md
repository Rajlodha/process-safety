# ps-studies - changelog

## v0.3.0 (2026-12-16) - ps-studies rebuilt; first public release (Apache-2.0)
The v0.1.0 ps-studies package was not in the 2026-11-15 backup, so psv-fire-case and depressurisation-check were rebuilt from the v0.1.0 method record below (user decision 2026-12-16). Engine `ps_studies` uses shared modules in `ps_blowdown` (fast PR EOS and flashes, vessel geometry, steel library, fire loads, valves) and vendors subsets of ps_core, ps_source (Isentrope / HEM) and ps_conseq (Chamberlain flame, radiation, report writer). CLI `python -m ps_studies <psv|depress> SPEC.yaml --out DIR [--formats json,html,xlsx,pdf] [--validate]`, `python -m ps_studies presets | materials`. Defaults with sources in data/psv_defaults.yaml and data/depress_defaults.yaml. Licence Apache-2.0 (LICENSE, NOTICE), author Rajlodha.

Results (same inputs as v0.1.0 unless noted):
- PSV V-101: A_w 38.19 m2, Q 0.856 MW (match); supercritical -> pseudo latent heat, 6 986 kg/h (v0.1.0 7 971), 64.7 mm2 -> 1 x D (v0.1.0 77 mm2, E). HEM 47 mm2 (-27 %, flagged).
- PSV NGL drum: 20.04 m2, 0.505 MW (match); latent 275 kJ/kg (v0.1.0 352), 6 612 kg/h, 286 mm2 -> 1 x G (same letter).
- PSV gas KO drum (vertical 1.2 x 3 m, MAWP 30 - geometry differs from v0.1.0): unwetted-wall equation 3 725 kg/h, 192 mm2 -> 1 x F.
- Depressurisation V-101 empirical: orifice 36.5 -> 37 mm (v0.1.0 34.6 -> 35), 6.63 barg at 15.5 min, peak 13.5 kg/s (v0.1.0 14.7). Flare 40 m stack (example now uses 20 m): max at grade 0.91 (Chamberlain) / 2.46 (API) kW/m2, minimum stack for 6.31 kW/m2: 1 / 17 m (v0.1.0 1.93 / 3.34 and 10 / 25 m).
- Depressurisation V-101 jet fire, analytical, 40 mm, 60 mm wall: 9.94 barg at 15.5 min (fail), max local wall 865 C, no rupture (v0.1.0 10.1 barg, 930 C, no rupture).
Differences from v0.1.0 come from the rebuilt relief-path and wall-node details; the v0.1.0 code is lost, so it cannot be compared line by line.

Solver: (N, U, V) state by damped Newton with guarded trial states; Heun sub-stepping (<= 2 % of the inventory per step) with step rejection when the state solve fails - 0 non-converged states in all examples (an earlier build had 35 805 on very large trial orifices during sizing). Sizing bracket starts at 5 % of the vessel ID and widens only when needed (V-101 sizing run 138 s -> 45 s).

Open / review
- Flare: plan-view radiation contour plot at grade added (Chamberlain heat map + threshold contours; example stack now 20 m so contours show). Brzustowski & Sommer still not implemented; Chamberlain tilt relation recalled (flagged).
- Gas KO drum jet-fire example of v0.1.0 (12 mm wall, local rupture at 2.8 min) not rebuilt yet.

## v0.1.0 (2026-11-14) - PSV fire case + depressurisation check
Third neutral plugin (user named it ps-studies). Engine ps_studies; vendors ps_core, ps_source (fluid files, Isentrope / HEM) and ps_conseq (radiation, generic HTML / Excel / PDF writer); build copies ps-consequence/templates. CLI `python -m ps_studies <psv|depress> <file.yaml> --out DIR [--formats json,html,xlsx,pdf] [--validate]`. 8 tests.

User decisions (2026-11-14): plugin ps-studies; depressuring fire heat input = API 521 empirical default + analytical (Stefan-Boltzmann, wall temperature, rupture) option; flare radiation = API 521 simple point source + Chamberlain (Brzustowski & Sommer still not implemented).

Shared: vessel geometry by numerical surface / volume integration (horizontal, vertical, sphere; 2:1 ellipsoidal, hemispherical, flat heads; elevation; level) - checked vs analytic results (< 0.3 %).

psv-fire-case: wetted area below min(level, 7.6 m) (spheres: max(equator, 7.6 m)); Q = 43 200 / 70 900 F A^0.82 (SI of 21 000 / 34 500); F from API table or insulation equation; P1 = 1.21 MAWP; relief load: multicomponent differential vaporisation at P1 (max area governs, 115 kJ/kg minimum), pure components saturated Hvap, no bubble point -> pseudo latent heat Q dln v/dh (two-phase states flagged), gas-filled -> API 521 unwetted equation (T_w 593 C); API 520 critical / sub-critical area (ideal k default), HEM direct-integration cross-check, API 526 letter, back-pressure checks.
Examples: V-101 (RAG F0, 2.5 x 8 m, 50 %, MAWP 85): A_w 38.2 m2, Q 0.856 MW, near-critical -> 7 971 kg/h, 77 mm2 -> 1 x E. NGL drum (MAWP 16): 20 m2, 0.505 MW, latent 352 kJ/kg, 5 157 kg/h, 240 mm2 -> 1 x G. Gas KO drum: 1 356 kg/h, 66 mm2 -> 1 x D.

depressurisation-check: single-node equilibrium (PR) with vapour outflow, (n, U, V_eff) state solved for T, P; Heun integration; fire (empirical API 521 or analytical: incident flux -> fire temperature, lumped global / local wall nodes, EN 1993-1-2 steel cp, von Mises vs UTS x k_y,theta) and adiabatic case (wall heat transfer when wall thickness given; MDMT check on wall minimum); target min(6.9 barg, 50 % design) at 15 min after BDV opening; BDV orifice sizing by bisection; optional PSV lift; flare: tip sized for Mach 0.5, Chamberlain flame with Chamberlain tilt correlation (flagged - recalled), API 521 point source (same tilt), grade profile, contours, distances to 1.58/4.73/6.31/9.46/15.77 kW/m2, minimum stack height for a limit.
Examples: V-101 empirical, BDV opens 30 s: orifice sized 34.6 -> 35 mm, fire 6.57 barg at 15 min, peak 14.7 kg/s; flare 40 m: max grade 1.93 (Chamberlain) / 3.34 (API) kW/m2, min stack for 6.31: 10 / 25 m. V-101 jet fire analytical, 40 mm: 10.1 barg at 15 min (fail), local wall 930 C, no rupture (60 mm wall). Gas KO drum 12 mm wall, jet fire: 7 mm orifice meets target but local rupture at 2.8 min.

Open / review
- Verify Chamberlain flare-tilt correlation (Scandpower loads verified 2026-11-15); Brzustowski & Sommer equations; API 521 flame-distortion chart.
- Steel strength: EC3 k_y,theta applied to UTS (approximate); stainless via user table.
- Not covered: inlet 3 % loss, outlet piping, two-phase relief (DIERS), liquid outflow from BDV, non-equilibrium blowdown, JT cooling downstream; Phast / HYSYS benchmarks.
