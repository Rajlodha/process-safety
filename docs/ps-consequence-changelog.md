# ps-consequence - changelog

## v0.2.0 (2026-11-14) - full consequence set (5 skills)
Skills: jet-fire, pool-fire, flash-fire (screening dispersion), vce-overpressure, bleve-fireball. CLI `python -m ps_conseq <jetfire|poolfire|dispersion|vce|bleve> <file.yaml> --out DIR [--formats json,html,xlsx,pdf] [--validate]`. New generic spec-driven HTML template (views, KPIs, tables, Plotly charts with log / grid toggles) and Excel writer; shared Source class (jet state at any time from source term + rainout). Upstream result fingerprints recorded in every output. Tests: 13 plugin tests.

User decisions (2026-11-14): flash fire includes our own dispersion (jet + Gaussian plume); LFL fractions default LFL and 0.5 LFL, 0.6 and 0.2 available; jet fire to include API 521 (user asked for Brzustowski & Sommer - not implemented, equations not obtainable/verified); build all in one pass then review.

jet-fire: + API 521 point source (L = 0.00326 Q^0.478, F 0.2 for MW <= 20 else 0.3, centre at L/2 along the vector-sum flame direction, q = tau F Q / 4 pi D^2) side by side with Chamberlain (table + profile). NG-002 25 mm: L 30.2 vs 35.6 m; 12.5 kW/m2 at 37.7 vs 34.6 m.

pool-fire: pool feed from rainout (rate vs time, T, composition, centre) / fluid stream (F5) / user liquid; D from spill-burning balance, bund or fixed; burning rate Babrauskas/Burgess; Thomas flame length (still air / wind form with u*), AGA tilt; Mudan & Croce SEP (140/20/0.12) or fixed; tilted-cylinder numerical radiation; point-source cross-check (F 0.35); time-varying, dose, receptors. Examples: heptane rainout 25 mm D 10.2 m, L 16.2 m; 200 m2 bund (RAG F5) D 16 m, L 27 m, tilt 44 deg, SEP 38, 12.5 kW/m2 at 24 m.

flash-fire / dispersion: free jet (Chen & Rodi form K_c 5.4, K_r 57, velocity 6.2) to u_axis = 2 u_wind, then Gaussian plume (Briggs rural/urban A-F) from a matched virtual source; airborne = release x (1 - rainout); distances to LFL fractions, half-width, footprint area, flammable mass (LFL-UFL), envelope (default LFL) 100 % fatality; warnings for heavier-than-air, cold two-phase jets, short releases, non-aligned wind. NG-002 D5: 25 mm LFL 20.7 m, 1/2 LFL 41.6 m, 2.4 kg flammable; 100 mm LFL 83 m, 151 kg. LPG-1 F2: 25 mm LFL 140 m (dense gas flagged). Known artefact: footprint width step at the jet/plume transition.

vce-overpressure: regions (volume, 2D/2.5D/3D, congestion), energy 3.5 MJ/m3 capped by stoichiometric cloud volume; TNO ME (curve given or from BST Mf via equal near-field overpressure), BST (E x 2, Mf from table), TNT (eta 0.03, Kinney & Graham, 2W surface burst). Impulse: triangular, deflagration duration = R_charge / (Mf c0). Curve data in data/vce_curves.yaml are APPROXIMATE (ME plateaus exact by definition; plateau ends and decay exponents partly from Alonso et al. 2006 extraction; BST peak 2.4 Mf^2/(1+Mf); flame-speed table recalled) - banner + QA warn until verified. NG-002 100 mm: control room 3.8 (ME) / 5.1 (BST) / 3.4 (TNT) kPa.

bleve-fireball: contents by flash (pure component saturated at burst P), CCPS fireball D = 5.8 M^1/3, t = 0.45 M^1/3 / 2.6 M^1/6, H 0.75 D, Roberts F_s = 0.27 P^0.32, SEP; sphere view factor, dose, lethality distances; isentropic expansion energy -> TNT (2W) Kinney & Graham; Brode cross-check; fragment velocity sqrt(2 f E / M_vessel), drag-free range. Propane 50 m3, 20.2 barg: 17.6 t, D 151 m, t 11.7 s, SEP 335; 50 % lethality (TNO) 174 m; 14 kPa at 63 m.

Open / review
- Supply verified digitisations of TNO ME (Yellow Book Fig 5.8A/B) and BST curves + Pierorazio 2005 flame-speed table; Brzustowski & Sommer equations for API 521 tilt.
- Dense-gas dispersion model (LPG, cold two-phase clouds); jet/plume transition smoothing; pool spreading / burn-out; ground interaction for horizontal jet flames; Phast comparison cases.

## v0.1.0 (2026-11-14) - jet-fire skill (first consequence skill)
Architecture: second plugin, reads ps-source-term results (source_term 1.0, optional rainout 1.0; fingerprints recorded and checked). Engine ps_conseq; vendors ps_core and ps_source (build.py EXTRA_VENDOR).

Model: Chamberlain (1987) solid-flame frustum as in TNO Yellow Book (D_s, Y equation, lift-off, R_L, W1, W2, A, F_s, SEP cap 400); still-air length default; vector-sum tilt; Cook rules for liquid-dominated jets (orifice liquid >= 0.5); numerical frustum view factor with per-patch transmissivity (QA vs analytical cylinder +0.03 %); distances, receptors, time-varying dose, TNO/Eisenberg probits, contours, GeoJSON/KML.

Test runs: NG-002 5/25/100 mm L_B 7.1/30.2/102.6 m, SEP 59/80/108; LPG-1 (Cook) L_B 13.1/51.0 m; RAG-001 25 mm L_B 31.7 m.
