# Subsea & Buried Pipeline Leaks — Research for ps-consequence Skill

Nov 15, 2026 · Rajlodha

## Executive summary

Yes: subsea and buried pipeline leaks need three new source-term pieces and one new near-field model each, but the far-field consequence engines we already have (jet fire, pool fire, flash fire, VCE) can be reused once they accept two new source shapes.

**What is new and must be built**

1. **Long-pipeline transient outflow** (both cases). Full-bore ruptures of long subsea or buried lines decay as t^-1/3 early on, not as a vessel blowdown. Our ps-source-term spec lists "no long-pipeline transient" as a v1 limitation. The best open basis is the analytical polytropic model of Newton (HSE, Hazards 34, 2024) and its real-gas version GasPiRRaM (Hazards 35, 2025), validated against Isle of Grain, APIGEC and Norris tests. Bell/Wilson double-exponential models should be a cross-check only: HSE notes they have no published validation.
2. **Discharge against back-pressure** (subsea). Ambient pressure at the hole is about 1 bar per 10 m of water. At 300 m depth that is about 31 bara, so a 60 barg gas line goes sub-critical early and liquid leak rates fall. This is a small option in the existing discharge code, plus hydrate and Joule-Thomson flags.
3. **Subsea bubble-plume model** (new consequence near field). An integral plume (Fanneløp general solution: entrainment 0.1, shape factor 0.65, slip velocity 0.3 m/s, as used by SL Ross / SINTEF / Wellflow for MMS in 2009) gives rise time, surfacing lag, plume radius at the surface and the boil-zone radius R90. Dissolution and hydrates matter below roughly 100–400 m and are handled as a deep-water module or flag.
4. **Buried-pipe crater model** (new consequence near field). Crater width, length and depth from Cleaver et al. (2015) / EFFECTS (Brasser et al., 2025), with the Battelle/Gasunie form as a natural-gas alternative. The crater turns the jet vertical, cuts its momentum and entrains air and soil; it sets the exit diameter and velocity handed to the fire and dispersion models.

**What can be reused with small upgrades**

- Flash fire / dispersion: needs a **large, low-momentum area source** (sea-surface boil zone, crater exit), buoyant or dense. Today it starts from a momentum jet only.
- Pool fire: can model a **gas-fed sea-surface fire** if the pool diameter and burning flux are set from the boil zone and gas flux.
- Jet fire: a **vertical crater jet** with reduced momentum, plus a rupture fireball for the first \~30 s (Cowling et al., 2019).

**Recommendation.** Add a `pipeline-outflow` skill to ps-source-term and one `subsea-buried-release` skill to ps-consequence with two modes (subsea plume, buried crater). Each mode writes a standard "surface source" file that the existing skills read. Oil and condensate subsea releases (droplet size, slick, fire on water) and buried liquid seepage are phase 2.

## Scope and scenario taxonomy

The skill should cover six scenario families; the first four are the safety-critical ones for QRA and should be in v1.

| # | Scenario | Fluid | Typical hole cases | Governing physics | Main hazards | Version |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | Subsea gas pipeline / riser base leak | Natural gas, CO2, sour gas | 5, 25, 100 mm, full bore | Long-pipe outflow, back-pressure, bubble plume, surface boil | Flash fire / VCE at installation, sea-surface fire, H2S, vessel motions | v1 |
| 2 | Subsea multiphase / condensate line | Gas + condensate (+ water) | as above | as 1, plus liquid droplets and surface slick | as 1, plus pool fire on water | v1 gas part; liquid phase 2 |
| 3 | Buried onshore gas transmission line | Natural gas, H2, blends | puncture 25/50/100 mm, rupture | Long-pipe outflow, crater, vertical jet, fireball | Rupture fireball, crater / jet fire, flash fire | v1 |
| 4 | Buried dense-phase CO2 line | CO2 | puncture, rupture | Crater, blanket vs free plume, dense gas | Toxic / asphyxiant cloud | v1 (crater + source); needs dense-gas dispersion |
| 5 | Subsea oil / crude line | Live oil | all | Jet breakup, droplet rise, dissolution, slick spreading | Surface pool fire, environmental | phase 2 |
| 6 | Buried liquid / HVL line | Crude, products, LPG, NGL | pinhole to rupture | Soil seepage, surfacing pool, flashing HVL from crater | Pool fire, flash fire (HVL), environmental | phase 2 |

**Out of scope:** subsea well blowouts with reservoir deliverability (a well-flow model, not a pipeline), shallow landfall in surf zones (needs a different plume model), and soil-gas migration into buildings.

**Water depth bands** set which physics is switched on (see the plume section): shallow (< \~100 m, gas reaches the surface almost undiminished), intermediate (\~100–400 m, dissolution and plume trapping by currents start to matter) and deep (> \~400 m, hydrate formation and dissolution can stop gas reaching the surface).

## Failure frequency basis

Frequencies are not part of the consequence skill, but the skill's hole-size cases should match the frequency sources so results drop straight into a QRA.

| Source | Covers | What we could confirm | Use in the skill |
| --- | --- | --- | --- |
| [IOGP 434-04 Riser & pipeline release frequencies](https://idms.iogp.org/Documents/501) | Offshore risers and subsea pipelines; onshore pipelines | Version 2.00, last reviewed 13 Sep 2019; based on hydrocarbon pipelines, Section 3.4 covers other fluids. Tables are behind the IDMS download form and were not read. | Default hole classes and location split (safety zone vs mid-line) once the licensed copy is loaded |
| PARLOC 2012 (Energy Institute / Oil & Gas UK) | UK North Sea pipelines and risers, 2001–2012 | Named as the data basis for IOGP 434-04; not read | Underlying data |
| [BSEE TAP 607 (SL Ross, SINTEF, Wellflow, 2009)](https://www.bsee.gov/sites/bsee.gov/files/tap-technical-assessment-program//607aa.pdf) | US OCS gas pipelines | 5 catastrophic gas ruptures in 171,645 mile-years, 4 kept after excluding gas-lift lines: 2.4 × 10^-5 per mile-year; 0.43 per year for the Gulf of Mexico | Sense check for full-bore subsea rupture |
| [Ramirez-Camacho et al. (UPC / Andes)](https://core.ac.uk/download/237678399.pdf) | 90 buried natural-gas crater accidents, 1954–2015 | Crater dimension regressions and event-tree branches (jet fire, VCE, dispersion) | Crater validation; branch probabilities need checking against the paper's Table 3 |
| [Acton et al., Hazards 28 (2018)](https://www.icheme.org/media/16926/hazards-28-paper-20.pdf) | Parallel buried gas lines | Example split P(puncture) 0.87, P(rupture) 0.13 | Example only |
| EGIG, UKOPA, CONCAWE, PHMSA | Onshore gas, onshore gas (UK), oil (EU), US onshore | Not reviewed here | Onshore buried line frequencies from the licensed reports |

**Ignition probability** for subsea releases should come from IOGP 434-06 (ignition probabilities) or the project QRA basis, not from the skill. Two points from the literature affect it: a subsea release reaches the surface with almost no momentum and a large footprint, and isolation is often slow (an MMI screening model assumes pipeline detection times of 12 h for 18 mm, 6 h for 50 mm, 1 h for 100 mm and 5 min for full bore; [Emery, Hazards 24](https://www.icheme.org/media/8975/xxiv-poster-10.pdf)).

## Source term — subsea

A subsea leak needs two changes to the current source term: a long-pipeline outflow model and discharge against hydrostatic back-pressure. Everything else (HEM flux, PR fluid, ESD timing) carries over.

**1. Back-pressure.** The hole discharges into water at

```latex
P_{amb} = P_{atm} + \rho_{sw}\, g\, h
```

which is about 31.2 bara at 300 m (seawater 1025 kg/m3). Gas flow stays choked only while the pipe pressure exceeds about 1.84 P\_amb for methane (critical ratio with k = 1.3), so at 300 m it turns sub-critical below about 57 bara. Liquid and dense-phase leaks use the pressure difference P0 − P\_amb in the Bernoulli or HEM flux. The existing HEM routine already searches the throat pressure; it only needs P\_amb as an input instead of fixed atmospheric pressure, and the expanded (pseudo-source) state is then taken at P\_amb, not 1 atm.

**2. Long-pipeline outflow.** A full-bore or large-hole release from a pipeline several km long is limited by friction along the pipe, not by the hole. Newton's analytical model (HSE, [Hazards 34, 2024](https://www.icheme.org/media/27640/hazards-34-paper-155-newton.pdf)) gives three regimes with a polytropic equation of state ρ = ρ0 (P/P0)^m, where m is fitted to the real-gas isenthalpic expansion (m = 1 for isothermal ideal gas):

- Early time: the expansion wave runs along the pipe and the released mass grows as t^(2/3), so the rate falls as t^(-1/3) (it halves when time goes up eightfold).
- Transition, when the wave reaches the pipe end or a closed valve:

```latex
\dot M_{trans} = A\,\sqrt{\frac{\rho_0 P_0 D}{2 f L}\,\frac{2n+1}{m+1}}
```

- Late time: for m = 1 the inventory decays exponentially, M = M\_trans exp\[−(Ṁ\_trans / M\_trans)(t − t\_trans)\]; for m ≠ 1 a power-law form applies.

Here A is the pipe or hole area, D the diameter, f the Fanning friction factor (Haaland) and L the pipe length; n = 0 reproduces PipeBreak / PiRRaM and n = 2 Phast GasPipe. The flux is capped at the choked rate of the hole. The real-gas version ([GasPiRRaM, Hazards 35, 2025](https://www.icheme.org/media/29578/hazards-35-paper-40-newton.pdf)) uses CoolProp; we would use our PR fluid package. Equations above were reconstructed from extracted PDF text and must be checked against the papers before coding.

**3. What the pipeline model must also handle**

- Double-ended rupture: two pipe sections (upstream and downstream), each with its own length and isolation valve, summed at the break.
- Isolation: riser ESDV and subsea isolation valve (SSIV) closure times; upstream feed continues until isolation.
- Two-phase and dense-phase lines: flashing liquid flux capped by the Webber et al. (1999) choked flow, as Newton does; full transient multiphase (OLGA-type, as used in the MMS 2009 study) is out of scope.
- Hydrates and cooling: expansion of gas to P\_amb at 4–10 °C seawater lies inside the hydrate region at moderate depths. Report a hydrate flag; do not credit hole plugging.
- Late-time water ingress at low pipe pressure: flag only.

**Cross-checks.** Phast long-pipeline / GasPipe runs (user has Phast) and the Bell / Wilson double-exponential form. HSE notes the Bell model was "derived in an informal manner" with no published validation, so it is a sanity check, not the default.

## Source term — buried

A buried release uses the same pipe outflow as above, then a crater sub-model that converts the pseudo-source jet into a vertical, slower, air- and soil-laden exit flow. The best documented open chain is Cleaver et al. ([Hazards 25, 2015](https://www.icheme.org/media/8471/xxv-paper-25.pdf)), built from COOLTRANS tests at Spadeadam and implemented in Gexcon EFFECTS ([Brasser, Van Haaften & Mack, CET 116, 2025](https://www.cetjournal.it/cet/25/116/046.pdf)); DNV announced the same basis for Phast/Safeti buried pipelines ([DNV, 2017](https://dnv.com/article/consequence-and-risk-analysis-of-releases-of-hazardous-materials-from-buried-pipelines-made-easy-207948)).

**Five-stage chain (Cleaver et al., 2015):** (1) pipe outflow; (2) pseudo-source conserving mass, momentum and enthalpy (Birch et al., 1987); (3) crater geometry; (4) crater-exit flow; (5) ground-level source, either a "blanket" (low momentum, spreads at ground) or a free plume, then dispersion.

**Crater geometry (EFFECTS form).** Release depth H\_release is the pipe centre for a rupture, and top / side / bottom of the pipe for punctures (H\_pipe ∓ D\_pipe/2). With D\_PS the pseudo-source diameter and L\_F the fracture length:

```latex
L = W + \max(L_F - D_{PS},\,0) \qquad H_{crater} = H_{release} + \min(K_1 D_{PS},\,K_2 D_{pipe})
```

Width W scales with release depth and D\_PS, with soil-dependent constants (about 1.1 × depth for clay and 1.6 × for sand as the leading factor; the full Min/Max arguments did not extract cleanly and must be taken from the paper). Rupture depth is H\_release + min(0.3 D\_PS, 2.5 D\_pipe) for clay and + min(0.75 D\_PS, 6.25 D\_pipe) for sand. Puncture constants:

| Soil | K1 top / middle / bottom | K2 top / middle / bottom |
| --- | --- | --- |
| Sand | 0 / 3.5 / 3.75 | 0 / 1.5 / 2.0 |
| Clay | 0 / 1.4 / 1.5 | 0 / 0.6 / 0.8 |

**Crater exit.** Flow leaves vertically. The effective source width is W\_source = min(W\_crater, 3 D\_PS). The fraction of released material in the exit flow is

```latex
\eta_0 = \max\!\left(0.45,\ \min\!\left(1,\ \frac{12}{P_{crater}+10}\right)\right)\ \text{(puncture)} \qquad f = L_F^{-0.2}\ \text{(rupture)}
```

so entrained air is Q\_air = Q\_release (1/f − 1). Momentum retained decays with the scaled path length through the crater (fitted to Leeds CFD; equations to be taken from Cleaver et al. 2015, Appendix B). COOLTRANS observations to calibrate against: a 25 mm puncture at about 150 bar in sand gave a crater about 3 m across; in clay small punctures formed caverns with \~100 mm tracking routes and exit speeds of about 40 m/s; steep-sided craters gave vertical exit speeds of about 40–60 m/s ([Allason et al., Hazards 23, 2012](https://www.icheme.org/media/9161/paper20-hazards-23.pdf)).

**Natural-gas alternatives.** The Battelle-based form revised by DNV gives crater depth = 1.20 k D\_pipe + D\_cover with soil factors k = 3.43 (sand), 2.51 (mixed), 2.21 (clay) ([Acton et al., 2018](https://www.icheme.org/media/16926/hazards-28-paper-20.pdf)); Gasunie uses D = 4.3 D\_p + D\_c. The accident-based regressions of Ramirez-Camacho et al. (crater length ≈ 1.15 × rupture length, depth ≈ 1.90 × burial depth) are a useful plausibility check.

**Rupture interaction.** For a full-bore rupture the two pipe ends blow into each other inside the crater. A 6 in, 60 barg buried hydrogen test series modelled in Phast only matched measured flame length and radiation after reducing the exit velocity for this interaction, fixing the radiant fraction and setting the release angle ([AIChE GCPS 2012](https://aiche.org/conferences/aiche-spring-meeting-and-global-congress-on-process-safety/2012/proceeding/paper/109a-modeling-underground-hydrogen-pipelines-0)). The skill should therefore default to a vertical release with reduced momentum and expose the reduction factor.

**Buried liquid lines (phase 2).** Small leaks seep into the soil and surface slowly (an environmental problem); ruptures create a crater pool, and the EFFECTS crater volume formula (stadium plan, parabolic depth) gives the pool containment for the pool-fire skill.

## Subsea plume behaviour

An integral bubble-plume model is the right v1 engine: it is what the MMS / SINTEF 2009 study used for QRA-type outputs, it runs in milliseconds, and its gaps (dissolution, hydrates, cross-flow) can be added as modules. SINTEF's own recommendation for high-fidelity work is now Eulerian-Lagrangian CFD with VLES turbulence ([SINTEF / Havtil, 2019](https://www.havtil.no/contentassets/8df08ba51995445daaf734a50dbef419/subsea-gas-release-report---executive-summary.pdf)); that is a validation reference, not a skill engine.

**Physics, bottom to top**

1. **Jet zone** (a few hole diameters to metres): the gas jet's momentum is lost quickly in water. Lab sonic jets penetrate l\_p/D = 1.03 Fr\_m^0.82 ([Wu et al., 2023](https://par.nsf.gov/servlets/purl/10389466)); for QRA the release is treated as a pure buoyant plume from the seabed.
2. **Buoyant plume** (to the surface): gas volume expands as hydrostatic pressure falls (ideal gas with Z correction). Water is entrained at the plume edge; bubbles rise faster than the water by a slip velocity.
3. **Surfacing and boil zone**: the plume turns into a radial surface outflow, lifts a fountain and releases gas over an area much wider than the plume itself.
4. **Deep-water losses**: bubbles dissolve, and below the hydrate depth they may coat with hydrate; in a current, gas can separate from a bent plume and dissolve before surfacing.

**Integral model coefficients used by MMS 2009 (Fanneløp general solution)**, from [BSEE TAP 607, Appendix B](https://www.bsee.gov/sites/bsee.gov/files/tap-technical-assessment-program/607ab.pdf): entrainment coefficient 0.1, buoyancy-to-velocity profile shape factor 0.65, slip velocity w\_b = 0.3 m/s, scaling depth H = H0 + 10 m (one atmosphere of water). Surfacing and surface flux:

```latex
t_s = t_r + (1-\lambda)\,t_p,\ \lambda = 0.333 \qquad q(t) = q_p\left[1 - e^{-t/\tau}\right],\ \tau \approx t_p/3
```

The turning zone has a characteristic depth h0 = 0.37 b\_p, and the boil-zone radius holding 90 % of the surfacing gas was fitted as R90 / b\_p − 1 = 0.68 (w\_p / w\_b)^0.29, where b\_p and w\_p are the plume radius and centreline velocity at the surface. The authors state the model is valid for large leaks at moderate depth and less reliable for small leaks and great depth; they neglect initial momentum, cross-flow and stratification. Several equations are garbled in the extracted text and must be checked against the PDF.

**Deep-water module (DeepBlow / TAMOC style).** [Johansen (2000)](https://csdms.colorado.edu/csdms_wiki/images/DeepBlow-paper.pdf) adds: real-gas density p = ρ\_g Z R T; slip velocity w\_b = √(4 D\_b g′ / 3 C\_D) with C\_D = 24/Re (1 + 0.15 Re^0.687) up to Re 1000 and 0.44 above; dissolution dQ/dt ≈ −6 k Q\_g S / (D\_b ρ\_g) with methane diffusivity \~10^-9 m2/s; hydrate water:gas mass ratio \~6.4:1 (methane), hydrate density \~900 kg/m3; and bubble leakage from a bent plume when the bubble normal velocity exceeds the entrainment inflow. His 1996 Frigg-area tests at \~100 m showed low gas-to-liquid ratio plumes trapped at 20–60 m below the surface, and only reproduced with dissolution. For a 1360 m blowout no gas reached the surface. [TAMOC](https://www.marine.usf.edu/c-image/wp-content/uploads/attachments/socolofsky-amop-2015.pdf) (Texas A&M, Python/Fortran on GitHub) implements single-bubble, discrete-bubble, stratified and bent-plume models with PR thermodynamics; it is a candidate reference implementation (licence to be checked).

**Field evidence: the boil zone grows with release rate, not only with depth**

| Event | Depth | Release rate | Observed surface footprint | Source |
| --- | --- | --- | --- | --- |
| Jotun pipeline rupture, 2004 | not given | \~25–30 kg/s average early (\~500 kg/s just after break) | gas patch 80–100 m diameter | [Ptil / Preventor, 2006](https://kudos.dfo.no/documents/9885/files/9819.pdf) |
| Snorre A gas blowout, 2004 | not given | 26 kg/s (20–34) | boiling area \~100 m diameter | Ptil / Preventor, 2006 |
| Nord Stream ruptures, Sept 2022 | \~70–75 m | prior of 4170 t/h averaged over 3 days, several peaks | several hundred m, up to \~0.7 km | [Reum et al., 2025](https://elib.dlr.de/209306/1/s41467-024-53780-7.pdf); [Wilson et al., 2024](https://eprints.whiterose.ac.uk/id/eprint/217923/1/acp-24-10639-2024.pdf) |
| MMS 36 in, 48.8 m depth case (model) | 48.8 m | peak \~1600 kg/s | plume radius 20–45 m; \~200 m diameter quoted for large cases | BSEE TAP 607 (summary values, unverified) |

At Nord Stream only about 9–15 kt of methane dissolved against 465 kt to atmosphere (roughly 2–3 %), so at shallow depth the conservative assumption "all gas surfaces" holds. A rule of thumb based on depth alone (a fixed cone angle) under-predicts the footprint for very large releases; the R90 correlation, which grows with w\_p / w\_b, does not.

**Lab data for calibration:** Engebretsen et al. (1997) basin tests at 83, 170 and 750 Nl/s (rise time 4.8 s, initial fountain 0.30 m and maximum fountain 0.65 m at 170 Nl/s, as tabulated by [Kumara & Kim, 2018](https://www.witpress.com/Secure/elibrary/papers/RISK18/RISK18023FU1.pdf)); Cedre / Oceanide fountain tests with air, CH4 and CO2 at 2.5 m depth ([Aprin et al., 2020](https://www.aidic.it/cet/20/82/039.pdf)); Friedl & Fanneløp (2000) fountain height and width model.

## Surface consequences — subsea

The surfacing gas is a large, near-zero-momentum area source whose flux lags the seabed release; every surface consequence starts from that source, and getting it right matters more than the dispersion model used after it.

| Consequence | How to model | Existing skill to reuse | Evidence and notes |
| --- | --- | --- | --- |
| Flammable cloud / flash fire | Area source of diameter 2 R90, vertical velocity = surface volume flux / area, gas at sea temperature; buoyant for methane, dense for CO2 or heavy gas | flash-fire, after adding an area source and plume rise | MMS 2009 (OCD/5, point source): distance to LEL < 1200 m in all cases, typically < 500 m; Pac36 case 900–1100 m. A 60 m source diameter instead of a point cut 1100 m to 800 m (summary values) |
| Gas reaching a platform deck | Cloud height vs air gap; cloud under / around the jacket | flash-fire + receptor heights | Ptil 2006 Kameleon CFD: 20 and 40 kg/s with 30 m air gap; at 40 kg/s and 5.5 m/s wind gas above 20 % LEL did not reach the cellar deck ([Ptil, 2006](https://kudos.dfo.no/documents/9885/files/9819.pdf)) |
| Sea-surface fire | Gas-fed "pool" fire: diameter = boil zone, burning flux = surface gas flux / area; flame length (Thomas) and tilt; SEP for a large, sooty methane fire | pool-fire with a gas-fed option | Ptil 2006 ran 40 kg/s fires at 2 and 6 m/s wind; Cowling et al. found radiant fractions above 0.4 rare in large natural-gas fires |
| Explosion | Cloud drifting into a congested module or under a deck | vce-overpressure, flammable mass from flash-fire | Open sea surface itself is unconfined: no VCE credit there |
| Toxic (H2S, CO2) | Same area source, toxic probit | flash-fire dispersion + toxic dose | Dense-gas model needed for CO2 (open item in ps-consequence) |
| Vessel / floater stability | Qualitative screening and exclusion zone | none | Incident review: water density reduction did not sink rigs; fire, damage and down-flooding did, low-freeboard vessels most at risk; plume upwelling can give a net buoyancy gain but amplifies roll ([Wilson, TTU, 1987](https://tdl-ir.tdl.org/handle/2346/19731); [MIT study, OSTI](https://www.osti.gov/biblio/6318823)); MMS 2009 concluded vessels will not sink |
| Fountain and surface current | Fountain height (Friedl & Fanneløp) and radial outflow | none | Pushes small craft away from the boil; affects rescue access |
| Oil slick and fire on water (phase 2) | Droplet rise, slick spreading, burning slick | pool-fire on water | Needs droplet-size and spreading models |

**Time behaviour.** For a long-line rupture the surface source peaks after the seabed peak (rise time plus a starting-plume delay; about 170 s at 400 m in the MMS example) and decays with the pipeline outflow. The skill should pass a time series, not one rate, so the consumers can compute peak cloud size and fire duration.

**Inter-model spread is large.** In the 2006 Ptil test case, DNV, Scandpower, Safetec and Lilleaker ran the same subsea release independently and the spread was judged too large; the report also notes that the models were built on tests below 1 kg/s, while full-bore ruptures start at 20,000–30,000 kg/s. The skill must show its assumptions (R90, surfacing fraction, source velocity) and bounding cases rather than one number.

## Surface consequences — buried

A buried gas-line rupture gives a short fireball followed by a long, near-vertical crater fire; a puncture gives a vertical jet fire from a small crater. Both can be built from our existing fire skills once the crater-exit source is supplied.

| Event | Model | Existing skill to reuse | Evidence and numbers |
| --- | --- | --- | --- |
| Rupture fireball (first \~20–30 s) | Fireball from the early released mass; duration and size from a fireball correlation; radiant fraction \~0.3 | bleve-fireball engine with a "rupture fireball" input (mass from the outflow model) | Two Spadeadam ruptures, 1219 mm, 13.4 MPa g, 0.9 m cover: > 70 kW/m2 at 200 m within 6 s; predicted duration 17.4 s matched the measured pulse; Fr = 0.3 predicted well, the OGP pressure-based Fr = 0.61 over-predicted the near field by \~60 % ([Cowling et al., 2019](https://eprints.whiterose.ac.uk/157369/1/Cowling%20et%20al%202019%20ISFEH9%20Thermal%20Radiation%20Hazards%20from%20Gas%20Pipeline%20Rupture%20Fireballs-k19-131.pdf)) |
| Rupture crater fire (steady) | Vertical jet fire from the crater exit, momentum reduced, two-ended flow; time-varying with outflow | jet-fire with vertical orientation, reduced exit velocity and exit diameter from the crater | Cleaver, Cumber & Genillon (2001) crater source + jet fire model, validated on two full-scale ruptures ([record](https://acnpsearch.tweb-dev.unibo.it/singlejournalindex/80342925)) |
| Puncture jet fire | Vertical jet fire from a small crater | jet-fire | Crater width / flame length \~0.1 on average, up to \~0.25; peak flux 150–\~290 kW/m2 with mass flow, about 2/3 up the flame (vs a former fixed 350 kW/m2) ([Acton et al., 2018](https://www.icheme.org/media/16926/hazards-28-paper-20.pdf)) |
| Unignited cloud / flash fire | Crater-exit source: free plume or ground-hugging "blanket" from Richardson number and wind / exit-velocity ratio | flash-fire with vertical source | Blanket aspect ratio 30, free-plume 10; dose at 5 s averaging (Cleaver et al., 2015) |
| CO2 toxic cloud | As above, dense gas | needs dense-gas dispersion | COOLTRANS validation: model conservative above \~4 %; plume heights within 50 % |
| Escalation to a parallel line | Second pipe inside the crater or the flame | none (report flag) | Battelle-based crater ellipse and flame-impingement check (Acton et al., 2018) |
| Screening cross-check | Potential impact radius r = 0.69 √(p d²), r in ft, p = MAOP in psi, d in inches (natural gas) | report only | Basis: GRI / C-FER (2000) "A model for sizing high consequence areas" ([Chester County summary](https://chescoplanning.org/PIC/pdf/ResourcesGaadtImpactRad.pdf)) |

**Notes for the skill**

- The rupture fire changes over minutes as the outflow decays (t^-1/3 early on), so receptor dose must integrate the time history; a single steady flame over-states long-duration dose and under-states the first 30 s.
- The PIR is a regulatory screening radius for US high-consequence-area siting, not a consequence result; show it beside the modelled distances only.
- Accident data show craters 18 m deep and 15 m wide (30 in line, 9.1 m cover, Kentucky 2014) and up to 152 m long (1986, 146 m fracture), so a rupture can expose and damage any line sharing the crater ([Ramirez-Camacho et al.](https://core.ac.uk/download/237678399.pdf)).

## Key references and datasets

The references below were opened for this review; "read" means text was extracted, "record" means abstract or catalogue only, "gated" means behind a login or download form.

| Reference | Organisation, year | What it gives the skill | Access |
| --- | --- | --- | --- |
| [Assessing risk and modeling a sudden gas release due to gas pipeline ruptures (TAP 607)](https://www.bsee.gov/sites/bsee.gov/files/tap-technical-assessment-program//607aa.pdf) + [appendices](https://www.bsee.gov/sites/bsee.gov/files/tap-technical-assessment-program/607ab.pdf) | SL Ross, SINTEF, Wellflow for MMS, 2009 | Full chain: outflow, Fanneløp plume, R90 boil zone, surface flux lag, dispersion; worked 12/24/36 in cases | read (partly) |
| [Subsea gas release report, executive summary](https://www.havtil.no/contentassets/8df08ba51995445daaf734a50dbef419/subsea-gas-release-report---executive-summary.pdf) | SINTEF (SURE JIP) for Havtil, 2019 | CFD (VLES, Eulerian-Lagrangian) as reference method; references list | read |
| [Risiko knyttet til gassutslipp under vann](https://kudos.dfo.no/documents/9885/files/9819.pdf) | Preventor for Ptil, 2006 | Jotun and Snorre incident data; four-consultant model comparison | read (partly) |
| Olsen & Skjetne, Current understanding of subsea gas release: a review ([SINTEF record](https://www.sintef.no/en/publications/publication/0198cc504e5a-3170f703-9487-4b78-b636-48e82fd22dac/)) | SINTEF, Can. J. Chem. Eng. 94, 2016 | Physics review | record |
| Huser et al., Subsea gas plumes and dispersion above sea ([record](https://www.sintef.no/en/publications/publication/0198cc8cdfd9-fdd0da4b-3ba3-47f8-80f2-9a1f071e1085/)) | SINTEF, DNV, Gassco, ESREL 2013 | Coupled plume-to-atmosphere method | record |
| [DeepBlow](https://csdms.colorado.edu/csdms_wiki/images/DeepBlow-paper.pdf) | Johansen, SINTEF, 2000 | Deep-water plume: slip, dissolution, hydrates, bent plume | read |
| [TAMOC](https://www.marine.usf.edu/c-image/wp-content/uploads/attachments/socolofsky-amop-2015.pdf) | Socolofsky et al., Texas A&M | Open-source plume suite | read |
| [Nord Stream methane fate](https://elib.dlr.de/209306/1/s41467-024-53780-7.pdf); [Nord Stream emissions](https://eprints.whiterose.ac.uk/id/eprint/217923/1/acp-24-10639-2024.pdf) | Reum et al., Nat. Commun. 2025; Wilson et al., ACP 2024 | Large-rupture validation: depth, footprint, dissolved fraction | read (partly) |
| Bettelini & Fanneløp (1993) ([record](https://acnpsearch.tweb-dev.unibo.it/singlejournalindex/33281805)); Friedl & Fanneløp (2000) ([record](https://bvbvf1.bib-bvb.de/vufind/PrimoRecord/cdi_proquest_miscellaneous_18072381)) | Appl. Ocean Res. | Starting plume; fountain height and width | record — full text needed |
| [Modelling releases of CO2 from buried pipelines](https://www.icheme.org/media/8471/xxv-paper-25.pdf) | Cleaver et al., DNV GL / National Grid, Hazards 25, 2015 | Crater and crater-exit correlations, blanket criterion | read |
| [Crater formation and gas dispersion following buried pipeline ruptures](https://www.cetjournal.it/cet/25/116/046.pdf) | Brasser et al., Gexcon, CET 116, 2025 | EFFECTS crater implementation and validation | read |
| [COOLTRANS dispersion of CO2 from buried pipelines](https://www.icheme.org/media/9161/paper20-hazards-23.pdf) | Allason et al., Hazards 23, 2012 | Test observations: crater size, exit velocity | read |
| [Parallel pipeline interaction](https://www.icheme.org/media/16926/hazards-28-paper-20.pdf) | Acton et al., DNV GL, Hazards 28, 2018 | Battelle crater, puncture jet-fire fluxes | read |
| [Rupture fireballs](https://eprints.whiterose.ac.uk/157369/1/Cowling%20et%20al%202019%20ISFEH9%20Thermal%20Radiation%20Hazards%20from%20Gas%20Pipeline%20Rupture%20Fireballs-k19-131.pdf) | Cowling et al., ISFEH9, 2019 | Full-scale rupture fireball radiation | read |
| [Crater accident survey](https://core.ac.uk/download/237678399.pdf); [probabilistic crater model](https://core.ac.uk/download/195706303.pdf) | Ramirez-Camacho et al.; Amaya-Gomez et al., JNGSE 2018 | 90 / 57 accident crater datasets | read |
| [PolyPiRRaM](https://www.icheme.org/media/27640/hazards-34-paper-155-newton.pdf); [GasPiRRaM](https://www.icheme.org/media/29578/hazards-35-paper-40-newton.pdf) | Newton, HSE, Hazards 34 (2024) and 35 (2025) | Long-pipeline outflow and validation datasets | read |
| [IOGP 434-04](https://idms.iogp.org/Documents/501); [IOGP 434-07](https://idms.iogp.org/Documents/504) | IOGP RADD | Riser and pipeline frequencies; consequence modelling guidance (434-07 dated 2010) | gated |
| Rew, Gallagher & Deaves, Dispersion of subsea releases: review of prediction methodologies (HSE OTH 95 465) ([TSO](https://www.tsoshop.co.uk/product/9780717609918/Dispersion-of-subsea-releases-Review-of-prediction-methodologies-BP)) | HSE, 1995 | Classic method review | not read |
| PLUMERISE ([AIChE 2010 abstract](https://aiche.org/conferences/aiche-spring-meeting-and-global-congress-on-process-safety/2010/proceeding/paper/160b-consequence-modeling-on-subsea-release-using-plumerise-and-numerical-model-0)) | DNV | Boil area and near-surface concentration as source for air dispersion | record |

**To obtain before coding:** IOGP 434-04 v2.00 and 434-07 (licensed), Fanneløp & Sjøen (1980), Friedl & Fanneløp (2000), Engebretsen et al. (1997), Cleaver et al. (2015) appendices as a clean PDF, Cleaver, Cumber & Genillon (2001), HSE OTH 95 465, and the DNV Phast buried-pipeline and GasPipe technical notes.

## Gap analysis vs existing skills

Four v1 items are new physics (pipeline outflow, subsea plume, its deep-water module, crater); oil droplets are a phase 2 model; the rest are input options on skills we already have.

| Need | Current state (ps-source-term v0.1.0, ps-consequence v0.2.0) | Gap | Where it goes | Size |
| --- | --- | --- | --- | --- |
| Long-pipeline transient outflow, double-ended | Isentropic vessel inventory only; spec lists "no long-pipeline transient" | **New model** | ps-source-term: new `pipeline-outflow` skill writing a source\_term 1.0 file | Large |
| Discharge to P\_amb > 1 atm | Throat search and expansion fixed to atmospheric | Option | ps-source-term: `ambient_pressure` or `water_depth` input; expanded state at P\_amb | Small |
| Hydrate / low-temperature flag at the hole | Low-temperature flag (−29 °C) only | Option | ps-source-term QA: hydrate curve check from the fluid package | Small |
| Subsea bubble plume, surfacing lag, boil zone | None | **New model** | ps-consequence: `subsea-buried-release`, subsea mode | Medium |
| Dissolution, hydrates, cross-flow (deep water) | None | **New model** (module) | same skill, deep-water option; flag beyond validity | Medium |
| Crater geometry and crater-exit source | None | **New model** | `subsea-buried-release`, buried mode | Medium |
| Area / low-momentum source dispersion | flash-fire starts from a momentum jet; Gaussian plume with virtual source | Option | flash-fire: area source (sea boil, crater blanket) and buoyant plume rise | Medium |
| Dense-gas dispersion (CO2, heavy gas) | Open item in ps-consequence | Existing gap, now required | flash-fire or a dense-gas skill | Large |
| Gas-fed sea-surface fire | pool-fire takes liquid pool feed only | Option | pool-fire: `gas_fed` mode (diameter, burning flux) | Small |
| Vertical crater jet fire with reduced momentum | jet-fire takes any direction from source term | Option | jet-fire: read crater-exit source (diameter, velocity, direction) | Small |
| Rupture fireball from a pipeline | bleve-fireball sized from vessel contents | Option | bleve-fireball: `rupture_fireball` mode, mass from pipeline-outflow | Small |
| Oil droplets, slick spreading on water | None; rainout covers droplets in air | **New model** (phase 2) | later skill | Large |
| PIR screening and pipe-in-crater flag | None | Report items | `subsea-buried-release` report | Small |

**Contract change.** Introduce a `surface_source 1.0` result: time series of mass flux, composition, temperature, source shape (circle or stadium), area, vertical velocity, density relative to air, and location offset (current drift for subsea, crater centre for buried). flash-fire, jet-fire, pool-fire and bleve-fireball each get a reader for it, the same way they read source\_term and rainout files today, with fingerprints recorded.

## Recommended skill architecture and build plan

Build one source-term skill and one consequence skill with two modes, joined to the existing skills by a new `surface_source` result; this keeps each model testable on its own and reuses the five consequence engines.

&#91;embedded content: proposed model chain · 2 new skills, 1 new contract, 5 reused skills\]

The outflow model is shared by both modes; only the near field differs, and everything downstream of `surface_source` is existing code with one new input.

**Methods to implement (v1)**

| Component | Default method | Cross-check / option |
| --- | --- | --- |
| Pipeline outflow | Newton polytropic analytical model (PolyPiRRaM / GasPiRRaM), real-gas index m from our PR isenthalp, choked cap at the hole | Phast GasPipe / long-pipeline run; Bell-Wilson double exponential; vessel blowdown limit |
| Back-pressure | HEM / Bernoulli to P\_amb = P\_atm + ρgh | Choked-to-subcritical switch reported |
| Subsea plume | Fanneløp integral solution with MMS 2009 coefficients; R90 boil zone; surfacing lag and q(t) ramp | Bounding: boil diameter ± 50 %, 100 % surfacing |
| Deep water | DeepBlow-type dissolution, slip and hydrate checks; trapping by current | Out-of-validity flag beyond \~400 m |
| Crater | Cleaver 2015 / EFFECTS (sand, mixed, clay; puncture position; rupture length) | Battelle-DNV and Gasunie forms; accident regressions |
| Crater exit | Vertical; W\_source = min(W, 3 D\_PS); entrainment η0 or f; momentum retained | Blanket vs free plume (Ri, u10/u\_exit) |
| Rupture fireball | Fireball on early released mass, radiant fraction 0.3 | PIR screening radius |

**Validation cases**

| Case | Data | Check |
| --- | --- | --- |
| Isle of Grain P40 / P61; APIGEC; Norris | Newton 2024 | Outflow vs time |
| MMS 12 / 24 / 36 in cases | BSEE TAP 607 | Rate, rise time, plume radius, LEL distance |
| Jotun 2004, Snorre A 2004 | Ptil 2006 | Boil diameter 80–100 m at \~26–30 kg/s |
| Nord Stream 2022 | Reum 2025, Wilson 2024 | Footprint up to \~0.7 km at \~70 m; \~2–3 % dissolved |
| Frigg 1996 field tests | Johansen 2000 | Plume trapping with dissolution |
| Engebretsen 1997 basin | Kumara & Kim 2018 table | Rise time 4.8 s, fountain 0.30 / 0.65 m |
| COOLTRANS / COSHER craters; Conway, Austin, Devers | Cleaver 2015, Brasser 2025 | Crater L / W / D |
| Spadeadam 48 in rupture fireballs | Cowling 2019 | Flux vs time at 200–750 m |
| Phast runs on the user's licence | DNV Phast | Buried-pipe and long-pipeline cross-check |

**Build plan**

1. Obtain the gated papers listed under Key references and freeze the equations in a method spec (as done for ps-source-term).
2. ps-source-term v0.2: `ambient_pressure` / `water_depth` input and hydrate flag; new `pipeline-outflow` skill with tests against Isle of Grain and APIGEC.
3. ps-consequence: define `surface_source 1.0`; add readers to flash-fire (area source, plume rise), pool-fire (gas-fed), jet-fire (vertical crater jet), bleve-fireball (rupture mode).
4. `subsea-buried-release` buried mode first (better data, onshore demand), then subsea mode, then the deep-water module.
5. Dense-gas dispersion before CO2 cases are released.
6. Phase 2: subsea oil (droplets, slick, fire on water) and buried liquid lines.

**Open decisions for you**

- One combined skill (two modes) or two skills (`subsea-release`, `buried-release`)?
- Is a Python dependency on TAMOC acceptable for the deep-water module, or should we code our own reduced model?
- Which onshore frequency set (EGIG, UKOPA, PHMSA) should drive the default hole classes for buried lines?
