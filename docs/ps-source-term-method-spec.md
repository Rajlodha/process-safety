# Method specification - ps-source-term v0.1.0 (engine ps_source 0.1.0, schema 1.0)

## 1. Fluid and properties
- Components from the shared component registry (aliases, safety data, sources). Thermodynamics: Peng-Robinson EOS
  (thermo PRMIX), binary interaction parameters from the ChemSep PR databank (missing pairs = 0, reported).
- Phase equilibrium: up to gas + hydrocarbon liquid + free water (FlashVLN). Specified-entropy / enthalpy flashes are
  re-flashed at the resulting (T, P) so phases are labelled by stability analysis; bisection on T is the fallback;
  pure components inside the two-phase dome use the lever rule between saturated liquid and vapour.
- Bulk density: rho_mix = 1 / sum(w_k / rho_k); gas phase from EOS, liquid phases from correlations (PR liquid density
  is typically 5-15 % low). Liquid viscosity, conductivity, surface tension from correlations.

## 2. Inventory isentrope
The stagnation state (P0, T0) defines the molar entropy s0. States on the isentrope are tabulated on 90 log-spaced
pressures from P0 to atmospheric and interpolated with monotone cubic (PCHIP) splines in ln P:
T(P), rho_mix(P), h(P), liquid mass fraction(P).
Isolated inventory (after ESD): homogeneous, adiabatic, reversible - the stagnation state stays on this isentrope and
P is found from rho = m / V.

## 3. Discharge
Regime from the liquid mass fraction at stagnation: gas (< 1 wt% liquid, e.g. traces of free water), liquid
(single liquid phase), otherwise two-phase.
- Gas and two-phase - homogeneous equilibrium model (HEM): G = max over Pt of rho(Pt) * sqrt(2 (h0 - h(Pt))),
  Pt between atmospheric and stagnation along the isentrope. Interior maximum = choked. G is tabulated once per
  isentrope (error < 1e-4 vs direct evaluation). Mass rate = Cd * A * G.
- Liquid - Bernoulli, non-flashing orifice (default): G = sqrt(2 rho_l (P0 + rho_l g h_liq - P_atm)).
  Option `liquid_model: hem` uses HEM instead.
- Cross-checks reported in QA: gas - ideal-gas orifice formula with real Z and isentropic exponent at stagnation
  (limit 5 %); two-phase - API 520 Annex C / Leung omega method on the same isentrope (limit 25 %).

## 4. Time history
- 0 <= t < t_ESD: stagnation held at (P0, T0) (inventory fed); constant rate.
- t >= t_ESD: dm/dt = -(m_hole + m_BDV); explicit midpoint (RK2); step <= 1 % of inventory and <= 30 s, with steps
  aligned to averaging-window ends and the BDV opening time.
- BDV: orifice area, Cd (default 0.85), HEM flux from the same stagnation state, after its opening time and isolation.
- End: P < end_P_barg, or hole rate < end_rate_kg_s, or t > end_t_max_s.
- Representative rates: time-weighted averages of the hole rate over the user windows (default 0-20 s).
- QA: mass-balance closure m0 - released(isolated) - m_end (limit 1e-3 of m0).

## 5. Expanded (pseudo-source) state at atmospheric pressure
Choked flow: u_e = u_t + (P_t - P_a) / (rho_t u_t) (momentum); h_e = h0 - u_e^2 / 2 (energy); state from a PH flash at
P_a; d_e = sqrt(4 m / (pi rho_e u_e)). Subsonic: u_e = u_t. Liquid (Bernoulli): orifice velocity kept, isenthalpic
flash at P_a for temperature and flash fraction. No air entrainment.

## 6. Pool basis
Weathered liquid after an adiabatic flash from (P0, T0) to atmospheric: composition, flash fraction, pool temperature
(= its bubble point at 1 atm). Free water is reported separately. Rainout is not modelled in v1.

## 7. Phase envelope (report only)
Dew and bubble temperatures on a log pressure grid to 1.2 P0; water-free basis when free water is present, with the
wet dew point at P0 marked.

## 8. Defaults (data/defaults.yaml)
Holes 5 / 25 / 100 mm (+ full bore if pipe ID given); Cd gas 0.85, two-phase 0.85, liquid 0.61; ESD 30 s; no BDV;
end 0.5 barg / 0.1 kg/s / 3600 s; averaging window 0-20 s; liquid model Bernoulli; low-temperature flag -29 C.

## 9. Limitations (v1)
No heat transfer to the inventory (fire case, wall heat), no rainout or droplet model, no long-pipeline transient
(Bell / Wilson), no solid CO2, no composition change of a two-phase vessel inventory during blowdown (homogeneous
contents), no stratified vessel model for liquid-space leaks (the released phase is treated as the whole inventory).

## 10. Verification (tests/test_source_term.py)
Ideal-gas choked flux (N2, < 0.5 %), analytical ideal-gas adiabatic blowdown (N2, < 1.5 %), Bernoulli (water, exact),
HEM vs omega (saturated propane, < 10 %), tabulated vs direct flux (< 1e-4), mass balance, BDV effect, window averages,
input validation, Excel round trip, byte-identical JSON and HTML for identical input.
