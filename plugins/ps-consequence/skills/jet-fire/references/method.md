# Jet fire - method (ps-consequence 0.1)

## 1. Jet state (from the source term)
At each evaluation time the stagnation pressure P(t) and release rate m(t) are taken from the source-term time series, and the
expanded-jet state is re-created with the source-term engine (same isentrope, regime, HEM / Bernoulli flux, momentum and energy
balance to 1 atm): velocity u_j, density rho_j, temperature, liquid mass fraction. QA: t = 0 values must match the file (1e-6).
Fuel: LHV of the released mixture (inerts and water dilute), stoichiometric air-fuel mass ratio AFR, molar mass MW.

## 2. Flame geometry and SEP - Chamberlain (1987), as given in the TNO Yellow Book (CPR14E, chapter 6)
- D_s = sqrt(4 m / (pi u_j rho_air));  W = 1 / (1 + AFR)  (stoichiometric fuel mass fraction, exact stoichiometry)
- L_B0 = Y D_s, with C_a Y^(5/3) + C_b Y^(2/3) - C_c = 0; C_a = 0.024 (g D_s / u_j^2)^(1/3), C_b = 0.2, C_c = (2.85 / W)^(2/3) (bisection)
- Ri(L) = (g / (D_s^2 u_j^2))^(1/3) L;  r_w = u_w / u_j
- L_B = L_B0 (still air, default) or L_B0 (0.51 exp(-0.4 u_w) + 0.49) with the wind length correction switched on
- flame direction = unit(u_j j + u_w w) (vector-sum tilt, API 521-style); alpha = angle between hole axis j and flame axis
- lift-off b = L_B sin(K alpha) / sin(alpha) (= K L_B for alpha -> 0), K = 0.185 exp(-20 r_w) + 0.015
- R_L = sqrt(L_B^2 - b^2 sin^2 alpha) - b cos alpha; frustum base on the hole axis at distance b
- W1 = D_s (13.5 exp(-6 r_w) + 1.5) (1 - (1 - sqrt(rho_air / rho_j) / 15) exp(-70 Ri(D_s) C' r_w)), C' = 1000 exp(-100 r_w) + 0.8
  (still air: W1 = expanded jet diameter)
- W2 = L_B (0.18 exp(-1.5 r_w) + 0.31) (1 - 0.47 exp(-25 r_w))
- A = pi/4 (W1^2 + W2^2) + pi/2 (W1 + W2) sqrt(R_L^2 + ((W2 - W1)/2)^2)
- F_s = 0.21 exp(-0.00323 u_j) + 0.11;  SEP = F_s m LHV / A, capped at 400 kW/m2 (default)

Not used (sign convention not verified): the (theta_jv - 90) terms of the Yellow Book flame-length and tilt relations; the
tilt is the vector sum instead (small for high-momentum jets).

## 3. Liquid-dominated two-phase / liquid jets - Cook modifications (as described in RIVM report 620550005, 2012)
Applied when the liquid mass fraction at the orifice >= two_phase_threshold (default 0.5):
- flame mass = min(release - rained-out mass, 3 x flashed vapour); rainout from the rainout file if given
- F_s x min((MW/21)^0.5, 1.69) for MW > 21
- lift-off b = 0.015 L_B for horizontal jets

## 4. Radiation
Numerical view factor of the frustum: 40 x 48 lateral patches + end caps (24 x 32 for time series and contours).
q = SEP sum tau_i cos(theta_s) cos(theta_t) dA / (pi d^2) over patches facing the target and above grade; maximum-oriented
target = magnitude of the vector sum. q <= SEP; targets inside the flame receive SEP.
Transmissivity per patch: tau = min(1, 2.02 (P_w X)^-0.09) (CCPS), P_w = RH p_sat,water(T_a) (Magnus).
QA: numerical vs analytical view factor of a vertical cylinder (Mudan / SFPE) within 2 %.

## 5. Distances, contours, receptors
- Downstream / upstream: flux along the horizontal line through the release point in the flame direction at receptor height;
  farthest crossing of each level (log interpolation).
- Contours: 81 x 81 grid at receptor height; lines with contourpy; largest half-width from the flame-direction line.
- GeoJSON in local E/N (m), or WGS84 when an origin lat/lon is given (equirectangular, fine within a few km); KML when an origin is given.

## 6. Time series, dose and lethality
Time grid: up to max_points equally spaced points over the release plus ESD / BDV events. Dose = integral q^(4/3) dt over
[t_ignition, t_ignition + t_exposure] with the time-varying flux (q in W/m2). tdu = dose / 1000^(4/3).
Probits (unprotected): TNO Green Book Pr = -36.38 + 2.56 ln(dose); Eisenberg Pr = -14.9 + 2.56 ln(dose / 1e4).

## 7. Cross-checks reported
Flame length vs L = 0.00326 Q^0.478 (Q in W, API 521-type) and the Lowesmith correlation 2.8893 Q^0.3728 (Q in MW).

## 8. Limitations
Flame shape correlations are for gas jets (Chamberlain) and liquid-dominated jets via Cook's rules; buoyancy not included
in the tilt; no ground interaction / impingement; no obstacles, shielding or reflection; wind direction only tilts the flame.
