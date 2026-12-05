# AstDyn manual audit A3 — ch. 08, 09, 10, 12, 13, 14, 15

Code: astdyn @ 0ca1a7d. Paths relative to `astdyn/` unless noted; bridge = `IOccultCalc-app/bridge/src/ioccultcalc_bridge.cpp`.
Measurements I ran (pure-Python replicas of the coded coefficients/formulas, in `scratchpad/manual_audit/a3/`):
`rkf78_check.py` (RKF78 tableau), `split_order.py` (SABA4, AAS), `grkn_order.py` (GRKN), `gauss_sim.py` (GaussIOD units), `deflection.py` (Residuals.cpp deflection).

## Ch. 08 Numerical integration (`08_numerical_integration.tex`)

- `:30 \subsection{Phylogenetic Tree}` — TO FIX. "RKF78 / DOPRI54": no DOPRI in the production integrators (`IntegratorType` users: AstDynEngine.cpp:83-97, bridge:117-140); a Dormand-Prince exists only as `OrbFitDPIntegrator` (include/astdyn/propagation/OrbFitIntegrator.hpp:16). Replace with "RKF78".
- `:67 \subsection{Integration Modes}` — TO FIX. Cowell is what ForceField does (ForceField.cpp:55-93). **Encke is not implemented**: the word does not appear anywhere in src/ or include/. MultiBodyPropagator exists (MultiBodyPropagator.cpp:21,127). Delete the Encke item.
- `:81 RK4` — CORRECT (Integrator.cpp:27-39).
- `:127 RKF78` — TO FIX (coefficients CORRECT, control logic described wrongly).
  - Coefficients Integrator.cpp:100-140 = Fehlberg 7(8). Measured: row sums = c, b7 satisfies order conditions to k=7, b8 to k=8; Kepler test observed order 6.90 (b7) and 8.36 (b8).
  - Code accepts y8 (local extrapolation, Integrator.cpp:189), so the propagated solution is 8th order.
  - Error: `max_i |y8_i−y7_i| / max(|y_i|,|y8_i|,1)` (Integrator.cpp:167-174), not the norm formula.
  - New step: `0.9 h (tol/err)^{1/8}`, clamped only to [h_min,h_max] (line 195). There is **no 0.2–6.0 ratio limit** in RKF78 (that limit is in Radau, RadauIntegrator.cpp:276-281). At h = h_min the step is accepted even when err > tol (lines 182-189).
  - Defaults: tol 1e-12, h_min 1e-6 d, h_max 100 d (Integrator.hpp:226-229). The app default step is 0.1 d (bridge:802-804). In `integrate_at` (dense output) the step is capped at 2 d for the cubic Hermite interpolation (Integrator.cpp:313-371).
  - Replace line 5 of the algorithm with `\STATE $\epsilon \gets \max_i |y_{8,i}-y_{7,i}| / \max(|y_{n,i}|,|y_{8,i}|,1)$` and remove "$0.2 \leq h_{new}/h_{old} \leq 6.0$". Change "Order: 7 (with 8th-order error estimate)" to "Order 8 propagated (local extrapolation), 7th-order embedded solution used for the error estimate; 13 evaluations per attempted step".
- `:204 Radau IIA (15th order)` — TO FIX (the manual describes a different method).
  - Code: **3-stage Radau IIA, order 5**, nodes (4∓√6)/10 and 1 (RadauIntegrator.cpp:26-42, .hpp:109-114).
  - Error estimate by step doubling (Richardson), with b_hat no longer used (cpp:44-48). Step factor `0.9 (tol/err)^{1/6}` clamped to [0.2, 6] (cpp:276-281).
  - Simplified Newton with one LU per stage. The Jacobian (analytic or finite-difference) is refreshed every 10 steps (cpp:200-203). max_newton_iter defaults to 7, clamped to [2,10] (.hpp:58, cpp:74). Newton tolerance is max(0.1·tol, 1e-11) (cpp ~365).
  - The 8 nodes, "4 iterations" and "≈6× speedup" are not in the code; the speedup is NOT VERIFIABLE. The header comments (RadauIntegrator.hpp:3,25-37; .cpp:3) still say "15th order" and contradict the code.
  - Replace the title with `\subsection{Radau IIA (3 stages, order 5)}`, and replace the c-vector with `c = [(4-\sqrt6)/10,\ (4+\sqrt6)/10,\ 1]`.
- `:285 Gauss-Legendre (8th order)` — TO FIX. Code: **3 stages, order 6**, c = 1/2∓√15/10 and 1/2 (GaussIntegrator.cpp:23-39).
  - Picard (fixed-point) iteration runs up to a hard-coded 50 iterations (cpp:238). `max_newton_iter` is clamped to [3,8] (cpp:56) but is not used in that loop.
  - **No energy-based control**: `compute_energy` (cpp:289) is never called. The step is multiplied by 1.25 if fewer than 5 iterations and by 0.8 if more than 15, then clamped to min(h_max, 2·h0·r^1.5) (cpp:98-107). There is no local error control.
  - Remove the energy lines of the algorithm and the 4-point c-values. "ΔE/E<1e-15 over millennia" is NOT VERIFIABLE.
- `:351 AAS` — TO FIX.
  - Code: Yoshida 4th-order triple jump, D-K-D-K-D-K-D, 3 force evaluations per step (AASIntegrator.cpp:28-34,165).
  - Step size: `ds = precision/sqrt(ρ_H)` with ρ_H = max_i 2GM_i/r_i³ (+ a J2 term), harmonic mean of the start and predicted-end values, capped to T_local/20 and [1e-8,100] d, and to 1 min inside 2 R_sun (cpp:79-91,172-200).
  - This is a state-dependent variable step. It is not a Hamiltonian Sundman transformation and not Wisdom-Holman, and there is no embedded "4(2)" estimate. Measured order (Kepler e=0.5): 4.0. Default precision 1e-4 (AstDynEngine.hpp:56).
  - Replace the "Theoretical Basis"/"Algorithm" text with the above. Change "Symplectic: Yes" to "symplectic per step; with a variable step, only approximately".
- `:377 SABA4` — TO FIX. The coded scheme (saba4_integrator.cpp:15-28,88-105) is **2nd order** (measured 2.00). AstDynEngine refuses it (AstDynEngine.cpp:87-95), but it is still reachable (code error 2). It uses 6 evaluations per step (4 kicks + 2 for SABA2), not 7.
  - The sub-subsection "Optimizations for Long-Term Propagation", placed under SABA4, describes the Gauss integrator and is false (see above). Delete it.
  - Mark SABA4 "not supported".
- `:428 GRKN` — TO FIX. The RKN6(4)6FM tableau is CORRECT (GRKNIntegrator.hpp:1-13,79-120; measured order 6.0 and 4.2). However:
  - Forces are evaluated with velocity = 0 (GRKNIntegrator.cpp:75-77), so velocity-dependent terms (the PPN term, ForceField.cpp:137-148) are wrong. The sentence "handles velocity-dependent perturbations via specialized stages" is false.
  - 6 evaluations per step; FSAL is not exploited (cpp:71-79).
  - The STM uses only the central-body Hessian (+J2) (cpp:85-127,129-156).
- `:449 RKF78 vs AAS (Haumea 0.2 s)` — NOT VERIFIABLE (not reproduced).
- `:460 Table` — TO FIX. Order/evaluations from the code: RK4 4/4, RKF78 8(7)/13, Radau 5/3 stages × Newton, Gauss 6/3 stages × Picard, AAS 4/3, SABA4 2 (defective)/6, GRKN 6(4)/6. The star ratings are NOT VERIFIABLE.
- `:485 Selection` — TO FIX: remove SABA4. "Radau15" → "Radau IIA (order 5)".
- `:508 Benchmark (17030 Sierks)` — NOT VERIFIABLE. The repo holds a different measured table, docs/integratori.md:163-172 (e.g. RKF78 21.9 ms over 3650 d, SABA4 79.5 s); I did not re-run it.
- `:532 Common interface` — CORRECT (Integrator.hpp:64ff, statistics() :132).
- `:550 Usage examples` — TO FIX.
  - RKF78: the constructor is CORRECT, but "tolerance [AU]" is wrong: it is a mixed relative/absolute dimensionless tolerance.
  - Radau and Gauss: signatures CORRECT (.hpp:54-58, :46-50).
  - AAS example `AASIntegrator aas(1e-12,{mu_sun})`: 1e-12 is the step metric, not an accuracy. At 2.7 AU it gives ds ≈ 1.8e-10 d (formula at cpp:181), so use ~1e-4.
  - SABA4 example: unsupported.
- `:628 Summary` — TO FIX: "Five core integrators" followed by six names. Also drop "Radau15 highest accuracy".

## Ch. 09 Orbit propagation

- `:4,:18 Intro/Problem formulation` — CORRECT. Units AU, AU/d, MJD TDB (Propagator.cpp:44-49).
- `:67 Central body` — TO FIX. "$0.295912208286$ AU$^3$/day$^2$" is wrong by 10³. The code uses GMS = k² (Constants.hpp:104,251-252; PropagatorSettings.hpp:34). Replace with `$\mu_\odot = k^2 = 2.959122082855911\times10^{-4}$ AU$^3$/day$^2$ ($k=0.01720209895$)`.
- `:77 Planetary perturbations` — formula CORRECT (ForceField.cpp:121-127). The bodies are 8 planets + Moon (:107-114).
  - TO FIX the sources list: only the JPL DE441 provider is used. VSOP87 is disabled (PlanetaryEphemeris.cpp:7,25) and there is no Keplerian fallback. Without a provider the perturbations are silently skipped (ForceField.cpp:98).
- `:94 PPN` — formula CORRECT (ForceField.cpp:137-148, β=γ=1 by default, PropagatorSettings.hpp:36-38). TO FIX wording: it is the single-body (Sun) PPN term, not EIH. The "~1e-10 m/s²" figure is NOT VERIFIABLE (not computed).
- `:110 SRP` — OBSOLETE: no SRP anywhere in src/. Note that `include_yarkovsky`/`yarkovsky_a2` are parsed but never applied (code error 10).
- `:125 Asteroid perturbations` — CORRECT. GM in AsteroidPerturbations.cpp:129-132 is 62.628889, 13.665878 and 17.288233 km³/s². With G = 6.6743e-11 I get 9.384e20, 2.048e20 and 2.590e20 kg, which match the manual. Suggest adding that the default set is Pluto + 16 most massive (loadAstDynDefaultSet).
- `:142 Frames` — CORRECT. Heliocentric ECLIPJ2000 is the default (PropagatorSettings.hpp:42); a barycentric option exists (:49, ForceField.cpp:63-67).
- `:153 Frame transformation` — CORRECT: ε = 84381.448″ = 23.4392911° (Constants.hpp:141, ReferenceFrame.hpp:201-204).
- `:169 Choosing step` — TO FIX: no DOPRI54 and no automatic h0 estimate; the initial step is user-given (bridge default 0.1 d). The typical step sizes are NOT VERIFIABLE.
- `:185 Tolerance` — TO FIX: there is a single mixed tolerance on all six components (Integrator.cpp:167-174) and no separate velocity tolerance. The arithmetic "1e-12 AU ≈ 15 cm" is correct.
- `:196 Output points / algorithm` — TO FIX. The ATOL+RTOL/ε^{-1/q} loop matches GRKN (GRKNIntegrator.cpp:39-58), not the default RKF78. Dense output means cubic Hermite with the step capped at 2 d (Integrator.cpp:313-371).
- `:238/:256 Propagation examples` — CORRECT API (Propagator.hpp:69-89).
- `:269 STM` — TO FIX: the OD STM uses a dedicated RKF78 (0.1 d, 1e-11) (StateTransitionMatrix.cpp:26-31), not GRKN.
- `:309 Example 2` — TO FIX: `get_planet_state` and `time::Duration` do not exist in include/ (use `TimeDuration`, `PlanetaryEphemeris::getState`).
- `:336 Force-model table` — advice, NOT VERIFIABLE.
- `:357 Adaptive vs fixed` — TO FIX: there is no DOPRI54 or Leapfrog.
- `:373 Parallelization` — OBSOLETE API (`Propagator prop(forces)`, `prop.propagate(...)`).
- `:392/:410 Validation` — generic. "<1 km / <100 km" is NOT VERIFIABLE.
- `:431 Summary` — TO FIX: remove "DOPRI54".

## Ch. 10 State transition matrix

- `:8–:60 Foundations` — CORRECT (generic).
- `:75 Two-body Jacobian` — CORRECT (same as GRKNIntegrator.cpp:85-90).
- `:102 N-body` — CORRECT. Only the direct-term partial is added (StateTransitionMatrix.cpp:322-342).
- `:118 GR partials` — TO FIX, typo in ∂a/∂v: `-2v\mathbf{r}\mathbf{v}^T` → `-2\mathbf{r}\mathbf{v}^T`. Also state that the default analytic Jacobian has **no GR terms and ∂a/∂v = 0** (StateTransitionMatrix.cpp:298-342; ForceField.cpp:180-186). The full Jacobian is only available with `use_numerical_jacobian` (central differences, :277-296), which defaults to false (StateTransitionMatrix.hpp:226).
- `:140 SRP partial` — OBSOLETE (no SRP).
- `:156/:166 Augmented state` — CORRECT (42 equations). Note that in StateTransitionMatrix vec(Φ) is **row-major**, y[6+6i+j] = Φ(i,j) (cpp:102-105,145-148); GRKN uses an Eigen column-major Map (GRKN.cpp:30).
- `:181 GRKN implementation` — TO FIX: "primary way" is false (the OD path uses RKF78, see above). The GRKN STM ignores the planetary partials. The constructor in the listing matches GRKNIntegrator.hpp:38-45.
- `:219 Cost table` — NOT VERIFIABLE.
- `:238–:340 Applications, analytic/numerical STM, stability` — generic, CORRECT as theory. Relinearisation, element-STM and KS regularisation are not implemented.
- `:387 Target tracking` — OBSOLETE API (`ForceModel`, `enable_stm`, `propagate_with_stm(y0,t0,tf)`). The real call is `StateTransitionMatrix<Frame>::propagate_with_stm(initial, target)` (.hpp:196).
- `:434 Observation planning` — TO FIX. `sigma_ra = P(0,0)/(r cosδ)` divides a variance (it needs sqrt), and it uses a heliocentric rather than topocentric r.
- `:463 Parameter sensitivity` — not implemented (the STM state is 42 elements only).
- `:497 Linear covariance` — CORRECT: `CovariancePropagator::make`, `propagate_with_covariance(…, process_noise)`, symmetric finite differences with ΔPOS 1e-6 AU and ΔVEL 1e-9 AU/d (propagation/CovariancePropagator.hpp:5-6,20-38).
- `:535 Monte Carlo` — CORRECT: LLT Cholesky (MonteCarloUncertainty.cpp:25), OpenMP (:88), API names (.hpp:33-53).

## Ch. 12 Observations

- `:19 Optical` — CORRECT. The precision ranges are NOT VERIFIABLE.
- `:42 Radar`, `:69 Spacecraft` — OBSOLETE for the fit: radar types are declared (Observation.hpp:35-36), but DifferentialCorrector fits only `OpticalObservation` (DifferentialCorrector.hpp:103).
- `:81 Coordinate transformation` — CORRECT in substance. The code works heliocentric in GCRF: object propagated in ECLIPJ2000 and rotated (Residuals.cpp:100-101); observer = heliocentric Earth + site (Residuals.cpp:256-273).
- `:92 Spherical` — CORRECT (Residuals.cpp:248-249).
- `:106 Light time` — TO FIX the details.
  - Fit residuals: at most 5 iterations, tolerance 1e-8 s, topocentric ρ, linear back-extrapolation r−vτ plus Sun barycentric motion (Residuals.cpp:104-137).
  - Predictions: 5 fixed iterations with full re-propagation (Astrometry.cpp:204-209).
  - The listing uses non-existent API (`propagator.propagate`, `get_position<GCRF>("Earth")`).
- `:138 Aberration` — CORRECT as first order. The code uses the full relativistic form (AstrometricCorrections.cpp:10-28; Residuals.cpp:236-246). Add: OD fits use astrometric positions with **aberration off** (AstDynEngine.hpp:241-243).
- `:150 Refraction` — CORRECT as background; not modelled in the code (no "refraction" in src/).
- `:177 Observatory codes` — TO FIX the example and format. The parser expects: code (cols 1-3), east longitude in degrees (5-13), ρcosφ′ (14-21), ρsinφ′ (22-30), name (31-) (ObservatoryDatabase.cpp:96-111). Built-in 703 = 249.20611°, 0.77071, 0.63098 (:161). Replacement: `703  249.20611  0.77071 +0.63098  Catalina Sky Survey` with "Format: code, east longitude (deg), ρcosφ′, ρsinφ′, name". Note that the built-in 703 and G96 entries share the same ρ values (:156,:161); check them against the MPC list.
- `:197 Geocentric position` — CORRECT for geodetic input. For MPC codes the code uses r = a(ρcosφ′cosλ, ρcosφ′sinλ, ρsinφ′) directly, with a = WGS84 (ObservatoryDatabase.cpp:31-38); add this.
- `:216 Rotation` — TO FIX. The code uses [ITRF] = W·R(ERA)·Q(t), with Q from IAU 2006/**2000B** and W = identity (CelestialToTerrestrial.cpp:83,148-159). It uses ERA/CIO, not GAST, and no polar motion.
- `:237 Polar motion` — TO FIX: not applied (identity, :148-150).
- `:249 UT1-UTC` — CORRECT with an addition. It reads IERS finals (TimeScale.cpp:196-270). Without a file it falls back to 6 built-in values (2020–2025) with the last value held afterwards (:205-211,290-296).
- `:261 Precession/nutation` — TO FIX: the "simplified, ignore nutation" text does not apply; the site rotation uses the full 2006/2000B (ObservatoryDatabase.cpp:49-58).
- `:271 80-column` — TO FIX the columns per MPCReader.cpp:58-97: 1-12 designation; 13 discovery `*`; 14 note1; 15 note2; 16-32 date; 33-44 RA; 45-56 Dec; 66-70 mag; 71 band; 72 catalogue; 78-80 station.
- `:293 ADES` — OBSOLETE: there is no ADES reader. The available readers are MPCReader, RWOReader and GaiaSSOReader (src/observations/).
- `:329 Weights` — CORRECT, w = 1/σ²; the RA σ is projected by cosδ (Residuals.cpp:176-186).
- `:346 Empirical table` — TO FIX. The code default is σ = 0.5″ for MPC records without σ (MPCReader.cpp:100-101), plus:
  - Vereš-2017 nightly deweighting: σ·√(N/4) for more than 4 observations per station per night (NightlyDeweighting.cpp:24-37, .hpp:14);
  - a per-station factor √(median z²/0.4549) (StationWeights.cpp:14,24-40).
- `:367 Downweighting outliers` — TO FIX. The code does **not** downweight; it rejects. An observation is flagged if |ζ_RA| or |ζ_Dec| > k, where k ramps from 10 to 3 over 3 iterations, and is then excluded from the normal equations (DifferentialCorrector.hpp:33-41,190-205; Residuals.hpp:69-71). The Gaussian factor shown is also not "Huber".
- `:379–:419 Partials` — formulas CORRECT. Note that the code's RA row is ∂(α cosδ) (StateTransitionMatrix.cpp:386-398), so the listing should multiply row 0 by cosδ.
- `:451–:480 Data quality` — generic, NOT VERIFIABLE.
- `:494 Loading MPC` — TO FIX: the header is `astdyn/observations/MPCReader.hpp`, class `MPCReader` (:44); `MPCObservation.hpp` does not exist.

## Ch. 13 Initial orbit

- `:18,:26` — CORRECT (GaussIOD.cpp:252-260).
- `:51–:79 Gauss method/algorithm` — TO FIX. The code:
  - truncates f = 1−uτ²/2, g = τ−uτ³/6 (GaussIOD.cpp:291-295);
  - starts from ρ₂ = 1 AU (:281), not |R₂|;
  - solves the classical D-matrix linear system each iteration (:284-312); there is no 8th-degree polynomial;
  - uses tolerance 1e-8 AU and at most 50 iterations (GaussIOD.hpp:39-40), with triplet separation ≥1 d and arc ≤60 d (:41-42);
  - computes v₂ = (f₁r₃−f₃r₁)/(f₁g₃−f₃g₁) (cpp:176-188);
  - never reads `use_light_time` (no reference in the .cpp).
  - **Code error 1.**
- `:101 Implementation listing` — OBSOLETE API. The real call is `GaussIOD(ephem).compute(obs)` (AstDynEngine.cpp:253).
- `:176 Laplace` — CORRECT that it exists: OrbFitIOD uses `orbfit::laplace_iod` for arcs under 2 d and Gauss otherwise (OrbFitIOD.cpp:73-80). GoodingIOD also exists (GoodingIOD.cpp).
- `:198,:209 Admissible region, constrained LS` — the word "admissible" appears only in ODSmartPolicy.hpp; neither method is implemented as described.
- `:221/:232 Quality numbers` — NOT VERIFIABLE.
- `:242 Example` — OBSOLETE API (`SpiceInterface`, free `gauss_iod`).

## Ch. 14 Differential correction

- `:16–:47 LS problem` — CORRECT. The code solves (AᵀWA)Δ = AᵀWb by LDLT (DifferentialCorrector.hpp:206-209); the covariance is the unscaled (AᵀWA)⁻¹ (:268-273).
- `:73 Chain rule` — CORRECT (:252, `partial_radec*phi`).
- `:83 Geometric partials` — CORRECT; the RA row is projected by cosδ (see ch. 12).
- `:103 Frame rotation` — CORRECT (StateTransitionMatrix.cpp:401-406). TO FIX "to align with … VSOP87" → "DE441"; VSOP is disabled.
- `:123 Light time in partials` — CORRECT (neglected).
- `:145 Robustness` — TO FIX: **there is no 0.1 AU trust-region clamp**. Instead:
  - backtracking line search on reduced χ²: α halved at most 5 times, α_min = 1e-4 (hpp:39-48,212-229);
  - outlier rejection disabled while RMS ≥ **1000″** (hpp:193). The 100″ rule is in LeastSquaresFitter.cpp:130, which the engine does not use (it is referenced only by src/Makefile and a .bak file).
- `:155 Algorithm` — TO FIX: add the line search and the outlier ramp.
- `:183/:189 Convergence` — TO FIX. The code converges when |Δy| < 1e-12 or |ΔRMS| < 0.001″ in absolute terms (hpp:49,184-188). `convergence_tolerance` (1e-6 AU, :32) is set but never used.
- `:195 Max iterations` — CORRECT, 20 (hpp:31).
- `:206 Weights` — CORRECT. `:221 Huber` — TO FIX: not implemented (rejection only).
- `:236–:262 Covariance` — CORRECT as formulas; the example σ values are NOT VERIFIABLE.
- `:272 Implementation listing` — OBSOLETE API. The real call is `DifferentialCorrector<Frame>::fit(obs, initial_state, settings)` (hpp:103).
- `:362 Pompeja` — NOT VERIFIABLE (RMS 0.658″ etc.). The listing is also wrong: it prints sqrt(cov(0,0)) as σ_a, but the covariance is Cartesian.
- `:450 Troubleshooting` — generic.

## Ch. 15 Residuals

- `:19 Post-fit` — TO FIX: the code multiplies by cos δ_**computed** (Residuals.cpp:171-173), not δ_obs.
- `:37 Normalized` — CORRECT (Residuals.cpp:188-198).
- `:47 Standardized (hat matrix)` — not implemented.
- `:62 RMS` — TO FIX. The code computes RMS = √((Σ(Δα cosδ)² + ΣΔδ²)/(2N)), unweighted (Residuals.cpp:323-325).
- `:82/:92 WRMS, χ²` — CORRECT if m = 2N: dof = 2N−6, WRMS = √(χ²/dof) (:326-332). State that m counts scalar residuals.
- `:113 Max residual` — the code keeps separate maxima for RA and Dec (:319-320).
- `:121–:159 Plots` — generic; not in AstDyn.
- `:165 Threshold` — CORRECT (k ramps 10→3). Flags are recomputed every iteration (Residuals.cpp:84; line search copies them, hpp:219).
- `:175 Chauvenet`, `:183 MAD` — not implemented.
- `:206–:255 Systematics` — generic.
- `:263 Example code/output` — OBSOLETE API and NOT VERIFIABLE output. The real `ResidualAnalysis::analyze_orbit` (ResidualAnalysis.cpp:15-88) computes residuals **without light time** (code error 12).
- `:457 Realistic covariance` — the code does not scale by √χ²_red (hpp:268-273); only per-station σ factors exist.

## Code errors found

1. **GaussIOD.cpp:277-279 — real bug.** `to_eigen_si()` returns metres (frame_algebra.hpp:29; Distance stores m, physics_types.hpp:12-27), but it is divided by `constants::AU` in km (Constants.hpp:99). The observer vectors in the Gauss solver are therefore **1000× too large**, because the code divides by 1.496e8 instead of 1.496e11 m. The ρ values returned from AU via `Distance::from_au` are consistent with that wrong scale, and `radius = R + ρ l` then mixes a correct R with a wrong ρ.
   - Measured with a replica of solve_slant_ranges: true ρ₂ = 1.5727 AU; with ×1 the code math gives 1.5727; with ×1000 it gives 1679.9 AU.
   - Fix: divide by `constants::AU*1000.0`, or use `.x_si()/…` as at :136. The verbose print at :136-138 already uses metres.
   - Impact: `AstDynEngine::initial_orbit_determination` (AstDynEngine.cpp:251-258) and therefore the CLI astdyn_main.cpp:260. The app does not call GaussIOD; OrbFitIOD (OrbFitIOD.cpp:56-58) converts correctly.
2. **SABA4 is 2nd order** (measured; saba4_integrator.cpp:15-28). The engine refuses it (AstDynEngine.cpp:87-95), but the bridge (bridge:133), Astrometry.cpp:191-192 and the app UI (Sources/IOccultCalc/Models/CalculationConfig.swift:7,23) still allow it.
3. **bridge:137 `GRKNIntegrator(step, tol)`** has its arguments swapped against the constructor `(tolerance, initial_step, …)` (GRKNIntegrator.hpp:38-45). With the app defaults this means tolerance = 0.1 and initial step = 1e-12.
4. **bridge:134 `AASIntegrator(tol)`** passes the integration tolerance (default 1e-12) as the AAS step metric.
   - At 2.7 AU this gives ds ≈ 1.8e-10 d (AASIntegrator.cpp:181).
   - The loop stops silently at MAX_INTEGRATION_STEPS = 2e7 (cpp:15,212-216), i.e. after about 0.004 d, and returns a state at t ≠ tf.
   - Derived from the code, not run.
5. **AAS kicks use a stale time.** `symplectic_step` never advances t (AASIntegrator.cpp:144-165), so the planetary positions are evaluated at the step start for all 3 kicks. SABA4 does advance t (saba4_integrator.cpp:95-98).
6. **GRKN problems:**
   - acceleration evaluated with v = 0 (GRKNIntegrator.cpp:75-77), so the velocity-dependent PPN terms are lost;
   - `integrate_at` returns the end-of-step state labelled with the checkpoint time, without interpolation (cpp:189-193, 232-241);
   - the STM is Kepler+J2 only (cpp:85-127).
7. **GaussIntegrator** `integrate`/`integrate_at` `break` when h < h_min and return a state not at tf, with no error (GaussIntegrator.cpp:82-84,175). It has no truncation-error control at all.
8. **Residuals.cpp:229 light deflection** uses denominator 1+cosψ (tan ψ/2) instead of 1−cosψ (cot ψ/2), the same defect fixed today in AstrometricCorrections.
   - Measured with a replica: at ψ = 170° the code gives 46.5 mas against 0.36 mas from eraLd.
   - Latent: off by default (Residuals.hpp:281) and no caller enables it.
9. **ForceField.cpp:162-172 Earth J2 "placeholder".** The formula is radial only, and the equatorial Earth/Sun positions are subtracted from an ecliptic asteroid position when `integrate_in_ecliptic` (the default) is on. It is enabled by default (PropagatorSettings.hpp:39).
10. **Yarkovsky:** `include_yarkovsky`/`yarkovsky_a2` are parsed (Configurator.cpp:47-48) but ForceField never applies them.
11. **DifferentialCorrector:** `convergence_tolerance`, `check_energy_barrier` and `energy_barrier_fraction` are declared but unused (hpp:32,50-51).
12. **ResidualAnalysis.cpp:52-55:** residuals without light time or aberration, inconsistent with the fit.
13. Stale header comments: RadauIntegrator.hpp:3,25-37 ("15th order") and GaussIntegrator.cpp:7-11 ("energy monitoring").
14. **EOP:** polar motion is the identity (CelestialToTerrestrial.cpp:148-150). Without a finals file, ΔUT1 stays frozen at the 2025-01-01 value (TimeScale.cpp:205-211,292-294).

## Numbers in the manual that are not reproducible

- ch08: Radau "≈6× speedup"; Gauss "ΔE/E<1e-15 over millennia"; Haumea "TCA within 0.2 s"; the whole Sierks benchmark table (times and energy drift); the star ratings.
- ch09: μ☉ 0.2959… (wrong, see above); GR "~1e-10 m/s²"; typical step sizes; "<1 km short arcs, <100 km/yr".
- ch10: CPU factors 5–7× and 10–15×.
- ch12: precision ranges, catalogue accuracies, "4–30 min".
- ch13: IOD uncertainty figures.
- ch14: σ_x ~1e-7 AU, σ_v ~1e-9 AU/d; Pompeja output (5 iterations, RMS 0.658″, a/e σ, top residuals).
- ch15: example report (RMS 0.658″, WRMS 0.661, χ²_red 1.02, outliers, histogram).
