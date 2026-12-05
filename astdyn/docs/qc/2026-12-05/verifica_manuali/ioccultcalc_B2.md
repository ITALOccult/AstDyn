# IOccultCalc manual (EN) audit B2: chapters 10-19 and appendices A-C

Scope: `/Users/michelebigi/Development/ASTDYN/IOccultCalc/docs/manual/chapters/10..19` and `appendices/A,B,C`.
Reference code: AstDyn (`IOccultLibrary/astdyn`, HEAD 0ca1a7d), bridge (`IOccultCalc-app/bridge`), Swift app (`IOccultCalc-app/Sources/IOccultCalc`).
Paths are abbreviated: `astdyn/...` = `IOccultLibrary/astdyn/...`, `bridge/...` and `app/...` = `IOccultCalc-app/...`.
Method: I read the code. I made no new runs. The only measurements I cite are in `IOccultLibrary/VALIDAZIONE_ASTDYN_VS_HORIZONS.md`.

## What the current chain does (evidence used below)

- **Planetary positions.** They come from a JPL SPK. The app downloads `de440s.bsp` (app/Views/SettingsView.swift:100,383,392). The bridge loads it through `DE441Provider` (an SPK reader, astdyn/src/ephemeris/DE441Provider.cpp:38-46) and sets it as the global provider (bridge/src/ioccultcalc_bridge.cpp:525-538, 605-624). `PlanetaryEphemeris` throws if no provider is set (astdyn/src/ephemeris/PlanetaryEphemeris.cpp:7-8, 25, 50). **VSOP87 and ELP2000 are not used.** The only VSOP87 code is in `*.cpp.bak` files and comments (`OrbitDetermination.cpp.bak:8,50`), and the code says it is "DISABLED".
- **Stars.** They come from a local SQLite copy of Gaia DR3 (`catalog_type: sqlite_dr3`, bridge:222-231), downloaded from italoccult.it (app/Services/CatalogService.swift:9). The stars along the asteroid track are selected with `query_orbit`, sampled every 0.005 d (astdyn/src/catalog/CatalogIntegration.cpp:334-348). Online ADQL/TAP (gea.esac.esa.int) is used only to fetch the error and correlation model of a single `source_id`, which is then cached in SQLite (GaiaDR3Catalog.cpp:325-450; gaia/gaia_client.cpp:285).
- **Star place.** `Star::predict_at` (GaiaDR3Catalog.cpp:135-167):
  - It does rectilinear 3D space motion from J2016.0 (`GAIA_EPOCH_JD = JD2016`, Constants.hpp:80; 365.25 d/yr, Constants.hpp:74).
  - Distance is 1/parallax, or 1 kpc when parallax ≤ 0. Only the tangential velocity from pmra*/pmdec is used: **no radial velocity, no perspective acceleration**.
  - Parallax is applied by subtracting the observer's barycentric position.
  - Then `evaluate_candidate` applies the Gaia bright-star frame rotation and the solar light deflection (OccultationLogic.cpp:549-583). Annual aberration is applied to the star for the shadow-centre computation (`set_apparent_star`, :189-206).
- **Asteroid.** Geocentric astrometric RA/Dec with light time comes from the AstDyn propagation (`AstrometryReducer::compute_observation`, CatalogIntegration.cpp:202-215). It is fitted with 1-day Chebyshev segments (OccultationLogic.cpp:788-809).
- **Closest approach.** 720 samples of the separation θ(t) and dθ/dt per 1-day segment, then Brent on the sign change of dθ/dt, with tolerance 1.2e-7 d (OccultationLogic.cpp:519-524; ClosestApproachFinder.cpp:300-350; ClosestApproachFinder.hpp:136-139).
- **Fundamental plane.**
  - Axes: `east = (-sinα*, cosα*, 0)`, `north = k × east`. ξ and η are the projections of the geocentric asteroid vector (OccultationLogic.cpp:241-265).
  - Curvature of the motion is handled by a cubic fit of ξ(t) and η(t) (:268-326).
  - The shadow centre is computed on the WGS84 ellipsoid (CelestialToTerrestrial.cpp:178-203). The ground track is the ξ/η line projected with `shadow_point` (OccultationMapper.cpp:35-90).
  - Shadow width = diameter. The 1σ lines are drawn at ±(D/2+σ) (OccultationMapper.cpp:74-86).
- **Diameter and duration.** The diameter is the measured value from `~/.ioccultcalc/database/allnum.db`. If there is none, it is `3431·10^(-0.2H)`, which assumes albedo 0.15 (bridge:236-275, 391-395). Maximum duration = D / v_shadow (bridge:412-415). The shape is a **sphere**.
- **Uncertainty.**
  - The `.eq1` covariance is propagated with a **2nd-order state transition tensor (STT)** (Φ and Ψ, `StateTransitionTensor`, OccultationLogic.cpp:1023-1060).
  - It is projected onto the sky plane (OccultationCovariance.cpp:28-133: bias, second-order C_ξ, skewness κ, nonlinearity index).
  - The Gaia 5-parameter star covariance is added (OccultationLogic.cpp:1268).
  - The output is the 1σ cross-track sigma in km (bridge:451).
  - **No Monte Carlo** in the chain: `MonteCarloUncertainty.cpp` exists but nothing references it outside its own files.
- **Files and formats.**
  - Input: AstDyS `.eq1` (newton.spacedys.com/~astdys2, app/Services/AstDySClient.swift:5; `ioc_parse_eq1`) and the MPC/`.rwo` observations used by the fit.
  - OWC XML: the app only **imports** it, for comparison (app/Models/OWCEvent.swift, Views/OWCCompareView.swift).
  - The Occult4 "occelmnt" XML writer (astdyn/src/io/OccultationXMLIO.cpp) is used only by the CLI `astdyn/tools/ioccultcalc.cpp`.
  - App export: a JSON results document (Views/DashboardView.swift:50,149) and a YAML config (Views/SearchView.swift:319).
  - There is no LaTeX, PDF, IOTA card or KML output in the app. `OccultationMapper::export_kml` exists in AstDyn, but the bridge does not use it.
- **Orbit fit.**
  - The fit runs on the Cartesian state, through the bridge's `ioc_fit_orbit` (bridge) → `AstDynEngine::fit_orbit` → `DifferentialCorrector` (AstDynEngine.hpp:240-280).
  - Settings: max 10 iterations, convergence 1e-6 AU, outlier rejection from 10σ down to 3σ, nightly-batch deweighting σ·√(N/4) for N > 4 (AstDynEngine.hpp:64-74), line search, whitening with the observation covariance (DifferentialCorrector.hpp:125-160, 255-262).
  - Covariance = (AᵀWA)⁻¹ (DifferentialCorrector.hpp:267-272).
- **Integrator RKF78.** 13 stages. The step **advances with the 8th-order solution** `y = y8` (Integrator.cpp:189). Step factor 0.9·(tol/err)^(1/8) (Integrator.cpp:187,195).
- **Kepler solver.** E₀ = M, Newton iteration, tol 1e-12, max 50 iterations (kepler_solver.hpp:39-48; OrbitalElements.hpp:311-313).

---

## Ch. 10 — 10_stellar_astrometry.tex

- `:4 \section{Introduction}`: **NOT VERIFIABLE**. "0.02–0.3 mas" is a Gaia DR3 literature value, not something computed here. It is harmless if a citation is kept.
- `:8 \section{Gaia DR3 Catalog}`: **TO FIX**.
  - Table `:27` lists "Radial velocity": the chain never reads it (no `radial` field in GaiaDR3Catalog.cpp/.hpp). It does read RUWE, the BP/RP magnitudes and the full 5×5 error and correlation model (GaiaDR3Catalog.cpp:39-75).
  - The subsection "Query via TAP/ADQL" (`:34-47`) is **obsolete** for the search: stars come from a local SQLite DR3 catalog (bridge:222-231). TAP is used only per `source_id`, for errors (GaiaDR3Catalog.cpp:418-430).
  - Proposed replacement for `:36` "\ioccultcalc{} queries \gaia{} via Table Access Protocol:" plus the ADQL block: "IOccultCalc searches a local SQLite copy of Gaia DR3 (downloaded from the ITALOccult catalog server) along the asteroid track, sampled every 0.005 d. The Gaia archive (TAP) is queried online only to fetch the full astrometric error and correlation model of a candidate star, which is then cached locally."
- `:49 \section{Proper Motion Correction}`: **TO FIX**.
  - The code does not use Eqs. 10.1–10.2 (linear in α, δ). It propagates rectilinear 3D space motion: position at J2016.0 at distance 1/ϖ, plus the tangential velocity d·(μα*·e_α + μδ·e_δ)·Δt (GaiaDR3Catalog.cpp:135-167).
  - It has no radial-velocity or perspective-acceleration term. The "Rigorous method" bullet list (`:60-65`) is therefore **not implemented**.
  - Note also that `\mu_\alpha/\cos\delta_0` in Eq. 10.1 is right only if μα means μα* (Gaia's pmra is already μα·cosδ). The text should say so.
- `:69 \section{Parallax Correction}`: **TO FIX**. The code does not use the ΔX/D formula. It subtracts the observer's barycentric position from the star's 3D position (GaiaDR3Catalog.cpp:162-163) and passes the Earth position in `evaluate_candidate` (OccultationLogic.cpp:550-554).
  - **Caveat**: the closest-approach search calls `predict_at(t)` **without** the observer, so it uses barycentric directions (ClosestApproachFinder.cpp:74-78), even though its context sets `use_parallax=true` (:306-307). See "Code errors found".
  - Also describe the two further corrections that are applied: solar light deflection and the Gaia bright-star frame rotation (OccultationLogic.cpp:556-581).
- `:81 \section{Star Magnitude and Selection}`: **TO FIX / NOT VERIFIABLE**.
  - The G<16/18/20 guidance is not in the code. The app default is `maxMagStar = 14.0` on Gaia G (CalculationConfig.swift:51), applied in `find_stars_near_segment` (CatalogIntegration.cpp:345).
  - The star counts (1.8 billion, ~1 M with G<12, ~100 M with G<18) are **not verifiable** from this repository.
  - Add the RUWE filter (`maxGaiaRUWE`, default 99, OccultationLogic.cpp:624-629).
- `:97 \section{Summary}`: **TO FIX**. The bullet "TAP/ADQL interface for automated queries" is obsolete, as explained above.

## Ch. 11 — 11_orbit_determination.tex

- `:4 Introduction`, `:8 Observational Equations`: **CORRECT** in principle. The fit is optional in the app (`fitOrbit`, default false, CalculationConfig.swift:72; `ioc_fit_orbit`).
- `:16 \section{Differential Correction}`: **TO FIX**.
  - The code corrects the **Cartesian state**, not orbital elements.
  - It uses a line search, not the full step (DifferentialCorrector.hpp:137-157).
  - It rejects outliers from 10σ down to 3σ, deweights nightly batches (Veres 2017), and uses weights from the observation covariance (whitening).
  - Max iterations = 10 (matches), convergence 1e-6 AU (AstDynEngine.hpp:64-74).
  - Proposed text after the algorithm: "AstDyn solves for the 6-component Cartesian state, with a line search on χ², automatic outlier rejection (10σ→3σ) and night-batch deweighting σ√(N/4) for N>4 observations per night (Vereš et al. 2017)."
- `:49 \section{Covariance Matrix}`: **TO FIX**. The code computes `C = (AᵀWA)⁻¹`, with no σ_obs² factor (DifferentialCorrector.hpp:267-272). With W = diag(1/σᵢ²) the manual's extra factor counts σ² twice.
  - Replace `\mat{C}_{\vect{x}} = \sigma_{\text{obs}}^2 (\mat{H}^T \mat{W} \mat{H})^{-1}` with `\mat{C}_{\vect{x}} = (\mat{H}^T \mat{W} \mat{H})^{-1}`.
- `:61 \section{Summary}`: **NOT VERIFIABLE**. "~10 km … to ~1 km" has no source.

## Ch. 12 — 12_asteroid_shape.tex

- All sections (`:8 Triaxial Ellipsoid`, `:23 Shadow Cross-Section`, `:40 Summary`): **OBSOLETE / not implemented**.
  - The chain has no ellipsoid, DAMIT or SBNDB shape model. A grep for triaxial/DAMIT finds nothing in astdyn/src, include, the bridge or the app.
  - The shadow is a circle of diameter D: measured from allnum.db, or `3431·10^(-0.2H)` (bridge:391-395).
- The Mathilde example and the "10–30%" figure are **not verifiable**.
- The D_eff formula is also dimensionally inconsistent as written: it gives 2√(a²) = 2a for φ=0, θ=0, which is a diameter of 66 km, not the 46 km "pole-on" quoted.
- Suggestion: replace the chapter with one short section, "Asteroid size", describing the measured/H-based diameter and the duration D/v_shadow.

## Ch. 13 — 13_besselian_method.tex

- `:8 \section{Fundamental Plane}`: **CORRECT**. The plane is perpendicular to the star direction, through the geocentre (OccultationLogic.cpp:249-263).
- `:51 \section{Besselian Elements}`: **TO FIX**.
  - (a) In code ξ is **East** and η is **North** (`east = (-sinα*, cosα*, 0)`, `north = k×east`, :255-256). They are not "along / perpendicular to the shadow motion".
  - (b) The motion is not purely linear: a cubic term is fitted (:268-326). The code comment claims about 100 km error at 2 h without it; that figure is not verifiable.
  - (c) The observer formula `\xi_{obs} = \rho\cos\phi\sin(H+\lambda)` is wrong. The inverse used by the code (OccultationLogic.cpp:335-347, unit sphere, geocentric latitude, longitude = substar_lon + atan2(ξ, …)) is equivalent to ξ = ρ cosφ′ sin H and η = ρ(sinφ′ cosδ − cosφ′ sinδ cos H), with H = λ − λ_substar the local hour angle of the star.
  - Replace `\xi_{\text{obs}} &= \rho \cos\phi \sin(H + \lambda)` with `\xi_{\text{obs}} &= \rho \cos\phi' \sin H`, and state that "H is the local hour angle of the star and φ′ the geocentric latitude".
- `:74 \section{Occultation Condition}`: **CORRECT** in principle. The code does not compute per-observer contact times. It reports the maximum duration D/v_shadow and the ground-track limits (OccultationMapper.cpp:74-86).
- `:84 \section{Advantages}`: **TO FIX**. "Linear motion" and "No approximations in geometry" contradict the code, which needs higher-order terms (above). It also uses a spherical Earth in the daylight-track test (`punto_sulla_traccia`, :335) and WGS84 for the centre and the map.
- `:93 Summary`: **TO FIX**, consistent with the above.

## Ch. 14 — 14_uncertainty_propagation.tex

- `:4 Introduction`: **TO FIX**. The chain uses neither Monte Carlo nor probability maps. It uses a 2nd-order STT.
- `:13 \section{State Transition Matrix}`: **TO FIX**, extend it.
  - The code propagates Φ **and** Ψ (`StateTransitionTensor`, OccultationLogic.cpp:1055-1060) with the same force model as the path (:1036-1052).
  - The projection to the sky plane uses the second-order formulas: bias ½tr(B C₀), C_ξ = A C₀ Aᵀ + ½tr(B C₀ B C₀), the third cumulant κ, and the nonlinearity index N (OccultationCovariance.cpp:28-133).
  - The Gaia 5-parameter star covariance is added (OccultationLogic.cpp:1268).
  - The output is the 1σ cross-track sigma (bridge:451). The initial covariance is read from the `.eq1` (bridge:299-322, 382-391).
- `:30 \section{Monte Carlo Sampling}`: **OBSOLETE** for the app. `astdyn/src/propagation/MonteCarloUncertainty.cpp` exists but is not called by the chain.
- `:49 \section{Probability Maps}`: **OBSOLETE**. The map shows only the centre line, the shadow edges and the ±1σ lines (OccultationMapper.cpp:66-86; bridge IOC_PATH_* at ioccultcalc_bridge.h:269-271). "1σ corridor ~20 km" is **not verifiable**.
- `:62 Summary`: **TO FIX**. There are no "real-time updates".

## Ch. 15 — 15_implementation.tex

The whole chapter describes the archived C++ library.

- `:4 Architecture Overview`: **OBSOLETE**. VSOP87D and ELP2000 are not used. The current chain is AstDyn (SPK DE440/sb441) → C bridge → SwiftUI app.
- `:44 Phase 2 Enhancements`:
  - **Aberration**: the snippet `r_geometric + (v_obs/c)·distance` is **OBSOLETE**. The current chain uses light time on the asteroid and differential annual aberration of the star with the Earth's barycentric velocity (OccultationLogic.cpp:196-200).
  - **Cubic spline** and the `CubicSpline` class: **OBSOLETE**. Chebyshev segments are used instead.
  - **OpenMP**: **TO FIX**. AstDyn parallelises over **days** (`#pragma omp parallel for` on 1-day segments, OccultationLogic.cpp:797-835), not over asteroids, and the bridge forces 1 thread because the Gaia SQLite connection is not thread-safe (bridge:365-376).
  - The speedups 3.5×/5.6×/8.2× and "0.5–2.0 km", "10× faster", "<0.1 km" are **not verifiable**.
- `:122 Multi-Format Output System`: **OBSOLETE**. There is no `OutputManager`, LaTeX, PDF or IOTA card in the chain. The current outputs are listed in the evidence section above.
- `:178 Precision Levels`: **OBSOLETE**. The FAST/STANDARD/HIGH/REFERENCE modes do not exist. The app exposes the integrator (RK4, RKF78, SABA4, AAS, Gauss, Radau, GRKN64; default RKF78, step 0.1 d, tol 1e-12), force presets (two-body / planets / complete) and individual switches (CalculationConfig.swift:3-117).
- `:198 API Example`: **OBSOLETE**. These classes no longer exist. The C API is in `bridge/include/ioccultcalc_bridge.h` (e.g. `ioc_parse_eq1`, `ioc_configure_ephemeris`, `ioc_predict_occultation_v2`, `ioc_compute_shadow_path_full`).
- `:236 Performance Optimization`, `:245 Summary`: **OBSOLETE**. There is no SIMD VSOP. The "0.3–10 km" accuracies are not verifiable. The URL `github.com/yourusername` is a placeholder.

## Ch. 16 — 16_validation.tex

- `:4 Validation Strategy`: **TO FIX**. Replace with the real validation in `IOccultLibrary/VALIDAZIONE_ASTDYN_VS_HORIZONS.md`:
  - With JPL starting elements, AstDyn matches Horizons astrometric positions to 0.00–0.26 mas over ±180 d on six asteroids (Bennu up to 1.85 mas).
  - Occultation of (9091) on 2026-12-25: 1563.9 km versus 1563.6 km from an independent Python computation.
- `:14 VSOP87 vs. JPL DE441`: **OBSOLETE** (VSOP87 is not used) and **not verifiable**.
- `:38 (87) Sylvia`, `:58 Numerical Integration Accuracy` (RK4, DOPRI853, which does not exist in AstDyn), `:80 Orbit Determination Test`, `:93 Steve Preston Validation`, `:148 Large-Scale Test` (Hygiea 2026-01-09), `:195 Performance Benchmarks` (VSOP, ELP, TAP timings), `:217 Comparison with Existing Software`, `:235 Summary`: all **NOT VERIFIABLE** (no data, script or log in the repository) and partly **OBSOLETE** (VSOP, ELP, TAP, Monte Carlo).
  - Note: the Bamberga 2023-12-14 table gives `CA Distance 0.312"` alongside a shadow width of 73 km. These numbers cannot be traced to any source.

## Ch. 17 — 17_database_system.tex

- `:6 Overview`, `:38 Database Schema`, `:65 Filtering System`, `:88 Performance`, `:109 Implementation` (`src/asteroid_database.cpp`, `AsteroidDatabase`, `DataManager`): **OBSOLETE**. That schema and those classes are not in the current chain.
  - Today: orbits are AstDyS `.eq1` files per asteroid, plus local overrides `<number>.local.json` (app/Models/AsteroidStore.swift:4-10).
  - Diameters come from `~/.ioccultcalc/database/allnum.db`, table `allnum_asteroids` with columns `number, diameter_km, diameter_sigma_km, diameter_source` (bridge:236-275).
  - Filters: min diameter 5 km and max diameter (CalculationConfig.swift:62-63; OccultationLogic.cpp:951-955).
  - The NEA/MBA/Trojan/TNO groups and the query timings are **not verifiable**.
- `:16 Data Sources`: **TO FIX**.
  - The AstDyS URL in use is `https://newton.spacedys.com/~astdys2` (AstDySClient.swift:5), not `/astdys/`.
  - MPCORB is not used for orbits.
  - Optional JPL Horizons starting elements (`useJPLOrbit`, CalculationConfig.swift:74-82; `ioc_horizons_elements`).

## Ch. 18 — 18_performance_optimization.tex

- All sections are **OBSOLETE** or **NOT VERIFIABLE**:
  - The Earth position cache, `getEarthPositionWithCorrections`, 7-point Lagrange interpolation, HEALPix `GaiaCache` and the JSON presets `preset_*.json` do not exist in the chain.
  - The configuration is YAML/JSON from the app (CalculationConfig.swift:153-230).
  - All tables (accuracy "50–100 km", profiles, memory, speedups) are not verifiable.
- `:164 Parallel Processing`: same correction as ch. 15. OpenMP runs over days and the bridge uses 1 thread. Thread safety: the code itself says the Gaia SQLite connection is not thread-safe (bridge:365-366). There is no SPICE toolkit; AstDyn has its own SPK reader.

## Ch. 19 — 19_occultation_search.tex

- `:4 Introduction`, `:550 Conclusions`: **NOT VERIFIABLE**. "sub-kilometer accuracy" and "validated against … Steve Preston" have no source. Replace with the measurement in `VALIDAZIONE_…md`.
- `:8 Scientific Background`: **TO FIX**.
  - The condition `|r × ŝ| < R + ΔR` matches the idea of the code: impact ≤ max_shadow_distance (default 10000 km, CalculationConfig.swift:59; OccultationLogic.cpp:538-543), then impact < R_⊕ (bridge:401).
  - The asteroid is not "heliocentric ecliptic" at that point. The code works with geocentric equatorial astrometric positions.
  - Ellipsoid a and b: **CORRECT**. WGS84 a = 6378.137 km and f = 1/298.257223563 (Constants.hpp:114-117).
- `:48 Complete Prediction Workflow`, step by step:
  - Step 1 (selection function P_select): **OBSOLETE**. The user picks the asteroids, and only the diameter filters exist.
  - Step 2 (JPL SBDB query, quality criteria): **OBSOLETE**. Orbits come from AstDyS `.eq1`, or optionally Horizons elements.
  - Step 3: **TO FIX**. The chain uses DE440s (app default), not DE441. Perturbers: Pluto + 16 asteroids from sb441-n16, relativity, J2. The aberration formula `-v/c × r` (a cross product) is wrong and not used.
  - Step 4: **TO FIX**, see ch. 10. The 0.5° radius and 0.1 d step are not in the code: the radius is 1.5·max_shadow_distance/Δ and the step is 0.005 d.
  - Cubic spline: **OBSOLETE** (Chebyshev).
  - Step 5: **TO FIX**. The scan is not "1-hour": it uses 720 samples per day (2 min). The refinement is not Newton-Raphson with 0.001 s: it is Brent on dθ/dt, tol 1.2e-7 d ≈ 0.01 s (ClosestApproachFinder.hpp:136-139).
  - Step 6: **TO FIX**. The basis ξ̂ = ŝ×ẑ/|…| points **West**, the opposite of the code's East (east = ẑ×ŝ/|…|, OccultationLogic.cpp:255). Replace with `\hat{\vect{\xi}} = \hat{\vect{z}}\times\hat{\vect{r}}_\star/|\cdot|`, `\hat{\vect{\eta}} = \hat{\vect{r}}_\star \times \hat{\vect{\xi}}`. The width `w = 2R/\sin\theta` is not used: width = D. Uncertainty bands by Monte Carlo with N=10000: **OBSOLETE** (2nd-order STT, see ch. 14).
  - Step 7 (priority score, observability score): **OBSOLETE**. No priority score exists. The observability filters that do exist are: Sun altitude ≤ −6° along the whole useful track, object altitude ≥ 10°, Moon distance ≥ 3°, maximum Moon phase, and distance from the observer ≤ 500 km (CalculationConfig.swift:52-68; OccultationLogic.cpp:609-656). The thresholds 20°/30°/−12° in the manual's code do not match.
- `:338 Multi-Format Output System`: **OBSOLETE**. The OWC XML shown, with tags `<Event><AsteroidData>…`, is not the real format. The code reads and writes Occult4 "occelmnt" (OccultationXMLIO.cpp:3, 220-260), and the app only imports it.
- `:399 Performance Optimization`, `:450 Validation Results`, `:486 ITALOccultCalc Pipeline` (JSON configuration with `observers` and `output_formats`), `:528 Future Enhancements`: **OBSOLETE** or **NOT VERIFIABLE**. The cache hit rates, timings, Bamberga and Hygiea results cannot be traced.

## Appendix A — appendix_a_constants.tex

- `:6 Fundamental Constants`: **TO FIX**, partially. c, AU, 365.25 and 36525 are consistent with Constants.hpp:96, 99, 74.
  - The code's GM_sun is 1.327124400419394e11 km³/s² (Constants.hpp:160), not 1.32712440018e11. The propagation uses GMS = k² (Constants.hpp:252).
  - GM_⊕ in code is 398600.435507 (Constants.hpp:172).
  - G (CODATA) is not used.
- `:27 IAU Constants`: **TO FIX**.
  - The obliquity used for ecliptic→equatorial is **84381.448″** (Constants.hpp:141), not 84381.406″ (which exists as `OBLIQUITY_J2000`, Constants.hpp:128, but is not the one used). Replace `$23°26'21''.406$` with `$84381.448''$ (23°26′21.448″, as JPL)`.
  - Solar radius in code is 695700 km (Constants.hpp:107), not 696000.
  - k = 0.01720209895: CORRECT (Constants.hpp:105).
- `:47 Time Scale Offsets`: **CORRECT** for TT−TAI = 32.184 (TimeScale.hpp:32), TAI−UTC = 37 since 2017 (TimeScale.cpp:453) and TDB−TT 1.658 ms (TimeScale.cpp:147).
  - UT1−UTC "−0.12 s (2025-11-21)" is **not verifiable**. ΔUT1 comes from a table loaded at run time (TimeScale.cpp:192-202).
- `:66 Planetary Masses`: **TO FIX**, against Constants.hpp:160-183, whose header says "from JPL DE431" while the manual says DE441:
  - Jupiter: code 1.26712764e8, manual 1.2669e8.
  - Saturn: code 3.79405848e7, manual 3.7931e7.
  - Neptune: code 6.8365271e6, manual 6.8351e6.
  - Sun: as noted above.
  - The others agree to 4 digits.
- `:90 WGS84`: **CORRECT** for a and f (Constants.hpp:114-117). b, e², e′² and the mean radius are not constants in the code (R_EARTH = 6371.0084 km, Constants.hpp:173).
- `:110 Leap Seconds`: **CORRECT**. The table ends at 2017-01-01 = 37 s (TimeScale.cpp:424-453).

## Appendix B — appendix_b_algorithms.tex

- `:4 Complete Occultation Prediction Workflow`: **OBSOLETE**. It describes AstDyS + a Gaia query of radius 5°, a Keplerian 1-day scan, Monte Carlo with 10000 samples and KML output, none of which matches the chain. See the evidence section at the top.
- `:47 RKF78 Integration Step`: **TO FIX**. The code advances with the **8th-order** solution (Integrator.cpp:189, `y = y8`), not the 7th. The 13 stages and 0.9·(ε/err)^(1/8) are correct (Integrator.cpp:99-140, 187, 195).
  - Replace `\RETURN $\vect{y}_{n+1}$, …` with `\RETURN $\vect{y}^*_{n+1}$ (8th-order, local extrapolation), …`.
  - The code also forces acceptance when h = h_min (Integrator.cpp:181-185).
- `:78 Kepler Equation Solver`: **TO FIX**. The code uses E₀ = M always, max 50 iterations, tol 1e-12, and no warning at i>10 (kepler_solver.hpp:39-48; OrbitalElements.hpp:311-313). Replace `E ← π` for e≥0.8 and "1 to 15" accordingly.
- `:112 Besselian Shadow Path`: **TO FIX**.
  - `x̂ = ŝ × ẑ` is labelled "East" but points **West**, and it is not normalised.
  - The code does not use a 1°×1° global grid: it projects the (ξ,η) line with `shadow_point` on WGS84 (OccultationMapper.cpp:35-90).
- `:143 Monte Carlo`: **OBSOLETE** for the chain (see ch. 14).

## Appendix C — appendix_c_vsop_tables.tex

- All sections: **OBSOLETE**. VSOP87 and ELP2000 are not used (PlanetaryEphemeris.cpp:7-8, 25). The files `data/vsop87d_complete.bin` and `elp2000_82b.bin` are not used by the chain.
- The precision table (`:140`) is **not verifiable**.
- Proposal: replace it with an appendix on the SPK files in use: `de440s.bsp` (planets) and `sb441-n16.bsp` / `sb441-n373s.bsp` (perturbers), with their download URLs (SettingsView.swift:392-394).

---

## Italian version (manual_it) — content that would be lost

- IT `chapters/10..18_*.tex` are **identical** to the EN files (`diff -q` shows no differences). They are English text, so nothing is lost.
- IT `19_ricerca_occultazioni.tex` (commented out in `manual_it/main.tex:255`) is a line-by-line translation of EN ch. 19 with the same numbers (diff of all numeric tokens: no differences). `19_bak.tex` is identical to it. Nothing is unique to it, only the Italian wording.
- IT `appendice_a_costanti.tex` is a translation of EN appendix A with the same numbers (numeric diff: none).
- IT `appendice_b_algoritmi.tex` and `appendice_c_jpl_tables.tex` are **empty** (0 bytes), as are `10_capitolo.tex` … `16_capitolo.tex`.
- **Conclusion:** for chapters 10–19 and the appendices, nothing exists only in Italian.

## Overlap with the AstDyn manual (astdyn/docs/manual/en)

| IOccultCalc section | AstDyn manual chapter |
|---|---|
| ch. 11 Orbit determination (all) | 14_differential_correction (Least Squares, Covariance, Weighting, Convergence); 15_residuals; 12_observations (weights) |
| ch. 14 STM / uncertainty propagation | 10_state_transition (Mathematical Foundation, Uncertainty Propagation; also mentions Monte Carlo) |
| ch. 15 Architecture, OpenMP | 16_architecture (Module Organization, Threading and Parallelism) |
| ch. 16 Validation / benchmarks, ch. 18 Performance | 18_validation_results, 21_validation, 23_performance |
| App. A constants (masses, time offsets, leap seconds) | A_constants (Fundamental, Planetary GM, Time Scale Definitions); 02_time_systems |
| App. B RKF78, Kepler solver | 08_numerical_integration (Runge-Kutta, Implementation in AstDyn); 06_two_body_problem / 05_orbital_elements (Kepler equation) |
| App. C / ch. 16 VSOP87 | 11_ephemeris (mentions VSOP; Native Ephemeris Provider, SPK) |
| ch. 13 fundamental plane (partially) | 03_coordinate_systems / 04_reference_frames mention the fundamental plane |

Topics that are only in the IOccultCalc manual (no AstDyn equivalent): Gaia star place (ch. 10), Besselian occultation geometry (ch. 13), occultation search workflow and outputs (ch. 19). These are the core material for the in-app help.

## Code errors found

1. **The stellar proper-motion and parallax toggles have no effect.**
   - Where: app `CalculationForm.swift:36-37` → bridge:337-338 sets `occ.use_proper_motion` and `occ.use_parallax`. No code in astdyn/src reads `config.use_proper_motion` or `config.use_parallax`.
   - `ClosestApproachFinder::find_in_segment` hard-codes `true, true` (ClosestApproachFinder.cpp:306-307), and `evaluate_candidate` always applies both (OccultationLogic.cpp:549-554).
   - Impact: the user switches them off and nothing changes. This is misleading in the UI and in the help.
2. **Parallax is ignored in the closest-approach search.**
   - Where: ClosestApproachFinder.cpp:74-78 calls `predict_at(t)` without the observer, so the direction is barycentric, while the context says `use_parallax=true`.
   - Impact: the time of closest approach is found without annual parallax and the geometry is then recomputed at that time with parallax. The resulting t_CA bias is small for typical ϖ (ms to s), but it is not quantified. The code comment at OccultationLogic.cpp:545-548 states that parallax "shifts the instant".
3. **The minimum-duration filter rejects every event in the app path.**
   - Where: OccultationLogic.cpp:819 calls `evaluate_candidate` without `diameter_km` (default 0, OccultationLogic.hpp:266). `max_duration` therefore stays 0, and `min_duration_s > 0.1` discards every event (:617-622).
   - The duration is filled in only later, in the bridge (bridge:412-415), after the filter has already run.
   - Impact: with "Minimum duration" > 0.1 s in the app (CalculationForm.swift:24, SearchView.swift:202), the search returns no events. This is the same trap the comment at :599-602 describes.
4. **The minimum magnitude-drop filter is never applied.**
   - Where: `min_mag_drop` is passed (bridge:333) but read nowhere in astdyn/src. The bridge computes `mag_drop` (bridge:403-410) without filtering on it.
   - Impact: the "Minimum drop (mag)" slider (CalculationForm.swift:23) has no effect.
5. **Stale code comment (minor).** OccultationLogic.cpp:~1104 says the shadow position "viene dalla Chebyshev, cioe' da HORIZONS". The Chebyshev segment is in fact fitted to AstDyn's own reduction (CatalogIntegration.cpp:202-215). This is misleading for maintainers only.

## Numbers in the manual that are not reproducible

- **Ch. 10:** star counts (1.8 billion, 1 M with G<12, 100 M with G<18).
- **Ch. 11:** 10 km → 1 km.
- **Ch. 12:** Mathilde 46/66 km, ±15 km, 10–30 %.
- **Ch. 14:** 1σ corridor 20 km.
- **Ch. 15:** aberration effect 0.5–2 km; spline 10×, <0.1 km; OpenMP 3.5×/5.6×/8.2×; precision-mode errors and timings; SIMD 3×.
- **Ch. 16:** the whole VSOP table; Sylvia; RK4/RKF78/DOPRI853 table; Roma OD (0.31″, 3.1 km, ±12 km); Preston/Bamberga table and χ² = 0.11; January 2026 campaign (247/18/63 events, 8.2 min); Hygiea event; benchmarks; software comparison.
- **Ch. 17:** query timings.
- **Ch. 18:** all accuracy, timing, memory and speedup tables.
- **Ch. 19:** sub-km accuracy, thread scaling 45/13/8 min, cache hit rates, Preston and Hygiea results.
- **App. A:** UT1−UTC −0.12 s.
- **App. C:** term-count precision table.
