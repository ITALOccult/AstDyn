# AstDyn EN manual audit — A4 (ch. 16–26)

Code: `astdyn/` HEAD 0ca1a7d. Paths below are relative to `astdyn/` unless noted.
Compile tests (read-only use of the build) in `scratchpad/a4test/` with `-std=c++23` against
`astdyn-build/src/libastdyn.a`:
- ch18 snippets: compile and run; output `12 00 00.000` / `-45 00 00.00`, `period_days()=1683.91`.
- ch17 `perihelion_distance()`, unqualified `keplerian_to_cartesian`, `position.x()`: **do not compile**.
- ch21 Example 1 and Example 3 verbatim: **do not compile** (8 and 10+ errors).
- Example 1 with the fixes listed below (`ex1fix.cpp`): compiles, links and runs with `~/.ioccultcalc/ephemerides/de440s.bsp`.
- Own timing measurement (`bench.cpp`, -O3, Apple M4, de440s, default `PropagatorSettings`, RKF78(0.1, 1e-12)):
  60 d = 0.62–0.71 ms, 5–6 steps, 78 force evaluations; 3652.5 d = 19.7–20.6 ms, 134 steps.

General: the chapters audited here are largely **OBSOLETE**. They describe an older API: `IParser`, `RKF78`,
`PointMassGravity`, `SpiceInterface`/`SPICEEphemeris`/`AnalyticEphemeris`/`IEphemeris`, `orbit::KeplerianElements`
with public `a,e,i,…,epoch,name`, `Propagator(integrator, forces, eph)`, `prop.propagate(state, jd)`,
`ParserFactory::create`, `HighPrecisionPropagator`, `OrbitFitAPI`, and an exception hierarchy. **None of these
exist** in `include/` or `src/` (grep, 0 hits). Most numbers cannot be traced to any source.

---

## 16_architecture.tex
- `:4 \section{Introduction}` — TO FIX. The manual says "modern C++17 library" (also `:473` "Modern C++17"), but `CMakeLists.txt:31` sets `CMAKE_CXX_STANDARD 23`. Replace with "modern C++23 library".
- `:15 Design Principles` — TO FIX. `IParser` does not exist: the real interfaces are `IOrbitParser`/`IObservationParser` in `io/IParser.hpp:15,39`, and `parse` returns `IOrbitParser::OrbitalElements`. `Integrator::integrate` matches `propagation/Integrator.hpp:93`, which is CORRECT. `EphemerisProvider::getState` is CORRECT (`ephemeris/EphemerisProvider.hpp:59`), but it is non-pure: the pure methods are `getPosition`/`getVelocity`.
- `:76 Module Organization` — TO FIX. `time/transformations.hpp` does not exist (`time/` holds only `TimeScale.hpp` and `epoch.hpp`). `io/MPCReader.hpp` is actually `observations/MPCReader.hpp`. In the namespace listing, `utc_to_tt`/`tt_to_tdb` take **MJD**, not JD (`time/TimeScale.hpp:152,174`). `math::mod_angle` and `rotation_matrix_z` do not exist. `Propagator` lives in `astdyn::propagation` (`Propagator.hpp:27`), not at top level. `DifferentialCorrection` is actually `orbit_determination::DifferentialCorrector<Frame>`.
- `:150 Core Components` — TO FIX.
  - `MU_SUN`/`MU_EARTH`/`EARTH_RADIUS` do not exist. The real names are `GM_SUN` [km³/s²], `GM_EARTH` and `R_EARTH` (`core/Constants.hpp:160,172,201`).
  - Enums: `CoordinateSystem` and `ElementType` do not exist.
  - `TimeScale` is `{UTC, UT1, TAI, TT, TDB, GPS}` (`core/Types.hpp:84`).
  - `IntegratorType` is `{RK4, RKF78, SABA4, AAS, GAUSS, RADAU, GRKN64}` (`core/Enums.hpp:11`).
  - Version is 3.0.0 (`Version.hpp:4-7`), not 1.0.0.
  - `Config` has no `use_openmp` or `compiler` members (`Config.hpp`).
  - The block at lines 163–174 is outside any `lstlisting`, so it renders as prose.
- `:221 Dependency Management` — TO FIX.
  - Eigen ≥ **3.4**, fetched automatically if missing (`CMakeLists.txt:87-97`).
  - Boost ≥ 1.70 is **REQUIRED** (filesystem, program_options, date_time; `:101`).
  - CURL, SQLite3, LibXml2 and ZLIB are **REQUIRED** (`:108,169-171`). nlohmann_json is fetched if missing.
  - The `ASTDYN_USE_SPICE` option exists (`:21`, default OFF), but no CSPICE is linked anywhere.
  - GTest v1.14.0 is fetched (`:184`). `ASTDYN_BUILD_TESTS` defaults to OFF (`:18`).
- `:280 Error Handling` — TO FIX. `Logger` is a singleton with instance methods taking `std::string` (`utils/Logger.hpp:31,71-75`), so `Logger::debug("… {}", iter)` does not compile.
- `:324 Memory Management` — OBSOLETE. It uses `SpiceInterface`, and `Propagator(integrator, forces)`, `set_ephemeris` do not exist.
- `:364 Threading` — TO FIX. "AstDyn v1.0 is single-threaded" is false: `ASTDYN_USE_OPENMP` defaults to ON (`CMakeLists.txt:25`), with `#pragma omp` in `src/astrometry/OccultationLogic.cpp` and `src/propagation/MonteCarloUncertainty.cpp`.
- `:392 Testing` — partly CORRECT: 26 GTest files in `tests/`. The `KeplerianTest` example uses `CartesianState(1,0,0,…)`; the constructor was not checked. `EXPECT_VECTOR_NEAR` does not exist. The `utc_to_tt(jd)` example is wrong because the function takes MJD.
- `:437 Documentation` / `:466 Summary` — NOT VERIFIABLE (generic). The C++17 claim must be fixed here too.

## 17_core_modules.tex
- `:4 Introduction` — TO FIX. `perihelion_distance()` does not exist; use `elem.perihelion_au()` (double; `core/physics_state.hpp:164`). The free function is `propagation::keplerian_to_cartesian` (`coordinates/state_conversions.hpp:25`). `Vector3` has no `x()`; it has `x_si()` (`math/frame_algebra.hpp`). The corrected snippet was compiled (`kc.cpp`, `ch18.cpp`).
  - Replace `Distance q = elem.perihelion_distance();` with `double q_au = elem.perihelion_au();`.
  - Replace `keplerian_to_cartesian(elem)` with `propagation::keplerian_to_cartesian(elem)`.
  - Replace `state.position.x().to_au()` with `Distance::from_si(state.position.x_si()).to_au()`.
- `:58 Force Models` — `ForceModel` and `ForceField::total_acceleration` are CORRECT (`propagation/ForceField.hpp:21-28,117`). `PointMassGravity` is OBSOLETE (no such class); planets are handled inside `ForceField`.
- `:117 Numerical Integration` — CORRECT (`Integrator.hpp:93,156,217`).
- `:136 Orbit Propagation` — signatures CORRECT (`Propagator.hpp:57-84`). Usage example 1 is TO FIX: `include_planets` is `bool` (`PropagatorSettings.hpp:13`); per-planet flags are `perturb_jupiter`, etc. Replace `settings.include_planets = {"Sun", "Jupiter", "Saturn"};` with `settings.include_planets = true;`. Usage example 2 (`SpiceInterface`, `PointMassGravity`, `RKF78`, `prop.propagate(y0,t0,t1)`) is OBSOLETE and should be deleted.
- `:193 Observations` — `OpticalObservation` fields are CORRECT (`observations/Observation.hpp:74-89`). The MPC Reader part is TO FIX: replace `io::MPCReader::read_file("observations.txt")` with `observations::MPCReader::readFile("observations.txt")` (`observations/MPCReader.hpp:51`). ADES is not supported: the reader handles 80-column only (`MPCReader.hpp:7`), so drop "and ADES formats".
- `:225 Observatory Database` — CORRECT (`observations/ObservatoryDatabase.hpp:37-74`).
- `:241 Summary` — "Integrators: Adaptive step-size RK methods" is incomplete: the code also has Gauss, Radau, AAS, SABA4 and GRKN.

## 18_library_types.tex
- `:4`, `:15`, `:54`, `:98` — CORRECT. Compiled and run: `Distance`, `Velocity`, `Acceleration` and `GravitationalParameter` factories and getters (`core/physics_types.hpp:18-216`), plus `RightAscension::to_hms`/`Declination::to_dms` (`astrometry/sky_types.hpp:79,114`).
- `:68 Strongly-Typed States` — CORRECT (`cast_frame`, `physics_state.hpp:104`; `from_traditional` default gm at `:139`). Minor: `CartesianStateTyped` is in `astdyn::physics`, but the snippet only does `using namespace astdyn::core`. The sentence "MPC (which uses Equatorial)" is not supported by any code. The MPC elements frame is not handled anywhere (no ecliptic/equatorial handling in `io/MPCClient`, `oel_parser`). The owner should check it; I did not change it.

## 18_validation_results.tex — all NOT VERIFIABLE
- `:6 Numerical Accuracy` — NOT VERIFIABLE, and internally inconsistent: "2.5e-9 AU (approximately 3 meters)" is wrong, since 2.5e-9 AU ≈ 374 m. "Solar Radiation Pressure" is not implemented: it is only an enum value at `core/Types.hpp:114`, with no force code. No 17030 output with these numbers exists in the repo. **The figure does not show what the caption says.** `residual_plot.pdf` (text from `pdftotext`) is "Long-term Energy Conservation, Relative Energy Error, Hamiltonian / Shadow Hamiltonian, Time [years] 0–100". It is not Sierks position residuals.
- `:44 Computational Performance` — NOT VERIFIABLE. `benchmark_plot.pdf` is a "Work-Precision Diagram, AAS vs RK4 (e=0.07/0.82), NFE vs final position error". It is not "Analytical STM vs numerical differentiation". `StateTransitionMatrix` does expose `set_use_numerical_jacobian` (`orbit_determination/StateTransitionMatrix.hpp:153`), but no benchmark output was found.
- `:58 OD Validation (Pompeja)` — NOT VERIFIABLE (4745 obs, 1897–2021, 20.5″→0.821″, 4 iterations). The repo file `tools/203.rwo` holds 11881 observations, 1879–2025 (counted with awk). The claim that AstDyS `.eq1` are "low-accuracy mean elements" contradicts the code. The code treats `.eq1` as osculating (`src/ephemeris/AsteroidPerturbations.cpp:116` comment). `OrbFitAPI::prepare_initial_state` does only an ecliptic→equatorial rotation, with no mean→osculating conversion (`src/orbit_determination/OrbFitAPI.cpp:57-74`). "AST17" exists only as the legacy `ast17::getDefaultAsteroids` (`AsteroidPerturbations.cpp:453`). The default propagation set is `loadAstDynDefaultSet` (Pluto + 16, AstDyS-2 MJD 61200, DE441 GM; `src/propagation/ForceField.cpp:22-23`).
- `:89 Conclusion` — NOT VERIFIABLE.
- Suggested replacement for the whole chapter: the real measurements in `IOccultLibrary/VALIDAZIONE_ASTDYN_VS_HORIZONS.md`. With JPL starting elements, AstDyn reproduces Horizons astrometric positions within 0.00–0.26 mas over ±180 d on five asteroids, and Bennu up to 1.85–1.9 mas (lines 134–135).

## 19_parsers.tex
- `:4 Introduction` — TO FIX. OEL is listed but not supported: `ParserFactory::create_orbit_parser` handles only `eq1` and throws for anything else (`src/io/ParserFactory.cpp:36-48`). Observations through the factory: only `rwo` (`:61`).
- `:16 Parser Interfaces` — TO FIX. `IOrbitParser::parse` returns the nested struct `IOrbitParser::OrbitalElements` (fields `object_name, epoch(EpochTDB), semi_major_axis, eccentricity, inclination, longitude_asc_node, argument_perihelion, mean_anomaly` [rad], `magnitude, mag_slope`; `io/IParser.hpp:17-31`), not `KeplerianStateTyped`. `can_handle()` is missing from the manual. `IObservationParser::OpticalObservation` also has `sigma_ra, sigma_dec` [arcsec] (`:47`).
- `:69 OrbFit .eq1 Parser` — TO FIX. The format spec is wrong. The real OEF2.0 layout is a header up to `END_OF_HEADER`, then `EQU a h k p q λ` on one line, with λ in **degrees**, then `MJD <epoch> TDT` and `MAG H G` (`io/parsers/OrbFitEQ1Parser.hpp:33-80`; verified on `tools/203_astdys_latest.eq1`). The implementation listing is obsolete: the class is `io::parsers::OrbFitEQ1Parser : IOrbitParser`, with `name()` and `can_handle()`. Usage: use `elements.object_name`, `elements.epoch.mjd()`, `elements.semi_major_axis`, `elements.eccentricity`.
- `:200 Parser Factory` — `create_orbit_parser` and `create_observation_parser` are CORRECT (`IParser.hpp:54-63`). The "Usage" subsection is TO FIX: `io/ParserFactory.hpp`, `ParserFactory::create` and `supported_formats` do not exist. The real method is `detect_format`.
- `:237 MPC Observation Parser` — TO FIX. `MPCObservationParser` does not exist. The real class is `observations::MPCReader` (`readFile`/`parseLine`), and it does **not** skip non-CCD lines (`src/observations/MPCReader.cpp:48-97`; it drops only lines shorter than 80 characters). The column positions in the manual match the code (substr 15/32/44/65/77).
- `:318 Adding New Parsers` — OBSOLETE (`IParser`, `format_name`, `can_parse`, `register_parser` do not exist).
- `:371 Configuration File Parser` — OBSOLETE. The `AstDynConfig` struct shown does not exist. `io/AstDynConfig.hpp` contains `OEFFileHandler`, `RWOFileHandler` and `config::AstDynConfigManager` (`:41-87`). The engine config is `AstDynConfig` in `AstDynEngine.hpp:48`, with different fields.
- `:406 Error Handling` — partly OBSOLETE (`ParserFactory::create`, `is_valid()`). The parser throws `std::runtime_error` (`OrbFitEQ1Parser.hpp:20`).
- `:445 Testing` — OBSOLETE. The real test file is `tests/test_eq1_parser.cpp`. The Pompeja values in the example (i=11.74°) are wrong: see ch22.
- `:472 Summary` — TO FIX (refers to `IParser`).

## 20_api_reference.tex — almost entirely OBSOLETE
- LaTeX: `\end{lstlisting>` (wrong closing bracket) at lines 361, 387, 410, 424, 452, 469, 510, 540, 546, 557, 575 and 603. Each one makes the following prose render inside the listing.
- `:25 Core Constants` — TO FIX. Real names and units:
  - Constants without equivalent: `C`, `G`, `JD_J2000`.
  - Real names: `C_LIGHT=299792.458` km/s, `AU=149597870.700` **km**, `JD2000` (`core/Constants.hpp:52,96,99`).
  - `GM_*` are in **km³/s²**: `GM_SUN=132712440041.9394`, … (`:160-193`). The AU³/d² values are `GM_*_AU` (`:218-245`), plus `GMS = K_GAUSS²` (`:252`).
- `:63 Mathematical Utilities` — OBSOLETE. `normalize_angle`, `cross_product` and `rotation_matrix` do not exist. The real functions are `normalize_angle_positive`/`normalize_angle_symmetric` (`math/MathUtils.hpp:311,319`).
- `:121 Time Systems` — TO FIX. There is no `TimeConverter` class. The real functions are free functions `time::utc_to_tt(double mjd_utc)` and `tt_to_tdb(double mjd_tt)` (`time/TimeScale.hpp:152,174`), taking MJD.
- `:159 Orbital Elements` — OBSOLETE. `coordinates::KeplerianElements` is a class with private members, `to_cartesian()` and `static from_cartesian(const CartesianState&)` (`coordinates/KeplerianElements.hpp:259,266`). The typed API is `physics::KeplerianStateTyped` (ch18).
- `:283 Force Models`, `:336 Numerical Integration`, `:400 Orbit Propagation`, `:521 Observations`, `:579 OD` — OBSOLETE. `IIntegrator`, `RKF78`, `PointMassGravity`, `HighPrecisionPropagator`, `ObservatoryCoordinates`, `generate_ephemeris` and the `DifferentialCorrector(propagator, …)::solve` signature do not exist. The real APIs are:
  - `RKF78Integrator(initial_step, …)` (`Integrator.hpp:226`).
  - `GRKNIntegrator(tol=1e-12, h0=1.0, …)` (`GRKNIntegrator.hpp:38`).
  - `Propagator(shared_ptr<Integrator>, shared_ptr<PlanetaryEphemeris>, PropagatorSettings)`, `propagate_cartesian` and `propagate_ephemeris` (`Propagator.hpp:57-89`).
  - `DifferentialCorrector<Frame>(ResidualCalculator, StateTransitionMatrix)::fit(obs, state, settings)` (`orbit_determination/DifferentialCorrector.hpp:94-104`).
- `:628 High-Level Algorithms` — TO FIX. The class is `orbit_determination::OrbFitAPI`, not `api::OrbitFitAPI`.
  - `run_fit(eq1, rwo, config_file="", verbose=true, de441_path="")` returns `OrbFitResult`, with `fitted_state` (GCRF), `rms_ra`/`rms_dec` in **mas**, `delta_a_km` and `delta_e` (`OrbFitAPI.hpp:25-74`).
  - `convert_mean_equinoctial_to_osculating` does not exist. The equivalent is `prepare_initial_state`, which is a frame rotation only.
- `:672 Input/Output` — OBSOLETE (`register_parser`, `create`, `supported_formats`, `io::MPCReader::read_file`).
- `:708 Ephemeris` — `DE441Provider(const std::string&)` is CORRECT, but its getters take `time::EpochTDB` and return typed `Vector3` (`ephemeris/DE441Provider.hpp:46-51`). There is no static `PlanetaryEphemeris::getPosition`; use an instance with `setProvider()` or `static setGlobalProvider()` (`PlanetaryEphemeris.hpp:92,99`).
  - The `AsteroidPerturbations` default model is not "AST17 (Baer 2011)". The default in propagation is Pluto + 16 (`ForceField.cpp:22-23`, `AsteroidPerturbations.cpp:114-120`). The no-argument constructor loads nothing (`:26-29`).
  - `computePerturbation` is a template taking `CartesianStateTyped<Frame>` (`AsteroidPerturbations.hpp:128`).
  - `IEphemeris`, `SPICEEphemeris` and `AnalyticEphemeris` do not exist.
- `:797 Exception Hierarchy` — OBSOLETE (no such classes; grep 0).
- `:823 Type Aliases` — TO FIX (enums as in ch16).
- `:844 Common Usage Patterns` — OBSOLETE except the `AstDynEngine` part. `set_initial_orbit` is a template over `KeplerianStateTyped`, and `propagate_to(time::EpochTDB)` returns `KeplerianStateTyped<ECLIPJ2000>` (`AstDynEngine.hpp:147,165`). It does not take a double MJD and has no `.to_cartesian()`.

## 21_examples.tex
- `:4 Introduction` — TO FIX. "complete, working code" is false: Examples 2, 4 and 6 use removed classes; Examples 1 and 3 fail to compile.
- `:22 Example 1` — TO FIX. Verbatim it gives 8 errors. Fixes that compile and run (`ex1fix.cpp`):
  - Add `using namespace astdyn; using namespace astdyn::propagation;`.
  - Replace `settings.include_planets = {"Jupiter", …};` with `settings.include_planets = true;`.
  - Replace `Duration::from_days` with `TimeDuration::from_days` (`time/epoch.hpp:30`).
  - The "Compilation" line must use `-std=c++23`, and link boost_filesystem, curl, sqlite3, xml2, z and libomp.
  - The "Expected Output" is NOT VERIFIABLE and cannot come from this code: it prints 3 lines, the code propagates 365.25 d not 60, and the elements differ. Own run with de440s: a 2.74312 → 2.74231 AU. Without the reference ephemeris the output should be removed, not replaced.
- `:113 Example 2` — OBSOLETE (`orbit::KeplerianElements`, `AnalyticEphemeris`, `PointMassGravity`, `RKF78`, `generate_ephemeris`). The equivalent is `Propagator::propagate_ephemeris` (`Propagator.hpp:61`).
- `:179 Example 3` — TO FIX. Errors: `io::MPCReader`, plus `ResidualCalculator(ephem)` and `StateTransitionMatrix(ephem)` use the wrong constructor (`StateTransitionMatrix(shared_ptr<Propagator>, ephem)`, `StateTransitionMatrix.hpp:69`). The `fit(obs, state, settings)` and `result.print()` signatures are CORRECT (`DifferentialCorrector.hpp:83,102`). The Expected Output is NOT VERIFIABLE.
- `:249 Example 4` — OBSOLETE. The code uses `obs.epoch`, `obs.ra*RAD_TO_DEG` and `obs_code`; the real fields are `time`, `ra` (typed angle) and `observatory_code`.
- `:313 Example 5` — TO FIX. The `GRKNIntegrator(1e-12, 0.1)` argument order matches (tol, h0). `Eigen::Matrix6d` does not exist in Eigen; `astdyn::Matrix6d` was not checked. The example relies on an undefined `derivative_func`.
- `:354 Example 6` — OBSOLETE (`ForceModel::acceleration`, `CombinedForceModel`). The real virtual function is `compute_acceleration(EpochTDB, pos_au, vel_au_d)`.
- `:430 Building` — TO FIX. Replace `CMAKE_CXX_STANDARD 17` with `23`. The target `AstDyn::astdyn` matches `install(EXPORT … NAMESPACE AstDyn::)` (`src/CMakeLists.txt:121-123`).
- `:481 Example 7` — TO FIX. `--num`/`--num2` do not exist in `tools/ioccultcalc.cpp`. Use `--asteroid 1000-1050` (`:541`). `--max-shadow-dist`, `--max-ruwe`, `--min-moon-dist`, `--max-moon-phase`, `--out-dir` and `--prefix` exist. Outputs are only written when requested: `--xml-output`, `--svg-output`, `--kml`, `--json-output`. Note: this CLI is not what the app uses (the app goes through the bridge).

## 21_validation.tex
- `:6 Numerical Accuracy` — NOT VERIFIABLE. It is a duplicate of ch18 with a different conversion ("2.5e-9 AU ≈ 3.7 m"; 2.5e-9 AU is actually ≈ 374 m). SRP is not implemented, and the same wrong figure is used.
- `:49 Computational Performance` — NOT VERIFIABLE ("150,000 / 45,000 steps/s", "Intel i7"). The figure is wrong (see ch18).
- `:71 34713 Ilse` — NOT VERIFIABLE: 0.627″/0.151″ come from no repo output, and `examples/fitting_comparison_34713.cpp` was not run. They conflict with the current measured accuracy (≤ 0.26 mas, VALIDAZIONE §3). "Accurate transformation between mean (AstDyS) and osculating" is false (see ch18).
- `:98 Summary` — NOT VERIFIABLE. Should be replaced with the VALIDAZIONE results.

## 22_case_studies.tex
- `:4–:460 (203) Pompeja` (all sections) — NOT VERIFIABLE, and the data are wrong. The real AstDyS orbit (`tools/203_astdys_latest.eq1`, parsed with the library's `OrbFitEQ1Parser`) is a = 2.73852 AU, e = 0.06110, **i = 3.172°**, Ω = 347.596°, ω = 59.962°, H = 8.958 (MJD 61000). The manual uses i = 11.74°, Ω = 339.86°, ω = 258.03°, H = 8.5, so orbital period/q/Q are also wrong. No repo source exists for the 100-observation F51 dataset, the Gauss and DC tables, the OrbFit 5.0.5 comparison, the covariance, sensitivity, timing (i7-10700K) or memory figures.
  - Internal inconsistency: "STM matrices 4.6 MB (100 × 6×6 × 8 bytes)" is wrong, since 100×36×8 = 28.8 kB.
  - `:144` settings: field names exist (`DifferentialCorrector.hpp:31-38`), but the default `convergence_tolerance` is `from_au(1e-6)`, not 1e-8.
  - `:460` "Implemented Enhancements": `CovariancePropagator` and `MonteCarloUncertainty` exist (`propagation/`). Relativity defaults to ON (`PropagatorSettings.hpp:34`). The "17-body and 30-body" sets do exist (`loadAstDynDefaultSet` = 17 incl. Pluto, `loadDefault30Asteroids`).
- `:482 (234) Barbara` — NOT VERIFIABLE (0.25/0.21/0.40 mas; no repo output).
- `:520 Vesta 2026` — NOT VERIFIABLE (TYC 0252-00564-1 and all path and TCA values; grep 0 outside the `.tex`).
- `:560 Summary` — NOT VERIFIABLE.

## 23_high_precision_workflow.tex
- `:1`/`:6 Prerequisites` — the "~0.2 arcsec" accuracy claim is NOT VERIFIABLE, and outdated against VALIDAZIONE (sub-mas).
  - `codes_300ast.bsp` exists locally as `codes_300ast_20100725.bsp`.
  - The current default asteroid SPK is `sb441-n16.bsp` (per VALIDAZIONE:74). The bridge was not read by me.
  - `AstDynConfig` defaults to `~/.ioccultcalc/ephemerides/de441.bsp` (`AstDynEngine.hpp:34-42`).
- `:13 Precise Initialization` — CORRECT in principle. `CartesianElements` exists (`propagation::CartesianElements`, `OrbFitAPI.cpp:64`).
- `:39 AstDynEngine` — TO FIX. `include_planets` is bool: replace with `config.propagator_settings.include_planets = true;`. The rest is CORRECT: `light_time_correction`, `aberrazione_differenziale` (`AstDynEngine.hpp:84-85`), the `AstDynEngine(const AstDynConfig&)` constructor, and `compute_asteroid_apparent_place(EpochTDB, const std::string&)` returning `ApparentPlace{ra, dec}` (`:126-131,139,168`).
- `:66 Haumea` — the code snippet is CORRECT (`RelativeMultiBodyPropagator(shared_ptr<Integrator>, shared_ptr<ForceField>)`, `propagate(vector<MultiBodyState>, EpochTDB, EpochTDB)`; `RelativeMultiBodyPropagator.hpp:35-47`). The results table (0.0092″, +64 s, etc.) is NOT VERIFIABLE: tools exist (`tools/haumea_*.cpp`) but no output with these numbers.
- `:110 Summary` — TO FIX. "sub-milliarcsecond consistency" is not supported by any Haumea measurement. The force model is now Pluto + 16 asteroids, not "17-body asteroid perturbations" in the old sense.

## 23_performance.tex — all NOT VERIFIABLE
- The hardware (i7-10700K, Ubuntu, GCC 11.4) and every table have no source in the repo.
- Internal contradictions:
  - "~70,000 steps/s" vs "21,234 steps in 28.7 s = 740 steps/s".
  - "STM 4.6 MB" vs 28.8 kB.
  - "AstDyn v1.0 single-threaded" vs OpenMP ON by default.
- Own measurement contradicts the 60-day table (127 steps, 1.82 ms at 1e-12). RKF78(0.1, 1e-12) with full default forces (8 planets + Moon, Pluto + 16 asteroids, PPN, J2) takes **5–6 steps, 0.62–0.71 ms** for 60 d and 134 steps, ~20 ms for 10 yr (Apple M4).
- "Default: Sun+J+S, tol 1e-12" is wrong. The default force model is all planets + Moon + asteroids + relativity + Earth/Sun J2 (`PropagatorSettings.hpp:13-41`). `AstDynConfig::tolerance` defaults to **1e-13** (`AstDynEngine.hpp:55`).
- "SPICE kernel load": there is no SPICE; the native SPK reader is `DE441Provider`. "de440s.bsp 18 MB": the local file is 32,726,016 bytes.
- OrbFit, PyEphem, Skyfield and REBOUND comparisons: NOT VERIFIABLE.
- Recommendation: delete the chapter, or replace it with real measurements.

## 25_appendices.tex (Troubleshooting)
- `:8 Compilation` — TO FIX. Eigen is auto-fetched, so "Could not find Eigen3" is practically unreachable. The option is `-DASTDYN_USE_SPICE=OFF`, not `-DUSE_SPICE`, and SPICE is not needed at all. The standard is C++23, not C++17. Missing required dependencies to list: Boost, CURL, SQLite3, LibXml2, ZLIB.
- `:78 Runtime`, `:147 Parsing`, `:210 Convergence`, `:293 Numerical`, `:366 Performance`, `:440 Observations`, `:498 Ephemeris` — OBSOLETE code throughout: `load_kernel`, `SPICEEphemeris`, `PointMassGravity`, `RKF78`, `PropagationError`, `corrector.solve`, `is_valid`, `to_cometary`, `position("JUPITER", jd)`.
  - The `.eq1` "expected format" is wrong (see ch19).
  - "MPCReader only reads CCD observations" is false (`MPCReader.cpp:48-51`).
  - The real integrator errors are `std::runtime_error` "RKF78Integrator: Max iterations exceeded" / "Too many consecutive rejections" (`src/propagation/Integrator.cpp:217-218`).
- `:534 Platform`, `:561 Getting Help` — "AstDyn Version 1.0.0" is wrong; the version is 3.0.0.
- `:597 Summary` — generic.

## 26_future.tex
- `:4` "v1.0 release" — the version is 3.0.0. The roadmap dates (Q2/Q4 2026) are past or current.
- `:8 Yarkovsky` — "in progress" is accurate. The settings exist, but the force is NOT applied: see the code errors below.
- `:136 Additional Integrators` — OBSOLETE. "Planned: Radau IIA" and "symplectic" already exist: `RadauIntegrator.hpp` (Radau IIA) and `saba4_integrator.hpp` (SABA4).
- `:168 Python Bindings` — partly implemented: `src/python/bindings.cpp`, `ASTDYN_BUILD_PYTHON` (`CMakeLists.txt:156`).
- `:254 Enhanced Observations` — partly implemented. Radar types exist (`observations/Observation.hpp:140`, `ObservationType::RADAR_*`); whether they are used in the fit was not checked. Gaia SSO reader: `observations/GaiaSSOReader.hpp`.
- `:109 OpenMP` "Implemented" — CORRECT (see ch16).
- Other sections (ML, cloud, GPU, KS) — NOT VERIFIABLE; plans only.

## 24_references.tex (skipped as instructed)
The file is actually a "Best Practices" chapter, not references, and has no `\bibitem`. It contains the same obsolete SPICE/`PointMassGravity` code and "de440s 18 MB" (`:328`).

---

## Code errors found
1. **Yarkovsky is a silent no-op.** `PropagatorSettings::include_yarkovsky` and `yarkovsky_a2` (`include/astdyn/propagation/PropagatorSettings.hpp:46-47,82-83`) are set by the app bridge (`IOccultCalc-app/bridge/src/ioccultcalc_bridge.cpp:211,634`). No force code reads them: `Propagator::compute_non_gravitational_acceleration` returns `Zero()` (`src/propagation/Propagator.cpp:70`), and `ForceField.cpp` does not reference them. Impact: a user enabling Yarkovsky in the app gets no effect and no warning.
2. `ParserFactory::detect_format` recognises `.oel` and `.mpc` (`src/io/ParserFactory.cpp:19-20`), but `create_orbit_parser`/`create_observation_parser` throw for them (`:46,67`). An `io/oel_parser.hpp` exists but is not wired in. Impact: low (factory is not used by the app, as far as seen).
3. `OrbFitAPI::prepare_initial_state(mean_equ)` (`src/orbit_determination/OrbFitAPI.cpp:57-74`) does only an ecliptic→equatorial rotation. The name and the doc ("mean") imply a mean→osculating conversion that does not exist. The returned `OrbitalState` is built from a bare `std::array`, so the epoch is not visibly carried over (`:70-73`; not investigated further). Impact: misleading API; check epoch handling.
4. Minor (CLAUDE.md "no magic numbers"): `86400.0` in `core/physics_types.hpp:92,98`; `M_PI/180.0` in `io/parsers/OrbFitEQ1Parser.hpp:57`.
5. Documentation in code: `AstDynConfig::aberrazione_differenziale` is commented "Apply annual aberration" (`AstDynEngine.hpp:84`); the name and the comment disagree. Not verified further.

## Numbers in the manual that are not reproducible
- Sierks 10-yr residual table (1.25/2.89/0.85/3.15 m, RMS, bias) and "<2.5e-9 AU": no source. The two figures (`residual_plot.pdf`, `benchmark_plot.pdf`) show different experiments from their captions.
- Pompeja OD: 4745 obs, 20.5″→0.821″, 4 iterations (ch18). The whole ch22 Pompeja study (100 obs, every table, the OrbFit comparison, timings, memory) uses wrong orbital elements.
- Ilse 0.627″/0.151″ and 0.634″/0.147″ (ch21_validation). Steps/s 150,000/45,000.
- Barbara 0.25/0.21/0.40 mas; Vesta path, track angle and TCA vs Occult4; Haumea/Namaka separations and +64 s.
- All of ch23_performance: timings, steps, throughput, memory, compiler/Eigen flags, parsing rate, kernel load times, tool comparisons. Own measurement contradicts it: 60 d = 5–6 steps / ~0.65 ms.
- ch21 "Expected Output" of Examples 1 and 3.
- de440s "18 MB" (local file 32.7 MB); "DE441 302 MB".
