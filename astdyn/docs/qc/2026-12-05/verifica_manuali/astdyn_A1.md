# AstDyn manual audit — A1 (abstract, preface, ch.1–4, App. A, ScientificReferenceManual)

Code base: astdyn HEAD 0ca1a7d. Paths relative to `astdyn/`. Python checks: astropy + erfa (pyerfa), run in the scratchpad (commands summarised inline).
"Background" = textbook material with no code counterpart; not audited line by line.

## 00_abstract.tex

- `00_abstract.tex:10` (scope, sub-mas goal) — CORRECT (aim statement).
- `00_abstract.tex:12` — TO FIX.
  - "Einstein-Infeld-Hoffmann equations": no EIH in code (grep "Einstein-Infeld|EIH" in src/include: no hits). Implemented: single-body solar PPN term, `src/propagation/ForceField.cpp:137-148`, β=γ=1 (`include/astdyn/propagation/PropagatorSettings.hpp:36-37`).
  - "Yarkovsky effect": only a comment mentions it (`ForceField.cpp:185`); no Yarkovsky force is implemented in ForceField.
  - "Adaptive Adaptive Symplectic (AAS)": the code name is "AstDyn-Adaptive Symplectic", order 4 Yoshida-based (`include/astdyn/propagation/AASIntegrator.hpp:2-3`).
  - "IAU 2006/2000A": the code uses IAU 2006 precession (Fukushima-Williams) + a 20-term luni-solar nutation labelled 2000B (`src/coordinates/CelestialToTerrestrial.cpp:26-47, 51, 62, 83`).
  - Replace "relativistic effects (Einstein-Infeld-Hoffmann equations), planetary perturbations based on JPL DE440/DE441 ephemerides, and non-gravitational forces such as the Yarkovsky effect" → "the post-Newtonian (PPN, $\beta=\gamma=1$) correction of the Sun, planetary perturbations from the JPL DE441 ephemeris, and the perturbations of the most massive asteroids".
  - Replace "Adaptive Adaptive Symplectic (AAS) method" → "AstDyn-Adaptive Symplectic (AAS) method".
  - Replace "IAU 2006/2000A resolutions" → "IAU 2006 precession and a truncated IAU 2000B nutation".
- `00_abstract.tex:14` — NOT VERIFIABLE / TO FIX. "±2 meters for major planets over a 50-year span" and "sub-kilometer accuracy" have no source in the repo. Planets are read from DE441 SPK (`include/astdyn/ephemeris/DE441Provider.hpp:3`), so a "planet vs Horizons" agreement would test the reader, not the dynamics. Proposed replacement, from `IOccultLibrary/VALIDAZIONE_ASTDYN_VS_HORIZONS.md` (produced by `bridge/tests/validation_*`): "Starting from JPL osculating elements, AstDyn reproduces the JPL Horizons astrometric positions of six asteroids to 0.00–0.26 mas over ±180 days (Bennu up to 1.9 mas)."

## 00_preface.tex

- `:4` "C++17" — TO FIX → "C++23" (`CMakeLists.txt:31` `set(CMAKE_CXX_STANDARD 23)`). Note: project CLAUDE.md says C++20; CMake is authoritative.
- `:20` "five main parts" — TO FIX → "six main parts": `en/main.tex:187-229` has six `\part` (incl. "Future Developments and Extensions").
- `:30` "203 Pompeja" case study — NOT VERIFIABLE here (other chapter).
- `:51` "Chapter 20 (Examples)" — TO FIX → "Chapter 21" (`main.tex:212-217`: 16 arch, 17 core, 18 library types, 19 parsers, 20 API, 21 examples). `:59-60` Ch.16/17 — CORRECT.
- `:89` "Eigen, Boost" — CORRECT (`CMakeLists.txt:87,101`).
- `:93` "[LICENSE TO BE DETERMINED]" — TO FIX → "the GNU General Public License v3" (`astdyn/LICENSE:1-2`).
- `:96` URL `manvalan/ITALOccultLibrary` — TO FIX → `https://github.com/ITALOccult/AstDyn` (`CMakeLists.txt:10` HOMEPAGE_URL, `git remote -v`).
- `:105` "November 2025" — date only; update at release.

## 01_introduction.tex

- `:4 \section{What is Celestial Mechanics?}` — Background, CORRECT. `:50` "implements all three approaches… emphasis on perturbation theory" — overstated: no Lagrange-point/special-solution module found in `include/astdyn`; integration is the core. Suggest "with emphasis on high-accuracy numerical integration".
- `:52 \section{Overview of the AstDyn Library}` — TO FIX.
  - `:71` "accurate ΔT models" → code has a leap-second table 1972–2017, USNO rubber-second table 1961–1972 and Espenak–Meeus ΔT before 1961 (`src/time/TimeScale.cpp:76-117, 419-453`). Replace with "Conversions between UTC, TAI, TT, TDB and UT1 (built-in leap-second table, 1961–1971 UTC offsets, ΔT polynomials before 1961)".
  - `:73` "Delaunay representations" — not provided (Delaunay appears only in a comment, `src/propagation/PlanetaryPeriodicPerturbations.cpp:314`). Code has Keplerian, Cartesian, equinoctial, cometary (`include/astdyn/coordinates/*Elements.hpp`). Replace "Delaunay" → "cometary".
  - `:77` "Gauss's method" — CORRECT (`orbit_determination/GaussIOD.hpp`); Gooding also exists (`GoodingIOD.hpp`).
  - `:79` "VSOP87 and DE440/441" — VSOP87 is in `PlanetaryEphemeris` (`src/ephemeris/PlanetaryEphemeris.cpp`), JPL is DE441 SPK (`DE441Provider.hpp:3`). Replace "DE440/441" → "JPL DE441 (SPK)".
  - `:95` AstDynEngine — CORRECT (`include/astdyn/AstDynEngine.hpp`).
  - `:138 Dependencies` — incomplete: CURL, SQLite3, LibXml2, ZLIB are REQUIRED (`CMakeLists.txt:108,169-171`), nlohmann_json optional/fetched (`:111`). Boost components filesystem/program_options/date_time CORRECT (`:101-105`); GTest optional CORRECT (`:180`).
- `:150 \section{Applications}` — `:165` "100 observations, RMS 0.66 arcsec" NOT VERIFIABLE (no reproducible source traced).
- `:202 \section{Validation and Accuracy}` — `:207` "Δa = 578 km, Δe = 0.0006, Δi = 5''" NOT VERIFIABLE. Suggest replacing the bullet with the Horizons result quoted above (VALIDAZIONE_ASTDYN_VS_HORIZONS.md).
- `:214 \section{Getting Started}` — TO FIX.
  - `:221-222` → `git clone https://github.com/ITALOccult/AstDyn.git` / `cd AstDyn`.
  - `:230-231` library sizes/symbol count — NOT VERIFIABLE (build-dependent); remove.
  - `:238-267` Quick Example does not compile: `propagation::KeplerianElements` has fields `semi_major_axis, eccentricity, inclination, longitude_ascending_node, argument_perihelion, mean_anomaly, gravitational_parameter`, `epoch` is `time::EpochTDB` (`include/astdyn/propagation/OrbitalElements.hpp:39-48`), not `a,e,i,Omega,omega,M,gm`; `Propagator` has no default constructor (needs integrator + ephemeris, `Propagator.hpp:57-59`); `propagate_keplerian` takes `physics::KeplerianStateTyped<Frame>` and `time::EpochTDB` and returns Keplerian elements, no `.position/.velocity` (`Propagator.hpp:69-72, 282-294`). Needs rewriting against the current API (the header's own example `Propagator.hpp:36-47` is the closest model).
- `:271 \section{Organization…}` — TO FIX: "Chapters 16-20 (Part IV)" → "Chapters 16-21"; "Chapters 21-23 (Part V)" → "Chapters 22-26", plus Part VI (Ch.27, future) (`main.tex:211-229`).

## 02_time_systems.tex

- `:6 Why Multiple Time Systems?` — Background, CORRECT.
- `:17 Julian Day Number` — TO FIX. `:28` "November 26, 2025, 00:00 UTC ≈ JD 2460638.5" is wrong: astropy gives JD 2461005.5 (MJD 61005.0). `:42` MJD_J2000 = 51544.5 CORRECT (`Constants.hpp:58`). MJD = JD − 2400000.5 CORRECT (`epoch.hpp:73,77`).
- `:47 Universal Time (UT)` — Background CORRECT. Implementation note to add: DUT1 comes from `get_dut1` (`TimeScale.cpp:279-312`); without a loaded IERS file it uses a 6-point built-in table 2020–2025 and **returns the last value (−0.15 s, marked "approximate") for any later date** (`TimeScale.cpp:206-211, 292-295`). See code errors.
- `:101 Atomic Time Scales` — mostly CORRECT: TT = TAI + 32.184 s (`TimeScale.hpp:32`, `TimeScale.cpp:129-135`); 37 s CORRECT (`TimeScale.cpp:453`). TO FIX in `:129-141`:
  - formula `0.001658 sin g + 0.000014 sin 2g` CORRECT (`TimeScale.cpp:157`); code uses g = 357.528° + 35999.050° T (`:154`), equivalent to the manual's 0.9856003°/day (35999.050/36525 = 0.98560027). Measured: code formula vs `erfa.dtdb` (geocentre) over MJD 40000–70000: max diff 3.6e-5 s.
  - "includes both periodic and secular terms" and "accumulates over long time spans" are wrong: the implemented relation is purely periodic, bounded by ~1.7 ms. Replace `:129` with "The relationship between TDB and TT is, to the precision used in AstDyn, purely periodic (Fairhead & Bretagnon approximation):" and `:141` with "The difference is bounded by about 1.7 ms and does not accumulate."
- `:143 Time Scale Relationships` — CORRECT.
- `:171 Implementation in AstDyn` — CORRECT: `EpochUTC::from_mjd` (`epoch.hpp:72`), `to_tdb(EpochUTC)` (`TimeScale.hpp:213`), `.mjd()` (`epoch.hpp:76`), `tt_to_tai` (`TimeScale.hpp:142`). Suggest using `time::to_ut1(EpochUTC)` (`TimeScale.hpp:292`) and `constants::SECONDS_PER_DAY` instead of the hand-coded `86400.0`.
- `:196 Leap Second Table` — CORRECT (values match `TimeScale.cpp:451-453`; full table 1972–2017 checked against `erfa.dat`: no mismatch). Add: the table is built in and can be extended with a file "MJD TAI-UTC" via `load_leap_seconds(path)` (`:457-475`).
- `:215 Delta T Approximations` — TO FIX (formulas not in code). Replacement text: "Before 1972 UTC is reconstructed as follows: 1961–1971 from the USNO TAI−UTC offset/rate table; before 1961 the time is taken as UT and converted with the Espenak–Meeus ΔT polynomials (1860–1961), a constant 13.7 s before 1860 (`TimeScale.cpp:83-117`). No extrapolation is applied after the last tabulated leap second (TAI−UTC stays 37 s)." 1961–1971 values verified against `erfa.dat`: max diff 1.8e-15 s.
- `:233 Practical Considerations` — `:250` "~15'' in RA per second" NOT VERIFIABLE as written (a main-belt asteroid moves ~tens of arcsec per hour, not per second); suggest deleting the number or stating it for a specific object.
- `:255 Example: Time Conversion Chain` — TO FIX: `:276` "Output: MJD (TDB): 61000.520833" is wrong. astropy: 2025-11-26 12:30 UTC → MJD(TDB) 61005.521634. Replace with `// Output: MJD (TDB): 61005.521634`. (Code chain = UTC+37 s+32.184 s+TDB−TT, same model; TDB−TT term verified above.)
- `:279 Further Reading` — CORRECT.

## 03_coordinate_systems.tex

- `:4–:117` (concepts, equatorial, ecliptic) — Background, CORRECT.
- `:119 Transformation Between Systems` — CORRECT with precision note: ε = 84381.448'' (IAU 1976, defines ECLIPJ2000), `Constants.hpp:141`, `ReferenceFrame.hpp:176,211-213`; no frame bias (`ReferenceFrame.hpp:461-469`). Matrix R_x(−ε) equals code `rotation_x(-OBLIQUITY_ECLIPJ2000)` (passive convention, `ReferenceFrame.hpp:79-88`). Suggest replacing "ε ≈ 23.43929°" by "ε = 84381.448'' = 23.4392911° (IAU 1976 value that defines the ECLIPJ2000 frame used by JPL, AstDyS and NEODyS; applied to ICRF axes without frame bias)".
- `:138 Implementation` — TO FIX: `math::Vector3` only has `from_si` (`include/astdyn/math/frame_algebra.hpp:19`); `from_au` / `from_au_d` do not exist on it. Rewrite as `math::Vector3<core::ECLIPJ2000, physics::Distance>::from_si(x_m, y_m, z_m)`. `transform_pos/transform_vel<From,To>` CORRECT (`ReferenceFrame.hpp:415-439`).
- `:162 The J2000.0 Reference Frame` — Background CORRECT.
- `:212 Practical Considerations` — partly TO FIX: `ecliptic_to_j2000()` exists (`ReferenceFrame.hpp:211`). `icrs_to_j2000()` exists but is **inverted** (see code errors) and is not used by the ecliptic↔equatorial path. Add a sentence: "AstDyn treats the equatorial frame as ICRF (tag `GCRF`) and does not apply the FK5 frame bias between ecliptic and equatorial coordinates, as JPL does." `:235` "precession, nutation, GCRS" CORRECT (`CelestialToTerrestrial.cpp:83-158`).
- `:237 Summary` — CORRECT.

## 04_reference_frames.tex

- `:4 Introduction`, `:23 ICRS` — Background. `:43` bias ~20 mas: CORRECT order (code components 16.6/6.8/14.5 mas, `ReferenceFrame.hpp:139-141`). `:34` "212 sources", `:37` "microarcsecond" NOT VERIFIABLE from code (background).
- `:50 The J2000.0 Equatorial Frame` — TO FIX:
  - `:52` "default frame in AstDyn" and `:318/355` "Default: Heliocentric J2000.0 equatorial": the propagator integrates heliocentric **ECLIPJ2000** in AU/day (`Propagator.hpp:234-245`, `ForceField.cpp` central term `-central_body_gm*pos`). Replace `:318` → "Integration frame: heliocentric mean ecliptic J2000 (ECLIPJ2000), AU and days; input/output states may be in any supported frame and are rotated on entry/exit." Same at `:355`.
  - `:121` "difference < 1e-6 AU" — wrong. Measured with astropy (builtin ephemeris, 2000–2050): Sun–barycentre distance 0.00062–0.0092 AU. Replace with "the Sun is displaced from the barycentre by up to about 0.01 AU (mainly Jupiter)".
- `:123 The Ecliptic Reference Frame` — CORRECT (background).
- `:159 Transformations…` — TO FIX `:186`: "ε₀ = 23°26'21.406'' = 23.4392911°" is internally inconsistent (21.406'' = 23.4392794°). Code ECLIPJ2000 uses 84381.448'' (`Constants.hpp:141`). Replace → "ε₀ = 23°26'21.448'' = 23.4392911° (IAU 1976; this is the value that defines the ECLIPJ2000 frame. The IAU 2006 value 84381.406'' is used only in `mean_obliquity()`, `ReferenceFrame.hpp:178-190`)". Matrix at `:172-176` CORRECT (= `rotation_x(ε)`, `ReferenceFrame.hpp:201-204`).
- `:194 Precession` — Background; "IAU 2006 precession" CORRECT (`CelestialToTerrestrial.cpp:51`).
- `:236 AstDyn Implementation` — TO FIX: header is `astdyn/coordinates/ReferenceFrame.hpp`; `equatorial_to_ecliptic`, `ecliptic_to_equatorial`, `precession_matrix_j2000_to_date` do not exist (grep: no hits). Use `ReferenceFrame::j2000_to_ecliptic()` / `ecliptic_to_j2000()` (`:201,211`) or `transform_pos<core::GCRF, core::ECLIPJ2000>`; precession is available only inside `coordinates::gcrf_to_itrf` / `bpn_matrix` (`CelestialToTerrestrial.cpp:84,155`). "Output: 1.23e-16" NOT VERIFIABLE; drop.
- `:265 Other Frames` — Background; `:285-286` (1.58°, 60%) NOT VERIFIABLE from code.
- `:302 Practical Considerations` — `:309` "1e-10 AU per transformation" NOT VERIFIABLE (no source); remove. `:343` "OpticalObservation handles these transformations automatically": `OpticalObservation.hpp` is a proxy header for a data structure (`:3`); topocentric→geocentric is done in `ObservatoryDatabase.cpp:56` via `gcrf_to_itrf`. Rephrase: "observer positions are computed by `ObservatoryDatabase` (ITRF→GCRF with IAU 2006/2000B, ERA and DUT1)".
- `:345 Summary` — fix item 6 as above.

## A_constants.tex

- `:6 Fundamental Constants` — CORRECT: c, au, k, J2000, MJD2000 (`Constants.hpp:52,58,96,99,105`). GM_sun in au³/d² = k² = 2.9591220828559e-4 (`Constants.hpp:251`; computed, also equals GM_SUN·86400²/au³ to 13 digits). ε₀ = 23.43929111° = 84381.448'' = `OBLIQUITY_ECLIPJ2000` (`:141`); add "(IAU 1976, defines ECLIPJ2000; IAU 2006 value 84381.406'' in `OBLIQUITY_J2000`, `:128`)". `:4` "IAU 2015 and DE440/441" — header says "IAU 2015 and JPL DE431" (`Constants.hpp:8,156`).
- `:28 Planetary Gravitational Parameters` — TO FIX.
  - The GM column matches `Constants.hpp:160-193` exactly, but those are labelled DE431 in code (`:156`), not DE440 (`:30` of the appendix).
  - **The propagator does not use this table for planets**: `ForceField.cpp:118,213` and `MultiBodyPropagator.cpp:77` call `PlanetaryEphemeris::planet_gm` → `PlanetaryData::getGM` (`PlanetaryEphemeris.hpp:106`), whose values differ: Sun 1.32712440041279419e11, Mars 42828.37362, Saturn 37940585.2, Uranus 5794549.007, Neptune 6836534.064, Moon 4902.80007 (`include/astdyn/ephemeris/PlanetaryData.hpp:39-49`). The Sun term uses k² (`ForceField.cpp:67`). Proposed: the appendix should list the `PlanetaryData.hpp` values as "used in the force model" and state GM_sun = k². (Which set is exactly DE440 could not be verified: no DE440 GM file in the repo.)
  - Inverse mass ratio column: Mercury, Venus, EMB, Mars, Jupiter…Pluto match `Constants.hpp:269-293`; Earth 332946.05 and Moon 27068700.38 are not in code. The column is inconsistent with the GM column: GM_sun/GM gives Mercury 6023657.9 (table 6023600.0), Mars 3098703.5 (3098708.0), Pluto 1.3605e8 (1.35e8) (computed). The ratios are used only in `PlanetaryPeriodicPerturbations.cpp:250`.
- `:58 Time Scale Definitions` — CORRECT (`Constants.hpp:61,74,77,83`).
- `:65 Relativistic Parameters` — CORRECT: 2GM_sun/c² = 2.95325 km (computed 2.9532500770 km from `Constants.hpp:320`); β=γ=1 default (`PropagatorSettings.hpp:36-37`).

## ScientificReferenceManual.tex

- `:36 Equations of Motion` — TO FIX: `:45` "Einstein-Infeld-Hoffmann" → "Schwarzschild PPN term of the Sun (β, γ configurable)" (`ForceField.cpp:137-148`). `:46` "Solar Radiation Pressure: Cannonball model" — no SRP in ForceField or PropagatorSettings (grep "srp|radiation": no hits) → OBSOLETE/remove. Missing: asteroid perturbers, optional Sun J2 (`ForceField.cpp:150-160`).
- `:51 RKF78` — TO FIX: code advances with the 8th-order solution (`Integrator.cpp:189` `y = y8`), error is max-norm of |y8−y7| scaled by max(|y|,|y8|,1) (`:166-173`), step factor 0.9·(TOL/ε)^{1/8} CORRECT (`:187,195`), step clamped to [h_min,h_max] and a step at h_min is accepted even if ε>TOL (`:180-185`). Replace `:65` "$\mathbf{y}_{n+1}=\mathbf{y}_n+h\sum b_i k_i$" with the 8th-order weights $\hat b_i$ and swap the error line accordingly.
- `:80 Implicit Gauss-Legendre` — TO FIX: s = 3 stages (order 6), `GaussIntegrator.hpp:81`; the implicit system is solved by fixed-point (Picard) iteration, not Newton (`GaussIntegrator.cpp:252-263`). Replace "simplified Newton-Raphson iteration" → "fixed-point (Picard) iteration" and "Stages s=4" → "s=3"; delete the Jacobian line `:92`.
- `:105 STM` — CORRECT (2-body and direct N-body Jacobian signs match ∂a/∂r for a = −μρ/ρ³; `StateTransitionMatrix.cpp:335-339` adds planetary terms).
- `:126 Differential Correction` — mostly CORRECT; add line search (`DifferentialCorrector.hpp:138`) and convergence on |ΔRMS| < 0.001'' or correction norm < 1e-6 AU, max 20 iterations (`:31-32,49,184-186`).

## Code errors found

1. `src/time/TimeScale.cpp:206-211, 292-295` + no caller of `load_dut1_data(path)` in astdyn/src or the bridge: DUT1 for any date after 2025-01-01 is the constant −0.15 s ("approximate"). Used by occultation geometry and observatory positions (`OccultationLogic.cpp:218,444,458`, `OccultationMapper.cpp:28,42,224`, `ObservatoryDatabase.cpp:56`). Impact: each 0.1 s of DUT1 error rotates the Earth by 1.5'', ≈46 m at the equator (465 m/s × 0.1 s).
2. `include/astdyn/coordinates/ReferenceFrame.hpp:134-158`: `j2000_to_icrs()` returns the ICRS→J2000 matrix (equals `erfa.bp06` rb, GCRS→mean J2000, to 0.09 mas; differs from rb^T by 33 mas). Names inverted. Used in `get_rotation<GCRF,ITRF>` (`:477-486`) and `get_transformation`; no caller found in src → impact currently none, latent 23 mas.
3. `ReferenceFrame.hpp:254-271, 304-330, 477-497`: `j2000_to_itrf_simple`/`get_rotation<…ITRF>` pass a TDB MJD as UTC with DUT1=0 and no precession-nutation. Unused in src (real path is `coordinates::gcrf_to_itrf`); latent.
4. `ReferenceFrame.hpp:364-381` `gmst()`: computes GMST0 with T at the instant and then adds 1.0027379·frac — double counting. Measured vs `erfa.gmst82`: up to 0.94° error within a day. Unused (grep), latent.
5. `CelestialToTerrestrial.cpp:151-152`: polar motion is identity (ignored).
6. `Constants.hpp:89` `CURRENT_UTC_TAI_DIFF_SECONDS = 37.0`: UTC−TAI is −37 s; misnamed sign (not used in TimeScale.cpp).
7. Two inconsistent planetary GM tables: `Constants.hpp:160-193` (used by STM, `StateTransitionMatrix.cpp:335-339`) vs `PlanetaryData.hpp:39-49` (used by ForceField/MultiBodyPropagator). STM partials and dynamics use slightly different GMs (e.g. Saturn 37940584.8418 vs 37940585.2); negligible on partials, but a single source should be used.

## Numbers in the manual that are not reproducible

- Abstract: "±2 m for major planets over 50 years", "sub-kilometer accuracy".
- Ch.1: Pompeja "100 observations, RMS 0.66''", "Δa = 578 km, Δe = 0.0006, Δi = 5''"; "libastdyn.a 1.5 MB, 1232 symbols", "877 KB".
- Ch.2: "JD 2460638.5" for 2025-11-26 (actual 2461005.5); "Output: 61000.520833" (actual 61005.521634); "~15'' per second" RA.
- Ch.4: "Round-trip error 1.23e-16 AU"; "1e-10 AU per transformation"; "< 1e-6 AU" helio/bary (measured 0.0006–0.009 AU).
- App. A: inverse-mass-ratio column inconsistent with GM column (Mercury, Mars, Pluto).
