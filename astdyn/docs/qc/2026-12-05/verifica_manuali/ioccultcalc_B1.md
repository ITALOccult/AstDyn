# Audit B1: IOccultCalc English manual, ch. 01–09

Scope: `/Users/michelebigi/Development/ASTDYN/IOccultCalc/docs/manual/chapters/` 01, 02, 02b, 03, 04, 04b, 05, 06, 07, 08, 09.
Paths are abbreviated as follows. AD = `IOccultLibrary/astdyn`, BR = `IOccultCalc-app/bridge/src/ioccultcalc_bridge.cpp`, APP = `IOccultCalc-app/Sources/IOccultCalc`.

Measurements I ran (scripts in `scratchpad/b1test/`):
- **M1.** I compiled `AD/src/coordinates/CelestialToTerrestrial.cpp` with clang++ `-std=c++23`, called `bpn_matrix()` and compared it with ERFA 2.0.1.5 `pnm06a` (IAU 2006/2000A). The difference is 4.29, 3.54, 6.51, 9.65, 3.47 and 2.52 mas at JD_TT 2451545.0, 2460676.5, 2461000.5, 2461400.5, 2462502.5 and 2465000.5. For reference, ERFA's own `pnm00b` differs from `pnm06a` by 0.3–1.2 mas.
- **M2.** I compared the AstDyn TDB−TT formula (`TimeScale.cpp:145-160`) with `eraDtdb` (geocentric) over 2020–2030. The largest difference is 35 µs.
- **M3.** I parsed the DAF summaries of the default `~/.ioccultcalc/ephemerides/de440s.bsp` with my own reader:
  - 14 Type-2 segments: barycentres 1–10, plus 199, 299, 301 and 399.
  - Coverage about 1850–2150.
  - Records:
    - EMB (3): 16 d, 13 coefficients
    - Earth and Moon relative to EMB (399, 301): 4 d, 13 coefficients
    - Jupiter (5): 32 d, 8 coefficients
    - Mercury barycentre (1): 8 d, 14 coefficients
  - No asteroids.
- **M4.** Arithmetic checks with Python. The results are quoted where they are used below.

## Key fact: the app does not use DE441 for the planets

The default planetary file is `de440s.bsp`:
- `APP/Services/DataFiles.swift:11-13`
- `APP/Views/SettingsView.swift:100,383,392`

The class `DE441Provider` reads whatever SPK it is given (`AD/src/ephemeris/DE441Provider.cpp:38-48`). The DE441 small-body files (`sb441-n16` / `sb441-n373s`) are used only for the asteroid perturbers (BR:147-165).

---

## 01_introduction.tex
- `:4 \section{Motivation and Scope}`. **NOT VERIFIABLE / TO FIX.**
  - The claims about Occult (VSOP87 with about 100 terms, two-body propagation, 5–10 km) and the "±0.5–1 km" design goal have no source in the repository.
  - "MIT license" conflicts with `AD/LICENSE`, which is GPL v3. `IOccultLibrary/LICENSE` is MIT. The owner must decide which one applies.
- `:45 \section{Precision Requirements}`. **OBSOLETE / NOT VERIFIABLE.**
  - "With VSOP87D: < 0.1 km" describes the old code.
  - All budget numbers and the table (including "IOccultCalc v2.0 … 2–10 s") are unsourced.
- `:97 \section{Overview of Methods}`. **TO FIX.**
  - These are not in the code: VSOP87D/ELP2000 (planets come from an SPK, see the key fact), diurnal aberration (no "diurnal" in `AD/src`), Shapiro delay (no hit), "IAU 2000A" (see 09), "Equation of the equinoxes" (the code is CIO-based, `CelestialToTerrestrial.cpp:124-159`), "Unscented Transform" and "Solar radiation pressure" (no hits in `AD/src` or `AD/include`).
  - "Yarkovsky (optional)" is correct (`PropagatorSettings.hpp:46-47`; off by default, BR:800).
- `:199 \section{Software Architecture}`. **TO FIX.**
  - Replace "modern C++17" with C++23 (`AD/CMakeLists.txt:31`). The app is Swift and calls a C bridge (BR).
  - FAST/STANDARD/HIGH/REFERENCE levels: not found in `core/Enums.hpp`.
  - libcurl and libxml2 are both required (`AD/CMakeLists.txt:108,170`).
- `:228 \section{Validation Strategy}`. **TO FIX.** Point to the real AstDyn validation (`VALIDAZIONE_ASTDYN_VS_HORIZONS.md`, Horizons comparison 0.00–0.26 mas). Chapter 16 is not audited here.
- `:241 \section{Notation and Conventions}`. **CORRECT** for c, AU and k (`Constants.hpp:96,99,105`). "IAU 2015/CODATA 2018" is NOT VERIFIABLE.
- `:268 \section{Organization}`. Must be regenerated once the chapters are pruned.

## 02_coordinate_systems.tex
- `:4 Introduction`. **TO FIX.**
  - Replace `"The dynamical frame for planetary ephemerides (VSOP87 in ecliptic J2000)"` with: "Planetary positions from JPL SPK (default `de440s.bsp`), ICRF, barycentric; asteroid orbits integrated in heliocentric ECLIPJ2000".
  - Evidence: `PropagatorSettings.hpp:44` (`integrate_in_ecliptic=true`) and BR:106-115.
- `:18 Celestial Coordinate Systems`. **TO FIX.**
  - The ICRS and J2000 text is generic. The frame bias is not a separate step: it is built into the Fukushima–Williams angles (`CelestialToTerrestrial.cpp:51-60,93`).
  - Replace `"\epsilon_0 = 23°26'21''.406 = 84381''.406 …"` and `"This value is fundamental to VSOP87 theory and is used throughout \ioccultcalc{}."` with: "The ECLIPJ2000 frame (AstDyS/JPL elements) is defined by ε = 84381.448″ (`Constants.hpp:141`, `ReferenceFrame.hpp:201-214`). 84381.406″ (IAU 2006) is used only as the constant term of the precession obliquity (`CelestialToTerrestrial.cpp:58`)."
  - The matrix at :149-155 is wrong. Labelled `R_x(-ε)`, it shows `(c, s; −s, c)`, which by its own definition at :374 is `R_x(+ε)`. Replace it with the matrix in 02b:131-136.
  - The Venus example (:163-176) is wrong. The correct values are y_eq = 0.4389, z_eq = **+0.2302** AU, α = 41.6°, δ = +19.2° (M4, ε = 84381.448″). The manual gives z = −0.1628, α = 43.4°, δ = −13.5°.
- `:178 Earth-Fixed Coordinate Systems`. **TO FIX (partly CORRECT).**
  - WGS84 a and f are correct (`GeodeticTypes.hpp:54`, `Constants.hpp:114,117`).
  - The shadow point does not use the iterative algorithm (Alg. cart_to_geodetic). It intersects the ellipsoid and then applies the closed form for h = 0, φ = atan2(sin φ′, (1−e²) cos φ′) (`CelestialToTerrestrial.cpp:183-204`, `GeodeticTypes.hpp:62-64`).
- `:273 Transformation Celestial–Terrestrial`. **TO FIX.**
  - The order W·R·Q is correct (`CelestialToTerrestrial.cpp:155-159`). The ERA formula is correct (`:136-144`, `OccultationMapper.cpp:31`).
  - In Q, replace `R_z(-E)·R_y(d)·R_z(E)` with `R_z(-(E+s))·R_y(d)·R_z(E)`, s = −XY/2, with X and Y taken from the bias-precession-nutation (BPN) matrix (`:118-133`).
  - Polar motion: W = identity in the code (`:151-153`). Replace `"(introduces error ~0.3 mas ≈ 10 m)"` with: "AstDyn sets x_p = y_p = 0; an EOP of 0.3″ would move the ground track by ≈ 9 m". 0.3″ × 6378 km ≈ 9.3 m (M4). The manual's "mas" is wrong by 1000×.
  - The GAST alternative does not exist in the code.
- `:368 Rotation Matrices`. **CORRECT.** Same convention as SOFA (`CelestialToTerrestrial.cpp:16-23`).
- `:411 Spherical Coordinates`. **CORRECT** (generic). Horizontal coordinates: not audited in code.
- `:447 Angular Separation`. **TO FIX.** Replace `"10'' AU ≈ 1496 km"` with "4.99″ at 2 AU ≈ 7240 km" (M4: 7238 km).
- `:474 Position Angle`. Generic formula. The occultation PA in the code is `atan2(vx, vy)` of the shadow velocity (`OccultationLogic.cpp:408`), which is a different quantity.
- `:482 Implementation Notes`. Generic and acceptable. No check for "Coordinate validation" was found.
- `:504 Precision Budget`. **TO FIX (wrong physics).**
  - Errors in Earth orientation move the ground track. They do not scale with the distance to the asteroid. A 10 ms UT1 error gives 7.292e-5 rad/s × 6378 km × 0.01 s ≈ **4.7 m**, not "450 km" (M4).
  - Measured precession-nutation error: ≤ 9.7 mas (M1), which is ≤ 0.30 m on the ground.
  - Replace the whole table and the sentence "UT1 prediction dominates (~450 km)".
- `:535 Implementation in \ioccultcalc{}`. **OBSOLETE.** None of the listed functions exist. The real ones are:

  | Function | Location |
  |---|---|
  | `ReferenceFrame::j2000_to_ecliptic` / `ecliptic_to_j2000` | `ReferenceFrame.hpp:201-214` |
  | `bpn_matrix`, `cip_xy`, `cip_rotation` | `CelestialToTerrestrial.cpp:84-134` |
  | `earth_rotation_angle` | `:136` |
  | `polar_motion_rotation` (identity) | `:151` |
  | `gcrf_to_itrf` | `:155` |
  | `shadow_point` | `:165` |
  | `Ellipsoid::wgs84`, `to_geodetic` | `GeodeticTypes.hpp:54,62` |

  Also: there is no `icrsToJ2000`, and the nutation does not have "106 terms" (see 09).
- `:561 Summary`. **TO FIX.** Change the obliquity line and the "450 km" line as above.

## 02b_celestial_mechanics.tex
- `:6 Celestial Coordinate Systems`. **CORRECT** for the IAU 2006 ε(T) polynomial (it matches `epsa`, `CelestialToTerrestrial.cpp:58-59`) and for the ecl↔eq matrices (:131-163). **OBSOLETE** for `:90 "Critical Discovery (2024)… 58 million km…"`, which describes a bug in the old library: delete it. The Sun–SSB "1–2 R_⊙" figure is NOT VERIFIABLE.
- `:208 Time-Dependent Coordinate Systems`. Generic. "~300 sources, 0.02 mas" is NOT VERIFIABLE.
- `:239 Proper Motion and Parallax`. **TO FIX.**
  - The code propagates a 3-D linear space motion from the Gaia epoch, with parallax taken from the observer position. Radial velocity is not used (`GaiaDR3Catalog.cpp:135-166`).
  - The code also applies a magnitude-dependent rotation of the Gaia frame for G < 13 stars, which is missing from the manual (`OccultationLogic.cpp:106-137,557-579`).
  - The formula with k = 4.74047 is not used.
- `:295 Aberration and Light-Time`. **TO FIX.**
  - Annual aberration: full relativistic formula (`AstrometricCorrections.cpp:10-28`) with the barycentric velocity of the Earth (`OccultationLogic.cpp:196-200`). Units are consistent (m/s ÷ (C_LIGHT km/s × 1000)), but the "Wait:" comment at `:15-17` is stale.
  - Diurnal aberration is not implemented.
  - Light time: 5 fixed iterations, which include the Sun's motion (`Astrometry.cpp:158-169,204-222`). It is not "2 iterations".
  - `:339 "Recent Implementation… 500–15,000 km"` is OBSOLETE: delete it.
- `:341 Gravitational Light Deflection`. **TO FIX.**
  - Replace the Klioner formula at :359-361 with the one the code uses (ERFA `eraLd`, source at infinity):
    - n′ ∝ p + w(e − (p·e)p)
    - w = (2GM/c²)/(d(1 + p·e))
    - e is the unit vector from the Sun to the observer, d is the Sun–observer distance.
    - Source: `AstrometricCorrections.cpp:30-53`.
  - Only the Sun is included (`OccultationLogic.cpp:565-571`). "Planets (when very close)" is false.
  - `:376 "Shapiro delay… 1–5 km"` is false: there is no Shapiro term in AD.
- `:378 Coordinate Systems in Practice`. **TO FIX.**
  - AstDyn does not use the SPICE toolkit. It reads SPK types 2, 13 and 21 natively (`SPKReader.cpp:132-179`).
  - "58 million km" lesson: OBSOLETE.
  - The "IOccultCalc Implementation" list is **CORRECT** if "from SPICE" is changed to "from SPK via DE441Provider".
- `:414 Summary`. **CORRECT** (generic).

## 03_time_systems.tex
- `:4, :18, :62` Introduction, hierarchy, TAI. **CORRECT** (generic). The TAI facts are NOT VERIFIABLE from code.
- `:76 UTC`. **TO FIX.**
  - The table of leap seconds is built into the code up to 2017-01-01 (37 s) (`TimeScale.cpp:419-459`). A user file can be loaded (`:441-455`), but nothing in AD, BR or APP calls `load_leap_seconds` with a path.
  - Before 1972 the code also implements the 1961–1972 rubber-second UTC and ΔT polynomials (`:82-117`). This should be added to the manual.
- `:134 UT1`. **TO FIX (code limitation).**
  - The code has no Bulletin A or finals2000A in use. DUT1 is a table of 6 built-in values, 2020–2025; the last one is −0.15 s "(approximate)" and is held constant for every later date (`TimeScale.cpp:195-213,279-311`). Nothing calls `load_dut1_data(path)`, and `~/.ioccultcalc/iers/` is empty.
  - Replace the "Usage in \ioccultcalc{}" bullets accordingly.
  - The UT1−UTC plot is "schematic" with invented data: delete it or mark it as illustrative.
- `:208 TT`. **CORRECT** (`Constants.hpp:86`). The example 12:01:09.184 is correct. `:236 "VSOP87 uses TT"` is OBSOLETE.
- `:241 TDB`. **TO FIX.**
  - The code uses the 2-term formula (`TimeScale.cpp:145-160`, g = 357.528° + 35999.050° T). The "Full IAU 2006 formula" is not implemented.
  - The model error is ≤ 35 µs over 2020–2030 (M2), not "< 1 µs".
- `:282 Julian Date`. **TO FIX.**
  - The code uses Fliegel–Van Flandern (`TimeScale.cpp:50-59`).
  - Example `"JD = 738956 + 365 + 21.770833 − 13 − 1524.5 = 2460636.270833"` → "JD = 2462150 + 367 + 21.770833 − 13 − 1524.5 = 2461001.270833" (M4: ⌊365.25·6741⌋ = 2462150, ⌊30.6001·12⌋ = 367).
- `:334 Conversions in Practice`. **TO FIX.**
  - The listed code is pseudo-code of the old library. The real API is `utc_to_tt`, `tt_to_tdb`, `to_ut1` and `get_dut1` (`TimeScale.hpp:192-214,292-294`).
  - The "TDB optional" caption is wrong: SPK lookups always use TDB (`DE441Provider.cpp:57`).
- `:398 Precision Considerations`. **TO FIX.**
  - UT1 rows: 10 ms ≈ 4.7 m, not 30 km; 50 ms ≈ 23 m, not 150 km (M4).
  - Timing rows: the error scales with the shadow speed, not with 3000 km/s.
  - `:425,:482 "~8 minutes for asteroid at 2 AU"` → "≈ 16.6 min" (M4).
  - The TT/TDB line (≈ 0.05 km) is consistent.
- `:429 Data Sources`. **TO FIX.**
  - Replace "includes table up to 2025" with "built-in to 2017-01-01".
  - The example finals line `"25 11 21 60636 …"` is wrong on two counts: MJD 60636 is 2024-11-21, and the line does not match the fixed-width format the parser reads (MJD at cols 7–14, UT1−UTC at cols 59–68, `TimeScale.cpp:233-238`).
- `:456 Summary`. Partly TO FIX: the "8 min" figure and the use of IERS data.

## 04_planetary_ephemerides.tex
- `:4 Introduction`. **TO FIX.** Default file and segments: see the key fact and M3. Sizes and coverage of DE441 are NOT VERIFIABLE in the repository. "343 asteroids" differs from the code's list of 373 DE441 perturbers (`De441Perturbers.hpp:3`, 373 records).
- `:19 JPL DE Overview`. History is NOT VERIFIABLE. The VSOP-vs-DE table, speeds and sizes are NOT VERIFIABLE or OBSOLETE.
- `:129 Chebyshev Interpolation`. **CORRECT** for the mathematics (`SPKReader.cpp:214-223`: T and U recurrences, x = (et − mid)/radius). The Earth coefficients at :228-235 (a₁ = −1.234567e7…) are invented: delete them.
- `:241 SPK Format`. **TO FIX.**
  - A Type-2 record holds MID, RADIUS and the coefficients (`SPKReader.cpp:219`), not "startJD, endJD, numCoefficients…".
  - Replace the "Typical values" with M3.
  - The NAIF table repeats 499 and 599. The code uses barycentres 1–9, Earth = 399 + 3 and Moon = 301 + 3 (`DE441Provider.cpp:20-34,61-75`).
- `:327 Coordinate Conversions`. **CORRECT**: barycentric → heliocentric (`PlanetaryEphemeris.cpp:37-48`), ε₀ = 23.4392911° = 84381.448″, which matches `Constants.hpp:141`.
- `:395 Precision Analysis`, `:461 Implementation Details`, `:533 Earth-Moon System`. **OBSOLETE** (VSOP87D and ELP2000): delete them.
- `:616 Implementation and Performance`. **TO FIX.**
  - The record is found by direct index, not by binary search (`SPKReader.cpp:216`).
  - The output is in metres (SI), not AU (`DE441Provider.cpp:98-101`).
  - The file is read with ifstream plus a record cache per body (`SPKReader.cpp:24,217,251`). It is not "550 MB mapped".
  - Benchmarks are NOT VERIFIABLE.
- `:675 Validation and Accuracy`. NOT VERIFIABLE: there is no source in the repository for the accuracy table.
- `:713` and `:739`, two sections titled "Comparison with Other Software". The first is **OBSOLETE** (it claims IOccultCalc = VSOP87D) and the second is NOT VERIFIABLE. Delete both or keep one without numbers.
- `:761 Summary`. **TO FIX** (default de440s, 373 perturbers in SB441).

## 04b_earth_position_optimizations.tex — OBSOLETE, delete the whole chapter
- `:6`, `:50`, `:81`, `:174`, `:254`, `:337`, `:413`, `:452`, `:505`.
- It describes old-library code that has no counterpart in AD: `spkezr_c`, `getEarthPositionWithCorrections`, the Lagrange cache and `src/spice_spk_reader.cpp` (grep finds no hits).
- The physics is also wrong:
  - "Aberration" is implemented as Earth light time minus v·Δt.
  - Shapiro is turned into a position shift v·Δt.
  - A 261,000 km Earth error and a 17.7″ asteroid error are reported as "PASS".
  - "DE440s intrinsic ~200 km".
- Nothing in it should be ported.

## 05_orbital_mechanics.tex
- `:17 Classical Elements`. **CORRECT.** Minor fix: replace `M = n(t - t_0)` with `M = M_0 + n(t - t_0)`.
- `:126 Equinoctial Elements`. **CORRECT.** The definitions match `EquinoctialElements.hpp:12-15,108-129`. The (472) Roma values are illustrative, not real AstDyS values (NOT VERIFIABLE as "from AstDyS"), but the arithmetic is consistent (M4).
- `:233 Cartesian State`. **CORRECT** (generic).
- `:300 Two-Body Motion`. **TO FIX.**
  - Replace `μ = GM_⊙ = 1.32712440018 × 10^{20}` with: "the central body uses μ = k², k = 0.01720209895 au^{3/2} d^{-1} (`Constants.hpp:105,252`; `PropagatorSettings.hpp:33`)".
  - Kepler solver: initial guess E₀ = M, tolerance 1e-12, **up to 100 iterations** (`kepler_solver.hpp:18-19,41-48`). A hyperbolic solver also exists (`:60-84`).
  - Example `"E_2 = 1.7039 rad"` → "E converges to 1.715698 rad (E₁ = 1.717289)", and `"= 101.3°"` → "= 106.65°" (M4).
- `:425 Energy and Period`. **TO FIX.** With the Gaussian k, T = 365.2569 a^{3/2} days (2π/k, M4), not 365.25.
- `:467 Perturbations Preview`. **TO FIX.** "Sun oblateness negligible" is wrong as a description: the code includes Sun J₂ = 2.2e-7 by default (`Constants.hpp:123`, BR:799). The Jupiter and Mercury figures are NOT VERIFIABLE.
- `:481 Summary`. **TO FIX.** The app converts the AstDyS .eq1 elements to Keplerian (IOC_Elements) and then to Cartesian (BR:106-115). "~10 km/year" is NOT VERIFIABLE.

## 06_numerical_integration.tex
This chapter duplicates AstDyn manual ch. 08 completely; keep AstDyn's version.
- `:15 Requirements`. NOT VERIFIABLE.
- `:33 RKF78`. **TO FIX.**
  - The code advances with the **8th-order** solution (`y = y8`, `Integrator.cpp:179-182`).
  - The error is max_i |y8 − y7| / max(|y|, |y8|, 1) (`:167-173`).
  - The step update 0.9 h (ε/err)^{1/8} is correct (`:187,195`).
  - App defaults: step 0.1 d, tolerance 1e-12 (BR:802-804). The engine default is 1e-13 (`AstDynEngine.hpp:55`).
  - The error-vs-step figure uses invented data: delete it.
- `:107 Dormand-Prince 8(5,3)`. **OBSOLETE.** It does not exist in AD.
- `:124 Symplectic`. **TO FIX.** There is no Yoshida-6. The code has SABA4 (`Enums.hpp:14`), AAS (Yoshida-4, `AASIntegrator.cpp:119-121`), Gauss, Radau, GRKN64 and RK4. The app exposes codes 0–6 (BR:117-141).
- `:149 Implementation`. **OBSOLETE** signature. The real constructor is `RKF78Integrator(step, tol, min_step, max_step)` (`Integrator.cpp:143-149`).
- `:171 Performance`, `:192 Summary`. NOT VERIFIABLE ("12 ms, 0.3 km").

## 07_perturbations.tex
This chapter duplicates AstDyn manual ch. 07; keep AstDyn's version and add a short note on the app defaults.
- `:4 Introduction`. NOT VERIFIABLE.
- `:8 N-Body Equations`. **CORRECT.** Direct plus indirect terms, as in `ForceField.cpp:121-128`.
- `:19 Force Model`. **TO FIX.**
  - Planets come from SPK, not VSOP87D. The Moon is a separate body (NAIF 301), not EMB/ELP2000 (`ForceField.cpp:107-113`).
  - Relativity: PPN Schwarzschild with β and γ (`:137-148`).
  - The "Not included" list is false. These are all **on by default** (BR:794-801):
    - asteroids: Pluto + 16 most massive, or N / a list drawn from the 373 (`AsteroidPerturbations.cpp:116-131`, BR:185-192)
    - Sun J₂ and Earth J₂ (`ForceField.cpp:150-176`)
  - Yarkovsky is optional (A2).
- `:37 Perturbation Magnitudes`. NOT VERIFIABLE (no source; not measured).
- `:59 Summary`. NOT VERIFIABLE.

## 08_relativistic_corrections.tex
- `:4 Introduction`. **TO FIX.** "Shapiro" is not in the code.
- `:14 Light-Time`. **TO FIX.** 5 fixed iterations with no convergence test, including the Sun's motion (`Astrometry.cpp:204-222`). Replace `"= 1246 s"` with "= 1247.5 s" (M4).
- `:44 Stellar Aberration`. **TO FIX.** The first-order component formula at :49 is not what the code uses: it uses the relativistic vector form (`AstrometricCorrections.cpp:19-27`). Diurnal aberration is not implemented.
- `:63 Light Deflection`. **TO FIX** as in 02b: Sun only, `eraLd` form, applied to every star in the search (`OccultationLogic.cpp:565-571`). The Jupiter figure is NOT VERIFIABLE.
- `:77 Shapiro`. Correct as information, but say "not implemented" (no hit in AD).
- `:87 Summary` table. **TO FIX.** The "Diurnal aberration: Yes" row is not implemented.

## 09_precession_nutation.tex
No AstDyn duplicate exists (AstDyn 03:235 only mentions nutation). Keep this chapter, corrected.
- `:4 Introduction`. **CORRECT.**
- `:14 IAU 2000A model`. **TO FIX.**
  - Precession: the code uses the Fukushima–Williams IAU 2006 angles (γ̄, φ̄, ψ̄, ε_A), which include the frame bias: BPN = R_x(−(ε_A+Δε))·R_z(−(ψ̄+Δψ))·R_x(φ̄)·R_z(γ̄) (`CelestialToTerrestrial.cpp:51-60,84-94`). It does not use the ψ_A/ω_A/χ_A form.
  - Nutation: **20 lunisolar terms** (`:26-47`), plus constant planetary offsets −0.135/+0.388 mas (`:48-49`) and the IAU 2006 J₂ rate adjustment (`:90-92`). It is not 106 terms, and not 2000A.
  - Dominant terms in the code table: 17.206″ (Ω, `:27`); **1.317″ for argument 2F−2D+2Ω** (`:28`); 0.228″ for 2F+2Ω (`:29`); **0.148″ for l′** (`:31`). The manual's "annual 1.3″, semiannual 0.6″" is wrong.
- `:56 Transformation Precision`. **TO FIX.** Replace the row `IOccultCalc & 106 & 0.2` with "AstDyn: 20 terms; measured 2.5–9.7 mas vs IAU 2006/2000A (M1)". That is ≤ 0.30 m on the ground (9.7 mas × 6378 km).
- `:74 Implementation`. **TO FIX.** Q is CIO-based, built from X and Y of the BPN matrix (`:110-134`). Costs and "cache" are NOT VERIFIABLE (no cache in this file).
- `:91 Summary`. **TO FIX.** Replace "0.2 mas … 0.6 km at 2 AU": orientation errors act on the ground, ≤ 0.3 m (M1).

---

## Italian version (`manual_it/chapters/`)
- Chapters 02, 02b, 03, 04, 04b, 05, 06, 07, 08 and 09 in `manual_it` are **byte-identical to the English ones** (`diff -q`). They are English text and were never translated.
- The original Italian stubs `0X_capitolo.tex` are empty (0 lines).
- `0X_sistemi_*.aux` files exist, but no `.tex` sources appear in git history (`git log --all -- docs/manual_it`).
- **Nothing in 02–09 would be lost.**

**Content that exists only in `01_introduzione.tex`:**
1. `:16` Scientific highlights (Phaethon 5.1 km, Hygiea, Sylvia, Haumea ring, Lutetia). NOT VERIFIABLE; the Sylvia satellites are attributed to occultations.
2. `:34` Table comparing Occult4 and IOccultCalc. The IOccultCalc column is wrong for today's code: "14 bodies", DOPRI853, "IAU2000A", "KML, XML Occult4" (the app exports JSON, `APP/Views/DashboardView.swift:52-53`).
3. `:57` Required precision by use case (<1 km / <500 m / <100 m) and error sources.
4. `:76-105` Design philosophy and a module list of the old library (obsolete).
5. `:107` **Typical workflow, 9 steps.** This is worth keeping, rewritten for the app: the star catalogue is a local Gaia SQLite file, not TAP (BR:222-234), and there is no KML.
6. `:125-190` Mathematical foundations:
   - ICRS/ICRF3.
   - Equation of motion with GM_⊙ = 1.32712440018e20 (code: k² and 1.327124400419394e20, `Constants.hpp:160,252`).
   - Table of perturbing bodies with GM values. Jupiter 1.2669e8 versus 126712764.1 in the code (`Constants.hpp:181`); Pallas, Ceres and Vesta values from other sources.
   - RKF78/DOPRI853 step formula.
7. `:221-285` Requirements, installation and a C++ "first use" example: obsolete API.
8. `:287-319` Conventions for notation, coordinates and time. Error: "JD: Julian Date (giorni da J2000.0)" is wrong.
9. `:321-348` **Resources and community links**: AstDyS, Gaia archive, NAIF, MPC, IOTA, Euraster, UAI, Gruppo Astrofili Massesi. Worth keeping.
10. `:350-382` How to contribute; MIT license text (the GPL/MIT conflict above applies).

## Duplicates of the AstDyn manual (`astdyn/docs/manual/en`)
| IOccultCalc section | AstDyn duplicate | Keep |
|---|---|---|
| 02 `:18` Celestial systems, `:368` Rotations, `:411` Spherical | 03 (Equatorial, Ecliptic, Transformation, J2000), 04 (ICRS, J2000, Ecliptic, Transformations) | AstDyn |
| 02b `:6` Celestial systems, `:183` helio/geo/bary, `:208` epochs | 03, 04 (Heliocentric vs Barycentric) | AstDyn |
| 03 whole chapter (TAI, UTC, UT1, TT, TDB, JD/MJD) | 02 time systems | AstDyn; move the shadow-path impact of UT1 to the IOccultCalc help |
| 06 whole chapter | 08 numerical integration | AstDyn |
| 07 whole chapter | 07 perturbations (N-body, J2, relativity, AstDyn implementation) | AstDyn |
| 08 `:14` light time, `:44` aberration | AstDyn 11 Light-Time and Aberration (not in the listed set) | AstDyn 11; keep the corrected deflection in IOccultCalc |

**Not duplicated; keep in the IOccultCalc help after correction:**
- 02 `:178` Earth-fixed/WGS84 and `:273` celestial–terrestrial (W·R·Q, ERA)
- 09 precession-nutation
- 02b `:239` proper motion/parallax, plus the Gaia bright-star frame correction
- 02b `:341` and 08 `:63` light deflection

---

## Code errors found
1. **`ForceField.cpp:163-172` Earth J₂.** Three faults in the same block:
   - (a) `getPosition(EARTH)` is already heliocentric (`PlanetaryEphemeris.cpp:37-48`), yet `sun_ssb` is subtracted again, so the Earth is displaced by the Sun–SSB vector.
   - (b) The Earth vector is in GCRF while `pos_au` is in ecliptic coordinates (`integrate_in_ecliptic` defaults to true; n-body applies `R_work`, J₂ does not).
   - (c) The acceleration is purely radial, a "Placeholder" (`:171`), not the J₂ field.
   - Impact: it is on by default in the app (BR:798). Negligible for main-belt asteroids, wrong for close approaches to the Earth.
2. **`TimeScale.cpp:195-213` DUT1.** The app never loads IERS data. For dates after 2025-01-01, DUT1 = −0.15 s, fixed and marked "approximate". The track moves east–west by ΔDUT1 × ~465 m/s at the equator; for example 0.1 s ≈ 46 m.
3. **`TimeScale.cpp:419-459` leap seconds.** The table is built in up to 2017, and a file loader exists but is never called. This matters only if a new leap second is announced.
4. **`CelestialToTerrestrial.cpp:26-49,83`.** The comment says "IAU 2006/2000B", but the nutation has 20 terms. Measured 2.5–9.7 mas vs 2000A, while true 2000B is 0.3–1.2 mas (M1). Ground effect ≤ 0.3 m.
5. **`CelestialToTerrestrial.cpp:151-153`.** Polar motion is identity: about 9 m per 0.3″ of x_p/y_p.
6. **`OccultationLogic.cpp:551-553`.** The heliocentric Earth position is passed as `observer_pos_ssb_m` (`GaiaDR3Catalog.cpp:135`). The parallax error is parallax × |Sun–SSB| in AU, which is negligible.
7. **`ForceField.cpp:153-160`.** Sun J₂ takes the z axis of the integration frame (the ecliptic) as the solar spin axis. This is an approximation.
8. **`TimeScale.cpp:145-160`.** TDB−TT is a 2-term formula with up to 35 µs error (M2), which is negligible.

## Numbers in the manual that are not reproducible
- **01:** every precision and timing number (±0.5–1 km, σ budget, the comparison table, FAST/STANDARD/HIGH/REFERENCE).
- **02:** the Venus example (wrong, recomputed above); "1496 km" (wrong); the precision-budget table (wrong physics); "0.3 mas ≈ 10 m" (unit wrong).
- **02b:** 58 Mkm / 261,000 km / 223×; "500–15,000 km"; "1–5 km" relativistic.
- **03:**
  - JD example 2460636.27 (wrong: 2461001.270833)
  - MJD 60636 for 2025-11-21 (wrong)
  - UT1 and timing rows of the uncertainty table (wrong by about 6000×)
  - "8 min at 2 AU" (wrong: 16.6 min)
  - "TT→TDB < 1 µs" (measured 35 µs)
  - the UT1−UTC plot data
- **04:** the Earth Chebyshev coefficients (invented); record lengths and coefficient counts (wrong, M3); all benchmarks (0.2–0.5 ms, 50 µs, 100 ms, 0.3 ms); the accuracy tables; "550 MB in RAM".
- **04b:** all of it (58 Mkm, 261,775 km PASS, 17.7″, "100.058%", 10× cache, "200 km DE440s").
- **05:** E₂ = 1.7039 and ν = 101.3° (wrong: 1.715698 and 106.65°); "10 km/year"; Jupiter Δa/a; Mercury "5″/century".
- **06:** the error-vs-step figure and the performance table (12 ms, 0.3 km, 45 steps…).
- **07:** the perturbation-magnitude table and "10 km → 0.3 km".
- **08:** 1246 s (should be 1247.5 s); Jupiter 0.02″; 240 µs.
- **09:** the 0.2 mas / 0.6 km precision; the "annual 1.3″ / semiannual 0.6″" amplitudes (wrong per the code's table); "0.5 ms per epoch".
