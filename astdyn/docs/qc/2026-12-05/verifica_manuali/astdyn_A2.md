# AstDyn manual audit A2: chapters 05, 06, 07, 11

Code base: astdyn @ 0ca1a7d. Manual: `astdyn/docs/manual/en/`. Paths below are relative to `astdyn/`.
Measurements I ran myself (scratchpad `a2/`): (M1) a driver around `math::solve_kepler_elliptic` that counts iterations over 3600–36000 values of M; (M2) `io::SPKReader` on `~/.ioccultcalc/ephemerides/sb441-n16.bsp` compared with the code's analytic asteroid elements; (M3) a DAF summary dump of the SPK files that lists center, frame and type; (M4) Python order-of-magnitude checks that use the constants from `Constants.hpp`.

---

## 05_orbital_elements.tex

- `:4 \section{Introduction to Orbital Elements}`: **CORRECT** (theory). Note: AstDyn has Keplerian, Cartesian, equinoctial and cometary sets (`include/astdyn/propagation/OrbitalElements.hpp:39,105,148,170`). It has **no Delaunay** set (grep finds "Delaunay" only in `PlanetaryPeriodicPerturbations.hpp:72`).
- `:16 \section{Classical Keplerian Elements}`: **CORRECT**. Ceres P = 2.77^1.5 = 4.61 yr is arithmetic. AstDyn period: `period_days()` = 2π√(a³/μ) (`core/physics_state.hpp:157-162`).
- `:180 \section{Cartesian State Vector}`: **TO FIX** (two formula errors, checked against code).
  - Step 3 velocity (line 221). The code uses v = √(μa)/r · (−sin E, √(1−e²) cos E, 0) (`coordinates/state_conversions.hpp:31,37`). The manual's factor √(μ/a) is missing the a/r factor.
    Replace `\mathbf{v}_{\text{orb}} &= \sqrt{\frac{\mu}{a}}\begin{pmatrix}` with `\mathbf{v}_{\text{orb}} &= \frac{\sqrt{\mu a}}{r}\begin{pmatrix}`.
  - Step 4 rotation order (line 226). The code builds R = R_z(−Ω)·R_x(−i)·R_z(−ω) (`state_conversions.hpp:40-42`; `rotation_z` is the passive matrix, `rotation_matrices.hpp:32-37`).
    Replace `\mathbf{R}_{3}(-\omega)\mathbf{R}_{1}(-i)\mathbf{R}_{3}(-\Omega)` with `\mathbf{R}_{3}(-\Omega)\mathbf{R}_{1}(-i)\mathbf{R}_{3}(-\omega)`.
  - Cartesian→Keplerian (lines 254-256). The formulas are right up to quadrant: arccos/arctan alone are ambiguous. The code resolves the quadrant as follows (`src/propagation/OrbitalElements.cpp:191-215`): Ω → 2π−Ω if n_y<0, ω → 2π−ω if e_z<0, ν → 2π−ν if r·v<0. Ω=0 if |n|<1e-10, ω=0 and ν=0 if e<1e-10.
    Replace `\Omega &= \arctan\frac{n_y}{n_x}` with `\Omega &= \operatorname{atan2}(n_y, n_x)`, and add after the align: "with ω replaced by 2π−ω when e_z<0 and ν by 2π−ν when r·v<0".
  - Kepler equation (line 210): Newton–Raphson, E₀ = M, tolerance 1e-12, max 100 iterations (`math/kepler_solver.hpp:16-54`). See the code error C1 for e ≥ 0.98.
- `:261 \section{Equinoctial Elements}`: definition and inverse **CORRECT**. They match `OrbitalElements.cpp:245-262` (tan(i/2) computed as sin i/(1+cos i)) and `:267-293` (atan2). The same conversion is in the .eq1 reader `io/parsers/OrbFitEQ1Parser.hpp:47-57`, which reads λ in degrees from the file. Two bullets are **TO FIX**:
  - Line 291: "No singularities for i≈0 or e≈0" is true. The set is singular at i = 180°, and the code clamps tan(i/2) to 1e10 there (`OrbitalElements.cpp:250-256`). Add the bullet "Singular for retrograde equatorial orbits (i = 180°)".
  - Line 293: "Used in JPL's HORIZONS system" is not supported by anything in the code. In AstDyn, equinoctial elements come from AstDyS-2/OrbFit `.eq1` (OEF2.0) files (`OrbFitEQ1Parser.hpp`). Replace with "Used by the AstDyS-2 / OrbFit `.eq1` files that AstDyn reads".
- `:297 \section{Delaunay Elements}`: theory **CORRECT**. AstDyn has **no** Delaunay conversion, so the summary line 380 "Conversions between element sets are standard operations in AstDyn" should list "Keplerian, Cartesian, equinoctial, cometary".
- `:327 \section{AstDyn Implementation}`: **TO FIX** (the code does not compile).
  - `KeplerianStateTyped` has no `to_cartesian()` member and no `from_cartesian()` static (`core/physics_state.hpp:110-166`). The real API is the free templates `propagation::keplerian_to_cartesian(kep)` and `propagation::cartesian_to_keplerian<Frame>(cart)` (`propagation/OrbitalElements.hpp:227,254`), also used in `AstDynEngine.hpp:151,155`.
    Replace `CartesianStateTyped<core::ECLIPJ2000> sv = kep.to_cartesian();` with `auto sv = propagation::keplerian_to_cartesian(kep);`.
    Replace `auto kep2 = KeplerianStateTyped<core::ECLIPJ2000>::from_cartesian(sv);` with `auto kep2 = propagation::cartesian_to_keplerian<core::ECLIPJ2000>(sv);`.
    Add `#include <astdyn/propagation/OrbitalElements.hpp>`.
  - Correct as written: `from_traditional(epoch, a_au, e, i_deg, node_deg, omega_deg, M_deg)` (`physics_state.hpp:139`), `EpochTDB::from_jd` (`time/epoch.hpp:73`), `period_days()`, and `to_eigen_si()`.
  - "Output: Delta a: 0.0 AU (exact)" is **NOT VERIFIABLE**. I did not run it, and an exact zero after a floating-point round trip is not guaranteed. Replace with "(round-off level)".

## 06_two_body_problem.tex

- `:4 \section{Introduction}`: **TO FIX** (wording). Line 26 "the reduced mass μ = G(m₁+m₂)" is wrong: μ is the gravitational parameter, not a reduced mass. Replace `the reduced mass $\mu = G(m_1 + m_2)$` with `the gravitational parameter $\mu = G(m_1 + m_2)$`. The value μ☉ = 1.327e20 m³/s² matches `GM_SUN = 132712440041.9394 km³/s²` (`core/Constants.hpp:160`). Note: AstDyn integrates with GMS = k² (Gaussian constant, `Constants.hpp:105,252`, default `central_body_gm`, `PropagatorSettings.hpp:33`).
- `:34 Conservation Laws`, `:87 Orbit Equation`, `:166 Kepler's Laws`: **CORRECT** (standard theory). The eccentricity vector in the code, ((v²−μ/r)r − (r·v)v)/μ (`OrbitalElements.cpp:162-163`), is equivalent.
- `:203 \section{Kepler's Equation}`: **TO FIX**.
  - The subsection titles are swapped. Line 278 `\subsection{Transformation from f to E}` describes M(t), and line 294 `\subsection{Transformation from E to M}` describes solving for E. Rename them "Mean anomaly and Kepler's equation" and "Solving Kepler's equation (M → E)".
  - Line 305: the code always uses E₀ = M (`kepler_solver.hpp:41`). Replace with "AstDyn uses E₀ = M, tolerance 10⁻¹² rad, at most 100 iterations (`solve_kepler_equation` wrapper: 50)" (`kepler_solver.hpp:18-19`, `OrbitalElements.hpp:311-313`).
  - Line 307 "3-5 iterations for ε<10⁻¹²". Measured (M1): at most 3/4/5/6/8 iterations for e = 0.01/0.1/0.3/0.6/0.9. Replace with "3–5 iterations for e ≤ 0.3, up to 8 for e = 0.9".
- `:327 \section{Vis-Viva}`: **CORRECT**.
- `:359 \section{Parabolic and Hyperbolic Orbits}`: **TO FIX**.
  - Line 368 "where $p$ is the periapsis distance" is wrong. In Barker's equation as written, p is the semi-latus rectum (= 2q). Replace with "where $p = 2q$ is the semi-latus rectum ($q$ = perihelion distance)".
  - Lines 379-382 are inconsistent. With a<0 the formula r = a(e²−1)/(1+e cos ν) gives r<0, and the energy is positive, not negative. The code convention is a = −μ/(2ε), so a<0 for hyperbolae (`OrbitalElements.cpp:169-176`). Replace `r = \frac{a(e^2-1)}{1 + e\cos\nu}` with `r = \frac{a(1-e^2)}{1 + e\cos\nu}`. Replace "(negative energy)" with "(positive energy)". Replace `v_\infty = \sqrt{-\frac{\mu}{a}} = \sqrt{\mu\frac{e^2-1}{a}}` with `v_\infty = \sqrt{-\mu/a}` (the second equality is dimensionally wrong).
- `:399 \section{Lagrange Coefficients}`: **TO FIX**. Line 420 should read `\dot{f} = -\frac{\sqrt{\mu a}}{r r_0}\sin\Delta E` (the manual has √(μa/(r r₀))). The other three coefficients are correct. AstDyn has **no** f-and-g propagator. The only "Lagrange" code is Gauss-IOD interpolation (`orbfit/iod.h:161-170`).
- `:435 \section{AstDyn Implementation}`: **OBSOLETE**. `astdyn/dynamics/TwoBody.hpp`, `astdyn/core/OrbitalElements.hpp`, `TwoBody::*`, `to_position_velocity`, `lagrange_coefficients` and `MU_SUN` do not exist. The real API:
  - `propagation::solve_kepler_equation(M, e)` and `propagation::eccentric_to_true_anomaly(E, e)` (`propagation/OrbitalElements.hpp:311,324`).
  - `propagation::keplerian_to_cartesian(kep)`.
  - `propagation::TwoBodyPropagator::propagate(kep, target_epoch)`, which advances M only (`propagation/Propagator.hpp:176-206`).
  - `constants::DEG_TO_RAD`, `constants::RAD_TO_DEG` and `constants::GMS` (`Constants.hpp:36,39,252`).
  Rewrite the listing with these and drop the Lagrange part.

## 07_perturbations.tex

- `:4 \section{Introduction}`: the "Magnitude of Effects" table is **TO FIX / NOT VERIFIABLE**. Measured with code constants (M4) at 2.5 AU:
  - Solar gravity GM☉/r² = **9.5e-4 m/s²**, not 3.8e-3.
  - Jupiter, direct term at 2.7 AU distance: 7.8e-7 m/s², ratio 8e-4. The manual's ~1e-6 is fine; its 3e-4 ratio is too low.
  - 1PN relativity, circular orbit: **1.1e-11 m/s²**, ratio 1.2e-8 (manual: ~1e-10 and 3e-8).
  - The SRP row depends on A/m and is not verifiable.
  Proposed: `$3.8 \times 10^{-3}$` → `$9.5 \times 10^{-4}$`; Jupiter ratio `$3 \times 10^{-4}$` → `$\sim 10^{-3}$`; relativity `$\sim 10^{-10}$` / `$3 \times 10^{-8}$` → `$\sim 10^{-11}$` / `$10^{-8}$`.
- `:51 \section{The N-Body Problem}`: formula **CORRECT**. Heliocentric direct plus indirect term: `ForceField.cpp:127-130`, with Kahan summation (`:132`).
  - Bodies: Mercury…Neptune (system barycenters, NAIF 1-8) plus the Moon (301) when `include_moon` (`ForceField.cpp:108-114`; `DE441Provider.cpp:20-36`). Earth uses GM_Earth alone, 398600.435507 (`ephemeris/PlanetaryData.hpp:43`). Pluto is in the asteroid set, not in the planets.
  - Line 94 "SPICE kernels or binary SPKs (DE440/DE441)": AstDyn uses its own SPK reader (`io/SPKReader.cpp`, types 2, 13 and 21, `:170-178`), not the SPICE toolkit. Replace with "AstDyn reads JPL binary SPK files (DE440/DE441) with its own reader (no CSPICE dependency)".
  - Lines 98-103, asteroid sets: **TO FIX**.
    - The default set is Pluto + 16 asteroids (Ceres, Pallas, Juno, Vesta, Iris, Hygiea, Eunomia, Psyche, Euphrosyne, Europa, Cybele, Sylvia, Thisbe, Camilla, Davida, Interamnia). Elements are AstDyS-2 .eq1 at MJD 61200 and GMs come from JPL IOM 392R-21-005 (`src/ephemeris/AsteroidPerturbations.cpp:114-145`). "Standard in IAU resolutions" has no basis in the code: delete it.
    - Add: "the N most massive of the 373 DE441 perturbers, or an explicit list (`asteroid_count`, `include_asteroids_list`; `De441Perturbers.hpp`, `AsteroidPerturbations.cpp:150-185`); positions from `sb441-n16.bsp`/`sb441-n373s.bsp`; without SPK, two-body from the elements". The SPK segments are center 10 (Sun), frame J2000, type 2 (M3), which is consistent with heliocentric integration.
    - "Extended 30 set": see code error C2. Do not recommend it.
- `:107 \section{Oblateness Perturbations (J2)}`: the theory and the J2 acceleration formula are **CORRECT**. They match the Sun-J2 code (`ForceField.cpp:154-160`, SUN_J2 = 2.2e-7, `Constants.hpp:123`). Earth J2 = 1.082626322e-3 (`Constants.hpp:120`) matches the manual's 1.08263e-3.
  - Line 137: `\subsection{J3 and Higher Order Harmonics}` is empty. Delete it.
  - Line 169 subsection: say that the Sun J2 is applied about the z-axis of the **integration frame** (ecliptic J2000 by default, `PropagatorSettings.hpp:44`), not about the Sun's spin axis (`ForceField.cpp:153`, "Simplified").
  - Earth J2 is **not** implemented as J2: see code error C3.
- `:173 \section{Solar Radiation Pressure}`: theory. **NOT IMPLEMENTED** in AstDyn: `ForceField::total_acceleration` has no SRP term (`ForceField.cpp:55-94`). Add a sentence saying so.
  - Yarkovsky (line 216): **NOT IMPLEMENTED**. `include_yarkovsky`/`yarkovsky_a2` exist (`PropagatorSettings.hpp:46-47`), but no force code reads them (grep: only bindings, config and the AsteroidFitter JSON). See C4. "±1e-4 AU/Myr" is NOT VERIFIABLE (no source in the code).
- `:233 \section{Relativistic Effects}`: **CORRECT**. The code (`ForceField.cpp:137-148`) is the PPN form: (μ/c²r³)[(2(β+γ)μ/r − γv²)r + 2(1+γ)(r·v)v]. It reduces to the manual's formula for β = γ = 1, applies to the Sun only, and uses defaults β = γ = 1 (`PropagatorSettings.hpp:36-37`). Suggest showing the PPN form, since the text mentions β and γ.
  - Mercury 43"/century: measured **43.01"/cy** (M4), **CORRECT**.
  - Light time (line 260): add how AstDyn does it: 5 fixed iterations, Sun motion during light time (`src/astrometry/Astrometry.cpp:204-208`).
  - Shapiro delay: theory only. Not used in AstDyn's optical astrometry (not found in the code). The "~100 μs" figure is NOT VERIFIABLE.
- `:280 \section{Atmospheric Drag}`: theory, not implemented. **TO FIX**: line 315 is dimensionally inconsistent. From a = −μ/(2ℰ) and dℰ/dt = v·a_drag it follows that da/dt = (2a²/μ) v·a_drag = −(C_D A/m) ρ a² v³/μ. The manual has 2a²/v where 2a²v/μ belongs. Either replace `\frac{da}{dt} = -\frac{2a^2}{v}\frac{C_D A}{m}\rho v^2 = -\frac{C_D A}{m}\rho a^2 v` with `\frac{da}{dt} = -\frac{C_D A}{m}\frac{\rho a^2 v^3}{\mu}`, or drop the section, since drag is not modelled in AstDyn.
- `:320 \section{Perturbation Theory}`: Lagrange and Gauss equations are theory, not used by the propagator. I did not re-derive every term. **NOT VERIFIABLE against code**. Line 343 `\frac{1}{v_0}` is undefined: the standard form has √(1−e²)/(na) or r/h factors. Suggest checking against a textbook before using this as help text.
- `:353 Numerical vs Perturbation Theory`: generic, **CORRECT**.
- `:385 \section{AstDyn Implementation}`: **TO FIX**.
  - All fields used exist (`PropagatorSettings.hpp:13-47`), and the `ForceField(settings, ephem)` and `total_acceleration(t, pos_au, vel_au_d)` signatures match (`ForceField.hpp:110,117`).
  - Setting `include_asteroids_list` **overrides** the default set (`ForceField.cpp:19-23`). The listing sets both, so the comment "Pluto + 16 massive asteroids" is misleading. Either drop the list or comment "list overrides default set; Pluto is always added (`AsteroidPerturbations.cpp:154`)". Mention `asteroid_count` (N most massive) and `asteroid_ephemeris_file` (SPK).
  - `include_yarkovsky`/`yarkovsky_a2` have no effect (C4). Its unit is undocumented in the code, so "[AU/Myr^2]" is not verifiable.
  - `std::make_shared<ephemeris::PlanetaryEphemeris>()` without a provider: planets are silently omitted (`ForceField.cpp:98-99`), and `include_earth_j2` then throws "No provider set" (`PlanetaryEphemeris.cpp:50`, via `ForceField.cpp:164`). Replace with `std::make_shared<ephemeris::PlanetaryEphemeris>(std::make_shared<ephemeris::DE441Provider>("de441.bsp"))`.
  - Second listing: `RKF78Integrator(0.1, 1e-13)` and `Propagator(integrator, ephem, settings)` exist (`Integrator.hpp:226`, `Propagator.hpp:58`). The app default tolerance is 1e-12 (`Astrometry.cpp:195`). Note: `propagate_cartesian` converts internally to ECLIPJ2000 AU/day (`Propagator.hpp:228-236`).

## 11_ephemeris.tex

- `:4 Introduction`, `:18 Types`, `:50 Representations`, `:126 Interpolation`: general theory, **CORRECT** in form. The accuracies are **NOT VERIFIABLE** (no source or measurement): line 38 "0.1 arcsec … 10 arcmin", line 156 "~10 m", line 182 "~1 m", and line 136 "O(h²)" is fine.
  - Line 25 "DE440 (Earth-Moon optimization), DE441 (outer solar system)" is not verifiable from the code. Simplify to "DE440 (1550–2650) and DE441 (long time span)", or drop it.
  - Relevant implementation facts: SPK type 2 is Chebyshev. Type 13 is evaluated as a **two-point cubic Hermite** that ignores the window size in the file (`SPKReader.cpp:288-304,380-411`). AstDyn's own asteroid ephemerides are daily Chebyshev segments, degree 12 by default (`astrometry/AsteroidChebyshevEphemeris.hpp:22-39`).
- `:198 \section{Native Ephemeris Provider}`: **TO FIX**.
  - `CelestialBody::Jupiter`/`Earth` → `CelestialBody::JUPITER`/`EARTH` (`ephemeris/CelestialBody.hpp:16-22`).
  - Say that `PlanetaryEphemeris::getPosition` returns the **heliocentric** ICRF position: it subtracts the Sun's SSB position (`PlanetaryEphemeris.cpp:38-50`), while `DE441Provider` returns barycentric positions (`DE441Provider.cpp:52-99`). Planets are system barycenters (NAIF 1-9). Earth is 399+3 and Moon 301+3, and both silently fall back to the EMB if 399/301 is missing (C6).
  - Any type-2/13/21 SPK works: the class name says DE441, but the user's install has `de440_full.bsp`.
  - Line 229 subsection: VSOP87 is confirmed disabled (`PlanetaryEphemeris.hpp:9-11,38-44`). **`HorizonsProvider` does not exist**: `DE441Provider` is the only `EphemerisProvider` subclass (grep), and `io/HorizonsClient.hpp:37` is a client, not a provider. Replace "the `DE441Provider` or `HorizonsProvider`" with "the `DE441Provider` (any JPL SPK)". "centimeter vs kilometer level" is NOT VERIFIABLE.
- `:231 \section{Light-Time Corrections}`: **TO FIX**. `time::Duration` and `constants::SPEED_OF_LIGHT` do not exist (the code uses `constants::C_LIGHT` [km/s], `Constants.hpp:96`). The real algorithm for asteroids: 5 fixed iterations, re-propagating the asteroid to t−τ, adding the Sun's motion during τ, with τ = |ρ|/c (`Astrometry.cpp:204-208`). Replace the listing with a description of this, and "converges in ~2 iterations" with "AstDyn performs 5 fixed iterations".
  - Aberration (line 260): **CORRECT** as first order. The code uses the full relativistic formula (`src/astrometry/AstrometricCorrections.cpp:10-27`), with the Earth's barycentric velocity (`OccultationLogic.cpp:196-200`). Mention this.
- `:276 \section{Practical Ephemeris Generation}`: **OBSOLETE**. `EphemerisGenerator.hpp`, `ForceModel::enable_planets`, `Propagator(forces)`, `load_orbit`, `ephem.save/interpolate(HERMITE)` do not exist. Replace with `astrometry::AsteroidChebyshevEphemeris(initial_elements, start, end, config, degree=12)` and `evaluate(epoch)` → (RA°, Dec°, dist AU) (`AsteroidChebyshevEphemeris.hpp:32-47`). The requirements table (line 288-291) is NOT VERIFIABLE.
- `:339 \section{Efficient Storage}`: sizes 350/18/5 KB are NOT VERIFIABLE. HDF5/FITS output does not exist in AstDyn. Mark it as generic or drop it.
- `:374 \section{Summary}`: **TO FIX**. Line 391 "Use VSOP87 if SPICE unavailable" is **OBSOLETE**: there is no VSOP fallback, and without a provider `PlanetaryEphemeris` throws (`PlanetaryEphemeris.cpp:50`). Line 390 "(via SPICE)" → "(via AstDyn's SPK reader)".

---

## Code errors found

- **C1** `include/astdyn/coordinates/state_conversions.hpp:28-29` with `math/kepler_solver.hpp:41`.
  - What: Newton with E₀ = M fails to converge in 100 iterations for e ≥ 0.98. Measured (M1): 27/36000 M values fail at e = 0.98, 259 at e = 0.99, 270 at e = 0.995, starting at M ≈ 2–10°.
  - Effect: on failure `keplerian_to_cartesian` **silently uses E = M**, giving a wrong state. For e ≥ 1 it also silently uses E = M (no hyperbolic branch on this path).
  - Impact: comets and extreme NEOs. Fix: starting value E₀ = π for high e (or M + e·sign(sin M)), and fail loudly.
- **C2** `src/ephemeris/AsteroidPerturbations.cpp:74-111` (`loadDefault30Asteroids`).
  - What: the elements at MJD 51544.5 are wrong. Measured (M2) against sb441-n16 at that epoch: Ceres 4.53 AU, Pallas 4.19, Vesta 4.35, Hygiea 5.12, Psyche 5.68, Sylvia 6.85 AU off. Several entries carry the placeholder M0 = 15.6°, and the GMs are rounded values with no source.
  - Check of my method: the default set at MJD 61200 matches the SPK within 3e-7 to 1.2e-6 AU.
  - Impact: with `use_default_30_set` and no SPK, the perturbers are in the wrong place.
  - Also: the bridge comment `ioccultcalc_bridge.cpp:143-145` ("Ceres ~4.5 AU off") is now stale for the regenerated default set, but still true for the 30-set.
- **C3** `src/propagation/ForceField.cpp:163-174` (Earth J2, **default on**: `PropagatorSettings.hpp:39`, app default `CalculationConfig.swift:91`). Three faults:
  - (a) The formula is `factor * rel`, purely radial ∝ 1/r⁴. That is not the J2 acceleration, and the code comment admits it is a "placeholder". `ForceField.cpp:186` also calls it "non ancora fisico".
  - (b) `ephemeris_->getPosition(EARTH)` is already heliocentric (`PlanetaryEphemeris.cpp:42-47`), and line 166 subtracts `sun_ssb` again. The Earth is therefore displaced by the Sun's SSB vector.
  - (c) The Earth position is ICRF equatorial, while `pos_au` is ecliptic by default (`integrate_in_ecliptic=true`). It is never rotated: compare `n_body_perturbation`, which applies `R_work` (`:101-105`).
  - Magnitude (M4): 1.2e-9 m/s² at 0.0026 AU, 5e-12 at 0.01 AU. It matters only for Earth close approaches, where the term is also placed wrongly. Recommend off by default until it is implemented correctly.
- **C4** `PropagatorSettings.hpp:46-47`: `include_yarkovsky`/`yarkovsky_a2` are read by config, bindings and the app (`CalculationForm.swift:83`, bridge `include_yarkovsky`), but no force code uses them. The UI toggle does nothing.
- **C5** `PropagatorSettings.hpp:24-31`: `perturb_mercury…perturb_neptune` are ignored by `ForceField::n_body_perturbation` (always 8 planets, `ForceField.cpp:108-114`). Only the STM uses them (`orbit_determination/StateTransitionMatrix.cpp:335-339`). With a planet disabled, the dynamics and the STM disagree.
- **C6** `src/ephemeris/DE441Provider.cpp:66-69,76-78`: if 399/301 is missing from the SPK, the code silently uses the EMB for Earth or the Moon.
- **C7** Two GM tables disagree.
  - `core/Constants.hpp:163-190`: Mars 42828.375816, Saturn 37940584.8418, Uranus 5794556.4, Neptune 6836527.10058.
  - `ephemeris/PlanetaryData.hpp:44-48`: 42828.37362, 37940585.2, 5794549.007, 6836534.064.
  - ForceField uses PlanetaryData. Neither file cites its source precisely (Constants says "DE431"), so I could not verify which is DE440/441.
  - Related: with `include_moon=false`, Earth keeps GM_Earth alone and the Moon's mass is lost; GM_EMB should be used.
- **C8** `AsteroidPerturbations.cpp:325-370`: `sun_pos_bary_au` is unused. With `baricentric_integration=true`, heliocentric asteroid positions (SPK center 10, M3) and the indirect term are applied to a barycentric state. This is the non-default path.
- **C9** `ForceField.cpp:98-99` and `PlanetaryEphemeris.cpp:87-97`: with no provider, the planets and the Sun–SSB offset silently become zero. Only an Earth-J2 call throws.
- Minor: `SPKReader.cpp:288-304` evaluates type 13 as two-point cubic Hermite, ignoring the file's window size. `src/propagation/OrbitalElements.cpp:62-63,71` contains the magic number 86400.0 (CLAUDE.md asks for `constants::SECONDS_PER_DAY`).

## Numbers in the manual that are not reproducible

- Ch. 5 line 363: "Delta a: 0.0 AU (exact)". Not run; round-trip zero is not guaranteed.
- Ch. 7 table: solar gravity 3.8e-3 (measured 9.5e-4), relativity 1e-10 / 3e-8 (measured 1.1e-11 / 1.2e-8), Jupiter ratio 3e-4 (measured ~8e-4), SRP 1e-8 / 3e-6 (depends on A/m).
- Ch. 7: Yarkovsky ±1e-4 AU/Myr, Shapiro ~100 μs, "LEO Ω several degrees per day". No source in the code.
- Ch. 11: small-body precision "0.1 arcsec–10 arcmin", Lagrange "~10 m", Hermite "~1 m", the requirements table (0.1 mag / 1" / 0.01" / 1 m), storage sizes 350/18/5 KB, and "centimeter vs kilometer" for DE441 vs VSOP87.
- Ch. 6 line 307 "3-5 iterations": reproduced only for e ≤ 0.3 (M1). Up to 8 at e = 0.9, and no convergence for some M at e ≥ 0.98.
- Verified: Mercury 43"/century (43.01", M4), μ☉ = 1.327e20 (`Constants.hpp:160`), Ceres period 4.61 yr, Earth J2 1.08263e-3 (`Constants.hpp:120`), Sun J2 ≈ 2e-7 (2.2e-7, `Constants.hpp:123`).
