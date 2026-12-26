# AstDyn: signatures to be removed by 1 March 2027 (draft for the next release)

The whole code base is certified Gold again with uses-certifier 0.10.0 and the current uses-rules. The
numerical results do not change.

## Deprecated, to be removed by 2027-03-01

These functions still work and give the same results. The compiler now warns when they are called. **They will
be removed by 1 March 2027 (01/03/2027).** Move to the replacement before then.

A `bool` argument is replaced by a type that can be read at the call. `core::Switch` has the values `On` and
`Off`; from a `bool`, write `core::Switch{flag}`.

| Deprecated | Replacement |
|---|---|
| `AstDynEngine::set_verbose(bool)`, `io::AstDysOrbitFitter::set_verbose(bool)` | `set_verbose(core::Switch)` |
| `io::set_offline_mode(bool)` | `set_offline_mode(core::Switch)` |
| `AASIntegrator::set_time_symmetric_step(bool)` | `set_time_symmetric_step(core::Switch)` |
| `StateTransitionMatrix::set_use_numerical_jacobian(bool)` | `set_use_numerical_jacobian(core::Switch)` |
| `LeastSquaresFitter::set_outlier_rejection(bool)` | `set_outlier_rejection(core::Switch)` |
| `ResidualCalculator::set_light_time_correction(bool)`, `set_aberration_correction(bool)`, `set_light_deflection(bool)`, `set_gaia_light_deflection(bool)` | same names with `core::Switch` |
| `OrbitFitter::set_corrections(bool, bool)`, `set_gaia_light_deflection(bool)` | same names with `core::Switch` |
| `AsteroidPerturbations::setAsteroidEnabled(int, bool)` | `setAsteroidEnabled(int, core::Switch)` |
| `AsteroidPerturbations::computePerturbationRaw(..., bool)`, `perturbationGradientRaw(..., bool)` | same names with `ephemeris::PerturbationFrame::ECLIPTIC` or `EQUATORIAL` |
| `PositionCalculator::computePosition(..., bool)`, `computePositionFromState(..., bool)` | same names with `ephemeris::OutputFrame::EQUATORIAL` or `ECLIPTIC` |
| `astrometry::stellar_covariance(..., bool)` | `stellar_covariance(..., CovarianceUnit::RAD2)` or `MAS2` |
| `math::standard_deviation(vector, bool)` | `standard_deviation(vector, Deviation::SAMPLE)` or `POPULATION` |
| `differential_correction::flag_carpino_outliers(..., bool)` | same name with `GaiaFprRejection::EXEMPT` or `ALLOWED` |
| `orbfit::eom_fast(s, t, bool, bool)` | `eom_fast(s, t, PlanetPerturbations::ALL)` or `NONE` |
| `orbfit::full_turn_angle(cosine, bool)` | `full_turn_angle(cosine, HalfTurn::FIRST)` or `SECOND` |
| `catalog::require_initialized<E>(bool)`, `catalog::no_stars<E>(bool)` | base class `catalog::CatalogDirectory<E>` |
| `ioc::gaia`: `GaiaStar::isValid()`, `CorridorQueryParams::isValid()`, `OrbitQueryParams::isValid()`, `isValidCoordinate()`, `isValidQueryParams()`, `isValidBoxRegion()` | `ioc::gaia::checked(x)`, which returns the checked value in a `std::optional` |

## What to check when updating

- The deprecated `isValid*` functions of `ioc::gaia` now return the checked value in a `std::optional` instead of a
  `bool`. `if (star.isValid())` and `!star.isValid()` compile as before. Where the result is stored or returned as a
  `bool`, write `star.isValid().has_value()`, or better `checked(star).has_value()`.
- Several large structures (for example `PropagatorSettings`, `AstDynConfig`, `GaiaStar`) now inherit groups of
  fields from base structures. Fields keep their names and order. **Designated initializers no longer compile for the
  inherited fields**: `PropagatorSettings{.include_planets = false}` becomes a variable and an assignment.
- Several classes are split into base classes. Their public functions are called as before. The binary interface
  changes: recompile the programs that use the library.
