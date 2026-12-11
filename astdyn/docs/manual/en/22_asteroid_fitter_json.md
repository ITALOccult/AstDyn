# Fitting an orbit to AstDyS files

Up to version 3 this chapter described `AsteroidFitter::fitFromConfig`, a
JSON-driven fitter. That class had no users and was removed in AstDyn 4.0.0.
The header `astdyn/ephemeris/AsteroidFitConfig.hpp` is still installed: it
only parses the JSON described there into the `AsteroidFitConfig` structure,
and no class in the library consumes that structure any more.

To fit an orbit to the files that AstDyS publishes for an asteroid (`.eq1`
for the orbit, `.rwo` for the observations), use
`astdyn::io::AstDysOrbitFitter`.

## Example

```cpp
#include <astdyn/io/AstDysOrbitFitter.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <cstdlib>
#include <iostream>

int main(int argc, char** argv) {
    const char* codes = std::getenv("ASTDYN_OBSCODES");  // MPC ObsCodes.txt
    if (argc < 3 || !codes) {
        std::cerr << "usage: ASTDYN_OBSCODES=ObsCodes.txt fit X.eq1 X.rwo\n";
        return 2;
    }
    astdyn::observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
        codes);
    astdyn::io::AstDysOrbitFitter fitter;
    fitter.set_elements_file(argv[1]);      // AstDyS .eq1: starting orbit
    fitter.set_observations_file(argv[2]);  // AstDyS .rwo: observations
    const astdyn::io::AstDysFitResult result = fitter.fit();

    std::cout << "converged:    " << result.converged << "\n"
              << "iterations:   " << result.num_iterations << "\n"
              << "observations: " << result.num_observations_used << " of "
              << result.num_observations_loaded << " ("
              << result.num_outliers << " rejected)\n"
              << "RMS RA, Dec:  " << result.rms_ra << ", " << result.rms_dec
              << " arcsec\n";
    return result.converged ? 0 : 1;
}
```

The observatory catalogue must be loaded first: a fit with observatory
codes that are not in the catalogue stops with an error that lists them.

Run on the AstDyS files of (420248) shipped with the validation
(`astdyn/validation/data/astdys/420248.eq1` and `420248.rwo`), AstDyn 4.2.1
prints:

```
converged:    1
iterations:   2
observations: 289 of 289 (0 rejected)
RMS RA, Dec:  0.38273, 0.339154 arcsec
```

## Other inputs

- `set_observations(...)` and `set_elements(...)` take observations and a
  Keplerian orbit already in memory instead of files.
- `set_config(AstDynConfig)` or `set_config_file(path)` choose the force
  model, the integrator and the ephemeris files of the fit.
- `set_reference_orbit(...)` fills `delta_a_km`, `delta_e` and
  `delta_i_arcsec` of the result with the differences from a reference
  orbit.
- `AstDysOrbitFitter::fit_from_astdys(name, dir)` downloads the orbit
  (`.oel`) and the observations (`.rwo`) of a numbered asteroid from AstDyS
  into `dir` and fits them.

For a whole prediction (orbit, star search, occultation parameters) use the
`astdyn::pipeline` API described in `docs/API_PIPELINE.md`.
