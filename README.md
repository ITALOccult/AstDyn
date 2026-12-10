# AstDyn — Asteroid Dynamics

![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)
![Standard: C++23](https://img.shields.io/badge/standard-C%2B%2B23-blue.svg)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21630566.svg)](https://doi.org/10.5281/zenodo.21630566)

**AstDyn** (Asteroid Dynamics) is a C++23 library that propagates and determines asteroid orbits and
predicts stellar occultations by asteroids. It reads the orbits, covariances and observations that
the AstDyS-2 service publishes (`.eq1` and `.rwo` files), and the JPL planetary and asteroid
ephemerides. AstDyn is an independent project and is not affiliated with AstDyS or JPL.

The repository contains:

- **the library** (`astdyn/include`, `astdyn/src`), which covers:
  - numerical propagation with planetary, lunar and asteroid perturbations, general relativity, solar and terrestrial J2, and optional non-gravitational forces;
  - orbit fitting to astrometric observations, with covariance;
  - propagation of the covariance to the event;
  - astrometric reduction (IAU 2006/2000A, IERS polar motion);
  - occultation geometry;
- **`ioccultcalc`**, the command-line occultation search, **`bsp_info`**, which lists the contents of an SPK file, and **`satellite_band`**, the search band of the satellite of a Gaia DR4 binary candidate;
- **`ioccultcalc_setup.py`**, which installs and checks the external data;
- **three basic examples** (`astdyn/examples/basic/`);
- **a repeatable validation** on frozen real data (`astdyn/validation/`);
- **the unit tests** (`astdyn/tests/`).

## Verified numbers

All values below were measured on 2026-12-06 with `astdyn/validation/run_validation.py`, on
the real data frozen in the repository. Each run of the script recomputes them.

| Comparison | Reference | Result |
|---|---|---|
| Propagation of the JPL state ±180 days, 6 asteroids | JPL Horizons | ≤ 0.046 mas for five objects; Bennu 1.85 mas |
| Geocentric astrometric position, 9 epochs | JPL Horizons (`QUANTITIES=1`) | ≤ 0.045 mas for five objects; Bennu 1.86 mas |
| Position from the AstDyS orbit | JPL Horizons | 2.3–490 mas. This is the difference between two orbit solutions, not an engine error. |
| (9091), occultation of 2026-12-25, same JPL orbit | OWC elements | impact +0.09 km, TCA +0.016 s |
| (420248), occultation of 2026-12-25, same JPL orbit | OWC elements | impact +0.18 km, TCA +0.011 s |
| Event 1σ from the AstDyS covariance | — | 23.2 km ((9091)), 102.2 km ((420248)) |

There are 166 comparisons, all within the declared tolerances. The tolerances, the data and their
sources are in [`astdyn/validation/README.md`](astdyn/validation/README.md).

**Bennu.** Its JPL ephemeris includes non-gravitational forces from the OSIRIS-REx solution, and
the default force model omits them. That explains the larger Bennu values.

The unit tests that need external data skip with a message when it is missing; with the data
installed, all of them pass on the three platforms below.

## Supported platforms

AstDyn and `ioccultcalc` build and pass the same checks on Linux, macOS and Windows. All
platforms use the same floating-point settings (`-ffp-contract=off`), so they give the same
numbers: for the two OWC events of 2026-12-25 the occelmnt XML written on Windows and on
Linux is identical byte for byte apart from the computation date in `<ID>`, and the JSON differs
only by rounding (1e-11 to 1e-15 relative).

| Platform | Compiler | Checked on | Result |
|---|---|---|---|
| macOS 14+ (arm64) | Apple Clang (Xcode) | MacBook Air M-series | all unit tests; validation 166/166 PASS |
| Linux (x86-64) | GCC 13.3, CMake 3.28 | Ubuntu 24.04.4 | 275/275 unit tests; validation 166/166 PASS; off-line OWC run with no network access |
| Windows 11 (x86-64) | MSYS2 UCRT64, GCC 16.2 | laptop, 2026-12-10 | 322/322 `ctest`; validation 166/166 PASS; off-line OWC run identical to Linux |

**Visual Studio (MSVC) is not supported yet.** It needs Visual Studio 2022 17.3 or later
(`<expected>`), and the code still uses `constexpr` math functions that MSVC rejects. On Windows,
use MSYS2/MinGW-w64 GCC as described in [`docs/INSTALL.md`](docs/INSTALL.md).

## Quick start

On Linux and macOS (on Windows, run the same commands in an MSYS2 UCRT64 shell):

```bash
git clone https://github.com/ITALOccult/AstDyn.git && cd AstDyn
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_TESTS=ON
cmake --build build -j
python3 astdyn/tools/ioccultcalc_setup.py --essential
ctest --test-dir build
```

Requirements, external data, build options and how to run the validation are in
[`docs/INSTALL.md`](docs/INSTALL.md).

## Using the library

```cpp
#include <astdyn/AstDynEngine.hpp>

astdyn::AstDynConfig config;
config.ephemeris_type = astdyn::EphemerisType::DE441;     // reads any DE4xx SPK file
config.ephemeris_file = "/path/to/de440s.bsp";
config.integrator_type = astdyn::IntegratorType::RKF78;
config.tolerance = 1e-14;
config.propagator_settings.include_planets = true;
config.propagator_settings.include_relativity = true;

// (9091), AstDyS orbit at MJD 61200: a [AU], e, i, node, argument of perihelion, M [deg]
auto orbit = astdyn::physics::KeplerianStateTyped<astdyn::core::ECLIPJ2000>::from_traditional(
    astdyn::time::EpochTDB::from_mjd(61200.0), 2.442200601, 0.205027150, 2.411258, 180.319004, 141.382167, 72.676114);

astdyn::AstDynEngine engine(config);
engine.set_initial_orbit(orbit);
auto at_event = engine.propagate_to(astdyn::time::EpochTDB::from_mjd(61399.0));
```

Frames and time scales are types. A position in GCRF and one in ECLIPJ2000 cannot be mixed, nor
can a TT epoch and a UTC one: a frame or time-scale mix-up is caught at compile time.

The complete examples are in [`astdyn/examples/basic/`](astdyn/examples/basic/README.md):

- propagating an AstDyS orbit;
- the astrometric position, as given by Horizons;
- the orbit fit to AstDyS observations.

## Searching for occultations

```bash
ioccultcalc --asteroid 9091 --jd-start 2461399.0 --duration 1.0 --min-moon-dist 0 \
            --out-dir out --xml-output events.xml --json-output events.json
```

`ioccultcalc --help` lists all options. The search needs the Gaia DR3 star catalogue
(`ioccultcalc_setup.py --packages`). The output is in Occult4's XML format, described in
[`docs/FORMATS.md`](docs/FORMATS.md).

### Off-line use with local data

`ioccultcalc` can also run with every input supplied locally and no network access, one
asteroid and one star at a time. This is how OccultWatcher Cloud can compute an AstDyS-based
prediction next to its JPL-based one:

```bash
ioccultcalc --off-line-mode \
    --asteroid 9091 --eq1 9091.eq1 --asteroid-info asteroids.csv --star star.csv \
    --ephemeris de440s.bsp --asteroid-ephemeris sb441-n16.bsp \
    --jd-start 2461399.5 --duration 1 --xml-output 9091.xml
```

- `--eq1`: the AstDyS orbit; H and G are taken from its `MAG` record and the path uncertainty from its covariance.
- `--star`: a CSV with the Gaia `gaia_source` column names (position, proper motion, parallax, the five errors and ten correlations, G/BP/RP, RUWE), searched instead of the star catalogue.
- `--asteroid-info`: a CSV with `number,name,diameter,diameter_error` (km); the diameter error is written into the occelmnt `<Object>` record.
- `--off-line-mode`: any attempt to reach JPL Horizons, the Gaia archive, AstDyS or the MPC stops the program (exit code 3); a missing `.eq1`, diameter or `MAG` record is an error, never a silent fall-back to a Horizons orbit.

For the two OWC events of 2026-12-25, run this way from the AstDyS orbits, the impact
parameter falls within 1σ of the OWC (JPL) prediction: +0.08σ for (9091) and −0.34σ for
(420248). Formats: [`docs/FORMATS.md`](docs/FORMATS.md) §5–6; details: `IOCCULTCALC_MANUAL.md` §3bis.
(420248) is excluded by the default Moon-distance filter on that date: add `--min-moon-dist 0`.

## Documentation

| Document | Content |
|---|---|
| [`docs/INSTALL.md`](docs/INSTALL.md) | Requirements, build on Linux, macOS and Windows, external data, tests, validation |
| [`docs/FORMATS.md`](docs/FORMATS.md) | AstDyS `.eq1` and `.rwo`, Occult4 and OWC XML elements, local star and asteroid CSV files |
| [`astdyn/docs/IOCCULTCALC_MANUAL.md`](astdyn/docs/IOCCULTCALC_MANUAL.md) | `ioccultcalc` user manual, including off-line use |
| [`docs/SATELLITE_BAND.md`](docs/SATELLITE_BAND.md) | Search band of the satellite of a Gaia DR4 binary candidate (`satellite_band`) |
| [`astdyn/docs/manual/ScientificReferenceManual.pdf`](astdyn/docs/manual/ScientificReferenceManual.pdf) | Library manual: time scales, frames, force model, integrators, orbit fit, covariance, API |
| [`docs/report_validazione_astrometrica/report_validazione_astrometrica.pdf`](docs/report_validazione_astrometrica/report_validazione_astrometrica.pdf) | Astrometric validation report, 12 pages, in Italian |
| [`astdyn/validation/README.md`](astdyn/validation/README.md) | Repeatable validation: data, tolerances, results |

## Contributing, citing, license

Contributions and problem reports are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md) and the
[code of conduct](CODE_OF_CONDUCT.md).

If this software contributes to work you publish, please cite it:

> Bigi, M. (2026). *ioccultcalc / AstDyn*. Zenodo. https://doi.org/10.5281/zenodo.21630566

MIT License; see [LICENSE](LICENSE).
