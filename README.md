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
- **`ioccultcalc`**, the command-line occultation search, **`bsp_info`**, which lists the contents of an SPK file, and **`satellite_band`**, the search band of the satellite of a Gaia DR4 binary candidate, **`station_planner`**, which finds the best positions for the observers of an event, and **`astdyn_weight_table`**, which builds and updates the table of astrometric weights per observatory (manual §8.5);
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

## Building on macOS, Linux and Windows

AstDyn and its programs build from the same sources on the three platforms, with CMake and a
C++23 compiler (GCC 13+ or Clang 16+). All of them use the same floating-point settings
(`-ffp-contract=off`), so they give the same numbers.

**macOS** (Apple Clang from Xcode, Homebrew libraries):

```bash
brew install cmake boost eigen nlohmann-json sqlite libxml2 libomp
git clone https://github.com/ITALOccult/AstDyn.git && cd AstDyn
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_TESTS=ON
cmake --build build -j8
```

**Linux** (Debian or Ubuntu; other distributions need the same libraries):

```bash
sudo apt install build-essential cmake libboost-program-options-dev libcurl4-openssl-dev \
    libxml2-dev zlib1g-dev libsqlite3-dev libeigen3-dev nlohmann-json3-dev
git clone https://github.com/ITALOccult/AstDyn.git && cd AstDyn
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_TESTS=ON
cmake --build build -j8
```

On a machine with little memory (3 GB), add `-DASTDYN_BUILD_SHARED=OFF` and build with `-j2`.
If Boost or CURL are in a private prefix, pass it with `-DCMAKE_PREFIX_PATH=<prefix>`.

**Windows** (MSYS2, in the **UCRT64** shell; the package list is in
[`docs/INSTALL.md`](docs/INSTALL.md)): the same `git clone`, `cmake` and `cmake --build`
commands. In the MSYS2 shell `HOME` is `/home/<user>`, not the Windows profile where
`ioccultcalc_setup.py` installs the data: set `ASTDYN_EPHEMERIS_DIR` (and the variables of
[`docs/INSTALL.md`](docs/INSTALL.md) §4) to that folder before running `ctest`.
**Visual Studio (MSVC) is not supported yet**: it rejects some `constexpr` math functions.

Then, on every platform: `python3 astdyn/tools/ioccultcalc_setup.py --essential` installs the
external data and `ctest --test-dir build` runs the tests.

### Checked on version 4.5.0

Release build with tests and validation, then `ctest` with the external data installed and the
frozen validation. The OWC events were run off line with the same input files as for 4.4.2.
On Windows the downloads were also checked outside MSYS2, without `ca-bundle.crt`.

| Platform | Compiler | Unit tests (`ctest`) | Validation | OWC events of 2026-12-25, with the fit |
|---|---|---|---|---|
| macOS 27.3 (arm64), MacBook Air | Apple Clang 21 (Xcode) | 641/641, none skipped | 166/166 PASS | (9091) and (420248): XML and JSON identical to 4.4.2, but for the time of the prediction |
| Linux (x86-64), Ubuntu 26.04 | GCC 15.2 | 641/641, none skipped | 166/166 PASS | (9091) and (420248): XML and JSON identical to 4.4.2 built on the same machine, but for the time of the prediction |
| Windows 11 (x86-64), MSYS2 UCRT64 | GCC 16.2 | 641/641, 2 POSIX socket tests skipped | 166/166 PASS | (9091) identical to macOS; (420248) differs in the last digit of `Elements` (about 4 m and 0.4 ms), as with 4.4.2 |

### Checked on version 4.4.2

Release build from scratch with tests and validation, then `ctest` with the external data
installed and the frozen validation. The OWC events were run off line with the same input files
as for 4.4.1. On Windows: 596/596 and 166/166 PASS, (9091) identical to macOS, (420248) within 4 m
and 0.4 ms.

| Platform | Compiler | Unit tests (`ctest`) | Validation | OWC events of 2026-12-25, with the fit |
|---|---|---|---|---|
| macOS (arm64), MacBook Air | Apple Clang 21 (Xcode) | 596/596, none skipped | 166/166 PASS | profile `legacy`: XML identical to 4.3.1; profile `italoccult`: (9091) 3886 observations, RMS 0.331245″, path moved by +0.023 km and −0.033 s from 4.4.1 by the photocentre of its Gaia positions; (420248) 289 observations, RMS 0.339703″, XML identical to 4.4.1 |
| Linux (x86-64), Ubuntu 24.04 | GCC 13.3 | 596/596, none skipped | 166/166 PASS | profile `italoccult`: XML identical to macOS for both events; profile `legacy`: XML identical to 4.4.0 and 4.4.1 on the same machine |

### Checked on version 4.4.1

Release build from scratch with tests and validation, then `ctest` with the external data
installed and the frozen validation. The OWC events were run off line with the same input files
as for 4.4.0. Windows has not been checked for 4.4.1 yet.

| Platform | Compiler | Unit tests (`ctest`) | Validation | OWC events of 2026-12-25, with the fit |
|---|---|---|---|---|
| macOS (arm64), MacBook Air | Apple Clang 21 (Xcode) | 587/587, none skipped | 166/166 PASS | profile `legacy`: XML identical to 4.3.1; profile `italoccult`: (9091) 3886 observations, RMS 0.331245″, path moved by −0.140 km and +0.341 s from 4.4.0 by the deflection of its Gaia positions; (420248) 289 observations, RMS 0.339703″, XML identical to 4.4.0 |
| Linux (x86-64), Ubuntu 24.04 | GCC 13.3 | 587/587, none skipped | 166/166 PASS | profile `italoccult`: same fits as macOS ((9091) 3886 observations, RMS 0.331245″; (420248) 289 observations, RMS 0.339703″); XML identical to macOS for (420248), one unit in the last digit of x in the `Elements` line for (9091) (0.6 m); profile `legacy`: XML identical to 4.3.0 and 4.4.0 on the same machine |

### Checked on version 4.4.0

Release build from scratch with tests and validation, then `ctest` with the external data
installed and the frozen validation. The OWC events were run off line with the same input files
as for 4.3.1.

| Platform | Compiler | Unit tests (`ctest`) | Validation | OWC events of 2026-12-25 |
|---|---|---|---|---|
| macOS (arm64), MacBook Air | Apple Clang 21 (Xcode) | 572/572, none skipped | 166/166 PASS | profile `legacy`: XML identical to 4.3.1; profile `italoccult`: same fit as 4.3.1 ((9091) 3886 observations, RMS 0.331314″; (420248) 289 observations, RMS 0.339703″), path moved by +0.063 km and +0.020 s for (9091), −0.094 km and +0.009 s for (420248), from the `occult` light deflection and the RKF78 fit |
| Linux (x86-64), Ubuntu 24.04 | GCC 13.3 | 572/572, none skipped | 166/166 PASS | from the AstDyS orbit, off line, without the fit: XML identical to macOS |
| Windows 11 (x86-64), MSYS2 UCRT64 | GCC 16.2 | 572/572, 2 POSIX socket tests skipped | 166/166 PASS | with the fit: (9091) and (420248) fits identical to macOS; XML not compared line by line with macOS |

### Checked on version 4.3.1

Release build from scratch with tests and validation, then `ctest` with the external data
installed and the frozen validation. On Windows and macOS the OWC events were run off line with
the same input files (observations, Gaia FPR cache, Eggl 2020 `bias.dat`, IERS file).

| Platform | Compiler | Unit tests (`ctest`) | Validation | OWC events of 2026-12-25 |
|---|---|---|---|---|
| macOS (arm64), MacBook Air | Apple Clang 21 (Xcode) | 509/509, none skipped | 166/166 PASS, identical to 4.3.0 | `ioccultcalc` with the fit (profile `italoccult`): (9091) 3886 observations, RMS 0.331314″; (420248) 289 observations, RMS 0.339703″; XML identical to 4.3.0 |
| Windows 11 (x86-64), MSYS2 UCRT64 | GCC 16.2 | 509/509 | 166/166 PASS | same fit as macOS (observations, RMS, rejections); in the XML only the last digit of x and y of the `Elements` line differs (0.6 m for (9091), 2.6 m for (420248)), the rest is identical |
| Linux (x86-64), Ubuntu 24.04 | GCC 13.3 | 508/508 on 4.3.0 | 166/166 PASS on 4.3.0 | same values as macOS on 4.3.0 |

The Linux row was measured on 4.3.0: 4.3.1 changes how the home folder is found on Windows, the
tests and the documentation, not the computations.

### Checked on version 4.3.0

Release build from scratch with tests, examples and validation, then `ctest` with the external
data installed and the frozen validation, **on macOS only**: Linux and Windows were not
rechecked for 4.3.0 (see 4.2.1 below for them).

| Platform | Compiler | Unit tests (`ctest`) | Validation | OWC events of 2026-12-25 |
|---|---|---|---|---|
| macOS (arm64), MacBook Air | Apple Clang 21 (Xcode) | 508/508, none skipped | 166/166 PASS | validation `event` results identical to 4.2.1; `ioccultcalc` with the fit (default profile `italoccult`): (9091) 3886 observations, RMS 0.331″; (420248) 289 observations, RMS 0.340″ |

### Checked on version 4.2.1

Release build from scratch with tests, examples and validation, then `ctest` with the external
data installed and the frozen validation (`astdyn/validation/run_validation.py`):

| Platform | Compiler | Unit tests (`ctest`) | Validation | OWC events of 2026-12-25 |
|---|---|---|---|---|
| macOS (arm64), MacBook Air | Apple Clang 21 (Xcode) | 393/393, none skipped | 166/166 PASS | (9091) +0.087 km, (420248) +0.176 km vs OWC |
| Linux (x86-64), Ubuntu | GCC 15.2, CMake 3.31 | 393/393, none skipped | 166/166 PASS | same values as macOS |
| Windows 11 (x86-64), MSYS2 UCRT64 | GCC 16.2, CMake 4.5 | 393/393; two tests skipped (they need POSIX sockets) | 166/166 PASS | same values as macOS |

The Linux row was measured on the 4.2.1 candidate just before the last commit, which only
changes two tests; that commit was checked on Linux with GCC 13 (393/393).

The four `event` results of the validation (time of closest approach, impact parameter, shadow
speed, 1σ for (9091) and (420248), JPL and AstDyS orbits) are identical on the three platforms
to the printed digits, except one impact parameter that differs by 0.1 m between Linux and the
other two (847.3991 vs 847.3992 km). They are also identical to those of versions 4.0.0, 4.1.0 and 4.2.0.

## Code certification

Every method, class and source file of the library, of the distributed programs
(`ioccultcalc`, `bsp_info`, `satellite_band`, `station_planner`, `astdyn_weight_table`, `ioccultcalc_setup.py`,
`scarica_gaia_satelliti.py`), of the validation and of the basic examples is certified
**Gold** with [uses-certifier](https://github.com/manvalan/uses-certifier) against the rules of
[uses-rules](https://github.com/manvalan/uses-rules): 914 files out of 914. Gold means, among
other rules: methods of at most 24 lines, cyclomatic complexity at most 7, at most 4
parameters, nesting at most 3; classes of at most 12 methods and 7 fields; lines of at most 80
characters; no magic numbers outside constants files; documentation on public functions and
classes. The certificate, `certification/uses-certificate.json`, holds the code of every
element and is committed with the sources; `uses-certifier check` verifies that it still
matches the code:

```bash
pip install git+https://github.com/manvalan/uses-certifier
uses-certifier fetch-rules
uses-certifier check      # prints "Certification check OK"
```

How to keep the code Gold when changing it is in [`AGENTS.md`](AGENTS.md).

## Quick start

On Linux and macOS (on Windows, run the same commands in an MSYS2 UCRT64 shell):

```bash
git clone https://github.com/ITALOccult/AstDyn.git && cd AstDyn
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_TESTS=ON
cmake --build build -j8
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
    astdyn::time::EpochTDB::from_mjd(61200.0),
    {2.442200601, 0.205027150, 2.411258, 180.319004, 141.382167, 72.676114});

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

## Covariance and fit partials

Since version 4.2.0 the orbit uncertainty follows the same dynamics as the orbit. The state
transition matrix Φ, used for the partial derivatives of the fit and for the covariance of a
prediction, is integrated with the integrator chosen for the propagation and with the Jacobian
of every enabled force (Sun, planets and Moon, solar and Earth J2, asteroid perturbers,
relativity with its velocity partials, Yarkovsky and radiation pressure). Three keys of the
engine configuration (`AstDynConfig::stm`, or the `stm` section of the configuration file)
choose how:

| Key | Default (4.2.0) | Other values |
|---|---|---|
| `stm.integrator` | `auto`: the propagation's integrator (RKF78, AAS with one central body, GRKN64), or a dedicated RKF78 when that integrator cannot carry the variational equations (RK4, SABA4, Gauss, Radau) | `propagator`: that integrator or an error; `dedicated`: always the RKF78 at 1e-11 |
| `stm.jacobian` | `force_field`: `ForceField::acceleration_jacobian()`, every enabled force | `gravity`: Sun and planets as point masses; `numerical`: central differences of the whole derivative |
| `stm.transport` | `integrator`: Φ and the state at closest approach from `AstDynEngine::transition_matrix()`; the second-order tensor Ψ still gives bias, skewness and the nonlinearity index | `tensor`: Φ from the state transition tensor's own AAS kernel |

`stm.integrator: dedicated`, `stm.jacobian: gravity` and `stm.transport: tensor` give back the
behaviour of versions up to 4.1.0. With the new defaults the fitted orbits do not change (the
partials only steer the iterations: (203) Pompeja lands within 1e-12 AU, same RMS, same
iterations) and the path uncertainty of the OWC events of 2026-12-25 changes by about 1e-7 in
relative terms (see the 4.2.0 release notes).

## Orbit fit: the `italoccult` profile

The orbit fit to the observations (`diffcorr.enabled: true`) has one key that sets every
choice at once, `fit.profile` (or `--fit-profile`), and one key per choice that overrides it.
The default, `italoccult`, is the treatment measured on the observed conjunctions of 20 Occult4
events of 2026, each fitted on the observations up to the day before: median error 1.5-1.7 km
across the track and 6-7 km along it, with sigmas that contain the errors (jackknife: 80% within
1σ across the track, 70% along). `legacy` gives back the fit of release 4.2.1, results unchanged.

| Key | `italoccult` (default) | `legacy` | Other values |
|---|---|---|---|
| `fit.profile` | `italoccult` | `legacy` | — |
| `diffcorr.gaia_fpr` | `archive`: Gaia FPR beside the `.rwo`, else cached in `~/.ioccultcalc/gaia_fpr`, else downloaded | `companion`: only beside the `.rwo` | `off` |
| `diffcorr.night_weighting` | `jpl` | `veres` | `astdys`, `correlated` |
| `diffcorr.station_floor` | `true` | `true` | `false` |
| `diffcorr.station_weight_min` | `1` | `0.5` | any factor |
| `diffcorr.catalog_debiasing` | `eggl2020` (`~/.ioccultcalc/debias/bias.dat`, `ioccultcalc_setup.py --debias`) | `fcct14` | `none`, path of a `bias.dat` |
| `diffcorr.covariance` | `jackknife`, never below the formal one | `formal` | `cr2` |
| `diffcorr.jackknife_min_groups` | `10` | `10` | any integer |
| `diffcorr.outlier_rejection` | `carpino` | `ramp` | — |
| `diffcorr.carpino_keeps_gaia` | `true` | `false` | — |
| `diffcorr.group_weighting` | `off` | `off` | `k`, `k_block`, `k_block_bias` |
| `diffcorr.gaia_fpr_cache` | `~/.ioccultcalc/gaia_fpr` | same | any directory |
| `diffcorr.gaia_light_deflection` | `true`: the Sun's deflection of the Gaia positions | `false` | — |
| `diffcorr.fit_rkf78` | `true`: RKF78, the integrator of the predictions | `false`: RK4, step 0.1 day | — |
| `star.light_deflection` | `occult`, as Occult4 | `star`, as 4.3.1 | `none`, `differential`, `owc` |

Without the Gaia FPR astrometry, which neither AstDyS nor the MPC distribute and JPL uses, the
median cross-track error on the same events was 19.1 km instead of 1.0 km. Off line and with
nothing cached the fit goes on without Gaia and says so. The C++ API holds the same choices in
`astdyn::pipeline::FitOptions` ([`docs/API_PIPELINE.md`](docs/API_PIPELINE.md)); the manual
explains each one ([§8.0](astdyn/docs/IOCCULTCALC_MANUAL.md#80-the-fit-profile-italoccult-default-and-legacy)).

Since 4.4.0 the fit can also solve for the non-gravitational parameters A1, A2, A3
(`diffcorr.nongrav_fit`), take the Occult4 occultations of the asteroid as astrometry
(`diffcorr.occultations`), and publish the fitted orbits as `.eq1` files with a changelog
(`--publish-orbits <dir>`). An orbit with fitted A_k has 28 or more `COV` values: readers that
expect exactly 21, 4.3.1 included, refuse it. A fit that was asked for and failed ends the
program with exit code 5, after the predictions made with the given orbit; exit code 4 means that
Gaia FPR was required (`diffcorr.gaia_fpr_required`) and not available, and exit code 6 that a
download failed (the Gaia archive, JPL Horizons, ...) and the outputs were written without its data.

The Gaia errors and colours of the stars found are asked in one query, with one more try when the
archive does not answer within 15 s. After that the search ends without them, and says so for each
event: in the JSON, `warnings` holds `star_errors_missing` (the uncertainty is the orbit's alone) or
`star_colours_missing` (V is Gaia's G; `star.mag_drop_approximate` is `true`), and the command line
prints a line. Nothing is cached for those stars: the next run asks again. The XML does not change.
`ASTDYN_GAIA_TAP_URL` names another TAP server for this query.

## Searching for occultations

```bash
ioccultcalc --asteroid 9091 --jd-start 2461399.0 --duration 1.0 --min-moon-dist 0 \
            --out-dir out --xml-output events.xml --json-output events.json
```

`ioccultcalc --help` lists all options. The search needs the Gaia DR3 star catalogue
(`ioccultcalc_setup.py --packages`). The output is in Occult4's XML format, described in
[`docs/FORMATS.md`](docs/FORMATS.md).

With `--shape-models` the outputs also carry the shadow of the
[DAMIT](https://damit.cuni.cz) shape models (CC BY 4.0), beside the circular one; off by
default. Rules and limits: [`docs/SHAPE_MODELS.md`](docs/SHAPE_MODELS.md).

### Off-line use with local data

`ioccultcalc` can also run with every input supplied locally and no network access, one
asteroid and one star at a time. This is how OccultWatcher Cloud can compute an AstDyS-based
prediction next to its JPL-based one:

```bash
export ASTDYN_EOP_FILE=finals2000A.all
ioccultcalc --off-line-mode \
    --asteroid 9091 --eq1 9091.eq1 --asteroid-info asteroids.csv --star star.csv \
    --ephemeris de440s.bsp --asteroid-ephemeris sb441-n16.bsp \
    --jd-start 2461399.5 --duration 1 --xml-output 9091.xml
```

- `--eq1`: the AstDyS orbit; H and G are taken from its `MAG` record and the path uncertainty from its covariance.
- `--star`: a CSV with the Gaia `gaia_source` column names (position, proper motion, parallax, the five errors and ten correlations, G/BP/RP, RUWE), searched instead of the star catalogue.
- `--asteroid-info`: a CSV with `number,name,diameter,diameter_error` (km); the diameter error is written into the occelmnt `<Object>` record.
- `--off-line-mode`: any attempt to reach JPL Horizons, the Gaia archive, AstDyS or the MPC stops the program (exit code 3); a missing `.eq1`, diameter or `MAG` record is an error, never a silent fall-back to a Horizons orbit, and so is a missing or unreadable Earth orientation file.
- `ASTDYN_EOP_FILE`: the IERS Earth orientation file (UT1−UTC, polar motion), [`finals2000A.all`](https://datacenter.iers.org/data/9/finals2000A.all). It can also be given with the key `earth_orientation.file` of the `--conf` file, which wins over the variable; with neither, `~/.ioccultcalc/iers/finals2000A.all` is used.

Before going off line, the MPC observations newer than the AstDyS orbit and the observatory
codes can be downloaded with `--download-observations <dir>` and `--update-observatories`; an
orbit refined with them is labelled `ITALOccult` in the output (manual §8.5).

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
| [`docs/SHAPE_MODELS.md`](docs/SHAPE_MODELS.md) | Shadow bands and durations from the DAMIT shape models (`--shape-models`) |
| [`docs/SATELLITE_BAND.md`](docs/SATELLITE_BAND.md) | Search band of the satellite of a Gaia DR4 binary candidate (`satellite_band`) |
| [`docs/STATION_PLANNER.md`](docs/STATION_PLANNER.md) | Best positions for the observers of an event (`station_planner`) |
| [`docs/DEPRECATIONS.md`](docs/DEPRECATIONS.md) | Signatures to be removed by 1 March 2027, and what replaces them |
| [`astdyn/docs/manual/ScientificReferenceManual.pdf`](astdyn/docs/manual/ScientificReferenceManual.pdf) | Library manual: time scales, frames, force model, integrators, orbit fit, covariance, API |
| [`docs/report_validazione_astrometrica/report_validazione_astrometrica.pdf`](docs/report_validazione_astrometrica/report_validazione_astrometrica.pdf) | Astrometric validation report, 12 pages, in Italian |
| [`astdyn/validation/README.md`](astdyn/validation/README.md) | Repeatable validation: data, tolerances, results |

## Contributing, citing, license

Contributions and problem reports are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md) and the
[code of conduct](CODE_OF_CONDUCT.md).

If this software contributes to work you publish, please cite it:

> Bigi, M. (2026). *ioccultcalc / AstDyn*. Zenodo. https://doi.org/10.5281/zenodo.21630566

MIT License; see [LICENSE](LICENSE).
