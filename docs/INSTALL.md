# Installation and build

## 1. Requirements

| Component | Version | Notes |
|---|---|---|
| C++ compiler | C++23: Clang 16+, GCC 13+ | Checked with Apple Clang 21 on macOS (arm64) |
| CMake | 3.15+ | Checked with 4.4 |
| Boost | 1.70+ (`program_options`) | Command-line tools |
| CURL, LibXml2, ZLIB, SQLite3 | system packages | Horizons queries, XML, catalogues |
| Eigen3 | 3.4 | Downloaded by CMake if not found |
| nlohmann_json | 3.x | Downloaded by CMake if not found |
| GoogleTest | any | Only for the tests; downloaded if not found |
| OpenMP | optional | Parallel search; `-DASTDYN_USE_OPENMP=OFF` disables it |
| Python 3 | 3.9+ | Data installer and validation (standard library only) |

On macOS with Homebrew:

```bash
brew install cmake boost eigen nlohmann-json sqlite libxml2 libomp
```

On Debian or Ubuntu:

```bash
sudo apt install build-essential cmake libboost-program-options-dev libcurl4-openssl-dev libxml2-dev zlib1g-dev libsqlite3-dev libeigen3-dev nlohmann-json3-dev
```

## 2. Build

```bash
git clone https://github.com/ITALOccult/AstDyn.git
cd AstDyn
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_TESTS=ON
cmake --build build -j
```

Options, all `OFF` unless stated:

| Option | Builds |
|---|---|
| `ASTDYN_BUILD_TESTS` | The unit tests (`ctest --test-dir build`) |
| `ASTDYN_BUILD_EXAMPLES` | The three basic examples in `astdyn/examples/basic/` |
| `ASTDYN_BUILD_VALIDATION` | The validation program, `astdyn/validation/` |
| `ASTDYN_USE_OPENMP` (`ON`) | OpenMP parallelization |
| `ASTDYN_BUILD_SHARED` (`ON`) | The shared library as well as the static one |

The tools are always built: `ioccultcalc` (occultation search) and `bsp_info` (contents of an SPK
file). They are in `build/astdyn/tools/bin/`. `cmake --install build` installs them together
with the headers and `ioccultcalc_setup.py`.

## 3. External data

Some data is not in the repository. The installer downloads it into `~/.ioccultcalc/`, verifies
each file, and only then replaces the previous copy:

```bash
python3 astdyn/tools/ioccultcalc_setup.py               # report what is present and what is missing
python3 astdyn/tools/ioccultcalc_setup.py --essential   # observatory codes, DE440s, asteroid catalogue
python3 astdyn/tools/ioccultcalc_setup.py --perturbers  # sb441-n16.bsp, 646 MB
```

| Data | Size | Needed for |
|---|---|---|
| MPC observatory codes | 0.15 MB | Any reduction of observations. Without them, the fit stops with an error. |
| `de440s.bsp` (DE440, 1849–2150) | 31 MB | Planets, Moon, Earth |
| `sb441-n16.bsp` | 646 MB | The 16 most massive asteroids as perturbers; the validation needs it |
| Asteroid catalogue `allnum.db` | 345 MB | Orbits, names and diameters for `ioccultcalc` (AstDyS and NEODyS) |
| Gaia DR3 star catalogue | 1.2 GB | Occultation search with `ioccultcalc` (`--packages`) |

The library itself does not need the star catalogue. Only the occultation search does.

## 4. Tests

```bash
ctest --test-dir build -j8
```

Some tests need the external data, and they **skip with a message** when it is missing. To run
all of them:

```bash
export ASTDYN_EPHEMERIS_PATH=$HOME/.ioccultcalc/ephemerides/de440s.bsp
export ASTDYN_ASTEROID_SPK=$HOME/.ioccultcalc/ephemerides/sb441-n16.bsp
export ASTDYN_ASTEROID_SPK_FULL=$HOME/.ioccultcalc/ephemerides/sb441-n373s.bsp   # optional
export ASTDYN_OBSCODES=$HOME/.ioccultcalc/observatories/ObsCodes.txt
ctest --test-dir build -j8
```

The test data in `astdyn/tests/data/` is found automatically.

## 5. Validation

The repeatable validation compares AstDyn with JPL Horizons, AstDyS, Gaia DR3 and OWC on frozen real
data. It is described in `astdyn/validation/README.md`.

```bash
cmake -S . -B build -DASTDYN_BUILD_VALIDATION=ON && cmake --build build --target astdyn_validation
python3 astdyn/validation/run_validation.py build/astdyn/validation/astdyn_validation
```

## 6. Using the library from another CMake project

```cmake
add_subdirectory(path/to/AstDyn/astdyn astdyn)
target_link_libraries(my_program PRIVATE astdyn)
```

The three examples in `astdyn/examples/basic/` show propagation, the astrometric position and the
orbit fit.
