# Installation and build

## 1. Requirements

| Component | Version | Notes |
|---|---|---|
| C++ compiler | C++23: Clang 16+, GCC 13+ | Checked with Apple Clang 21 on macOS (arm64), GCC 13.3 on Ubuntu 24.04, GCC 16.2 (MSYS2 UCRT64) on Windows 11. MSVC is not supported yet. |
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

On Windows, install [MSYS2](https://www.msys2.org/) (for example `winget install MSYS2.MSYS2`),
open the **UCRT64** shell and install the toolchain and libraries:

```bash
pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja \
    mingw-w64-ucrt-x86_64-boost mingw-w64-ucrt-x86_64-curl mingw-w64-ucrt-x86_64-libxml2 \
    mingw-w64-ucrt-x86_64-zlib mingw-w64-ucrt-x86_64-sqlite3 mingw-w64-ucrt-x86_64-eigen3 \
    mingw-w64-ucrt-x86_64-nlohmann-json mingw-w64-ucrt-x86_64-gtest \
    mingw-w64-ucrt-x86_64-libgomp diffutils git python
```

`libgomp` is the OpenMP runtime of the programs; `diffutils` gives `cmp`, which some tests use
to compare output files.

Then follow the same steps as on Linux from that shell. Visual Studio (MSVC) does not build
AstDyn yet: it needs VS 2022 17.3 or later for `<expected>`, and some `constexpr` math is rejected.

## 2. Build

```bash
git clone https://github.com/ITALOccult/AstDyn.git
cd AstDyn
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_TESTS=ON
cmake --build build -j8
```

Give `-j` a number: without one, Ninja (the default generator of MSYS2) starts a job per core
plus two, and on a Windows laptop with 16 GB the build ran out of memory.

Options, all `OFF` unless stated:

| Option | Builds |
|---|---|
| `ASTDYN_BUILD_TESTS` | The unit tests (`ctest --test-dir build`) |
| `ASTDYN_BUILD_EXAMPLES` | The three basic examples in `astdyn/examples/basic/` |
| `ASTDYN_BUILD_VALIDATION` | The validation program, `astdyn/validation/` |
| `ASTDYN_USE_OPENMP` (`ON`) | OpenMP parallelization |
| `ASTDYN_BUILD_SHARED` (`ON`) | The shared library as well as the static one |

The tools are always built: `ioccultcalc` (occultation search) and `bsp_info` (contents of an SPK
file). They are in `build/astdyn/tools/bin/` (`ioccultcalc.exe` on Windows). `cmake --install build` installs them together
with the headers and `ioccultcalc_setup.py`.

## 3. External data

Some data is not in the repository. The installer downloads it into `~/.ioccultcalc/`, verifies
each file, and only then replaces the previous copy:

```bash
python3 astdyn/tools/ioccultcalc_setup.py               # report what is present and what is missing
python3 astdyn/tools/ioccultcalc_setup.py --essential   # observatory codes, DE440s, asteroid catalogue, diameters
python3 astdyn/tools/ioccultcalc_setup.py --perturbers  # sb441-n16.bsp, 646 MB
```

| Data | Size | Needed for |
|---|---|---|
| MPC observatory codes | 0.15 MB | Any reduction of observations. Without them, the fit stops with an error. |
| `de440s.bsp` (DE440, 1849–2150) | 31 MB | Planets, Moon, Earth |
| `sb441-n16.bsp` | 646 MB | The 16 most massive asteroids as perturbers; the validation needs it |
| Asteroid catalogue `allnum.db` | 345 MB | Orbits, names and diameters for `ioccultcalc` (AstDyS and NEODyS) |
| Measured diameters, in `allnum.db` | — | Gaia photocentre in the fit, duration (`--diameters`, JPL SBDB) |
| Gaia DR3 star catalogue | 1.2 GB | Occultation search with `ioccultcalc` (`--packages`) |

The library itself does not need the star catalogue. Only the occultation search does, and
not even that one in off-line mode, where the stars come from a local CSV file (`--star`); in
that mode every input can be given on the command line (`--eq1`, `--asteroid-info`,
`--ephemeris`, `--asteroid-ephemeris`), the IERS Earth orientation file `finals2000A.all` with
the `ASTDYN_EOP_FILE` variable or the key `earth_orientation.file`, and `~/.ioccultcalc/` is not
needed. Paths in configuration files may start with `~`, which is expanded to `HOME` (or
`USERPROFILE` on Windows).

The default data folder is `.ioccultcalc` in the home directory: `HOME`, or `USERPROFILE` when
`HOME` is unset (a Windows program started from Explorer or `cmd`). In the MSYS2 shell `HOME` is
`/home/<user>`, not the Windows profile where `ioccultcalc_setup.py` installs the data: there,
give the files explicitly (`--ephemeris`, `ASTDYN_EOP_FILE` or `earth_orientation.file`, and so
on) or set `HOME` to the profile.

### HTTPS certificates

The downloads of `ioccultcalc` (JPL Horizons, the Gaia archive, AstDyS, the MPC, DAMIT) check the
certificate of the server. On Windows the libcurl of MSYS2 looks for the list of the authorities
in `etc\ssl\certs\ca-bundle.crt`, beside the `bin` folder of the program, and that file exists only
where MSYS2 is installed. From version 4.5.0 AstDyn also uses the certificates of Windows, so the
file is not needed. If a download still fails with a certificate error, copy
`C:\msys64\ucrt64\etc\ssl\certs\ca-bundle.crt` from an MSYS2 installation to
`etc\ssl\certs\ca-bundle.crt` beside the `bin` folder.

A failed download is written to the standard error as `[rete] ERRORE`, with the service and the
reason, and the exit code of `ioccultcalc` is never 0 (`astdyn/docs/IOCCULTCALC_MANUAL.md`, exit
codes).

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
