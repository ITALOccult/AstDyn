# ioccultcalc — User Manual

A high-precision engine for predicting stellar occultations by asteroids,
built on the AstDyn celestial-mechanics library.

This manual supersedes the earlier separate documents `ioccultcalc_guide.md`,
`config_manual.md`, `EPHEMERIS_SUPPORT.md`, `ASTDYS_FORMAT.md`,
`OOP_CONFIG_SHORT.md` and `integratori.md`.

---

## Table of contents

1. [What ioccultcalc does](#1-what-ioccultcalc-does)
2. [Installation and external data](#2-installation-and-external-data)
3. [Quick start](#3-quick-start)
3bis. [Off-line use with local data (OccultWatcher Cloud)](#3bis-off-line-use-with-local-data-occultwatcher-cloud)
4. [Configuration files](#4-configuration-files)
5. [Selecting objects and the time window](#5-selecting-objects-and-the-time-window)
6. [The physical model](#6-the-physical-model)
7. [Numerical integrators](#7-numerical-integrators)
8. [Observations and orbit fitting](#8-observations-and-orbit-fitting)
8bis. [Binary asteroids and their satellites](#8bis-binary-asteroids-and-their-satellites)
9. [How events are discovered](#9-how-events-are-discovered)
9bis. [The occulted star: corrections, diameter and quality](#9bis-the-occulted-star-corrections-diameter-and-quality)
10. [Output and visualisation](#10-output-and-visualisation)
11. [Two-stage campaigns](#11-two-stage-campaigns)
12. [Data formats](#12-data-formats)
13. [Appendix A — complete key reference](#appendix-a--complete-key-reference)
14. [Appendix B — the JSON result format](#appendix-b--the-json-result-format)
15. [Appendix C — troubleshooting](#appendix-c--troubleshooting)

---

## 1. What ioccultcalc does

Given a set of asteroids and a time window, `ioccultcalc` finds the stars that
each asteroid will occult, computes when and where the shadow crosses the Earth,
and estimates how uncertain that prediction is.

The chain of computation is:

1. orbital elements are read from a local catalogue, from AstDyS files, or from
   JPL Horizons;
2. each orbit is propagated through the search window with a full force model;
3. the resulting sky path is searched against a Gaia DR3 catalogue for stars
   that fall within a discovery corridor;
4. candidate events are refined to sub-millisecond closest-approach timing;
5. the shadow track is projected onto the Earth's surface;
6. the positional uncertainty is propagated into an error ellipse on the sky
   plane.

Optionally the orbit can be **refined on its own astrometric observations**
before prediction, in which case both the orbit and its uncertainty are computed
locally rather than imported (see §8).

---

## 2. Installation and external data

`ioccultcalc` needs data that is not distributed with the source code:
observatory codes, planetary ephemerides, an asteroid catalogue and a stellar
catalogue. **The program runs without them, but produces worse results — and
not always visibly.**

The clearest example: without the MPC observatory catalogue every observation is
reduced from the geocentre, losing topocentric parallax. On a test fit of
asteroid 820987 this changed the RMS of the residuals from 0.26″ to 1.59″ — a
factor of six, with no error message beyond a warning that is easy to miss.

### 2.1 Checking what you have

    python3 tools/ioccultcalc_setup.py

This downloads nothing. It reports, for each dataset, whether it is present, how
large and how old it is, and — when missing — what the consequences are and how
to install it.

### 2.2 Installing the essentials

    python3 tools/ioccultcalc_setup.py --essential

This fetches the observatory codes, the planetary ephemeris and the asteroid
catalogue. The stellar catalogue is a separate, larger download:

```bash
python3 tools/ioccultcalc_setup.py --packages
```

Individual datasets can be requested with `--obscodes`, `--ephemerides`,
`--perturbers` or `--catalog`; `--force` re-downloads something already present.

Source addresses live in `data/manifest.json`, which the tool reads from the
repository rather than having them compiled in, so a source can move without
requiring a new release. `--manifest FILE` uses a local copy instead.

Downloads go to a temporary file, are verified, and only then installed — a
previous copy is kept as `.bak`. An interrupted download never damages data in
use.

The observatory codes can also be updated by `ioccultcalc` itself, from the MPC
Observatory Codes API:

```bash
ioccultcalc --update-observatories               # ~/.ioccultcalc/observatories/ObsCodes.txt
ioccultcalc --update-observatories=ObsCodes.txt  # another file
```

The new list replaces the old one (kept as `.bak`) only when it is complete: at
least 2000 stations, the well-known ones included.

### 2.3 The datasets

| dataset | location | size | source |
|---------|----------|------|--------|
| observatory codes | `~/.ioccultcalc/observatories/ObsCodes.txt` | 150 KB | Minor Planet Center |
| planetary ephemeris | `~/.ioccultcalc/ephemerides/de440s.bsp` | 31 MB | JPL NAIF |
| asteroid perturbers | `~/.ioccultcalc/ephemerides/sb441-n16.bsp` | 645 MB | JPL |
| asteroid catalogue | `~/.ioccultcalc/database/allnum.db` | 295 MB | AstDyS + NEODyS |
| measured diameters | columns of `allnum.db` | — | JPL SBDB (`--diameters`) |
| stellar catalogue | `~/.catalog/crossreference/gaia_dr3_occult_pro.db` | 1.2 GB compressed | prepared package |

### The stellar catalogue

This one has no public source: it is a processed extract of Gaia DR3 carrying a
spatial index, proper motions, RUWE and cross-identifications with the classical
catalogues. It is distributed as a compressed package:

```bash
python3 tools/ioccultcalc_setup.py --packages
```

The download is verified against a SHA-256 checksum before installation, so a
truncated transfer or an error page saved under the right name is rejected
rather than installed.

| package | stars | limit | compressed | expanded |
|---------|-------|-------|-----------|----------|
| `gaia_mag14` (default) | 16.8 M | G ≤ 14 | 1.2 GB | ~3.2 GB |
| `gaia_mag15` | 36.9 M | G ≤ 15 | — | ~6.5 GB |
| `gaia_mag16` | 78.0 M | G ≤ 16 | — | ~14.7 GB |

Only the first is published so far. Magnitude 14 covers the occultations that
are realistically observable with amateur equipment: beyond it the light drop
becomes hard to record with a useful signal-to-noise ratio. Choose another with
`--package gaia_mag15`.

The engine looks for the catalogue at
`~/.catalog/crossreference/gaia_dr3_occult_pro.db`, which is where the setup
tool installs it, so no configuration is needed. To use a different file, the
`catalog_config` key takes an inline JSON string:

```yaml
catalog_config: '{"catalog_type":"sqlite_dr3","sqlite_file_path":"~/path/to/catalogue.db"}'
```

`data/manifest.json` in the repository lists all sources with their expected
sizes and verification criteria; the setup tool reads it, so a source can move
without requiring a new release.

### 2.4 A note on de441

`de441.bsp` covers a far wider time span than `de440s.bsp`, but it is 3 GB and
will stall machines with limited memory. It is deliberately **not** among the
essential datasets. `de440s.bsp` covers 1849–2150, which is ample for
occultation work.

---

## 3. Quick start

A single asteroid over a short window:

```bash
ioccultcalc --asteroid 4 --jd-start 2461131.5 --duration 30.0 \
            --out-dir campaign_2026 --prefix vesta
```

The same through a configuration file, which is the preferred way for anything
beyond a quick test:

```yaml
# vesta.yaml
objects:
  asteroids: "4"

time:
  start: "2026-07-01"
  duration_days: 30

filters:
  star_mag_max: 14.5

out-dir: "campaign_2026"
prefix: "vesta"
```

```bash
ioccultcalc --conf vesta.yaml
```

### Command-line arguments

| argument | meaning |
|----------|---------|
| `--conf <file>` | configuration file (YAML or JSON) |
| `--asteroid <list>` | target IDs, e.g. `1,4` or `@targets.txt` |
| `--jd-start <jd>` | start of the search window, Julian Date (TDB) |
| `--duration <days>` | length of the window (default 1.0) |
| `--mag <limit>` | faint magnitude limit for stars |
| `--out-dir <path>` | base directory for output |
| `--prefix <str>` | prefix for per-event files (default `occ`) |
| `--xml-output <f>` | Occult4-compatible XML summary |
| `--svg-output <f>` | world map |
| `--shape-models` | adds the shadow of the DAMIT shape models to JSON, KML and maps ([SHAPE_MODELS.md](../../docs/SHAPE_MODELS.md)) |
| `--shape-cache <dir>` | local copy of the DAMIT models (default `~/.ioccultcalc/damit`) |
| `--bsp <file>` | SPK file with satellite ephemerides |
| `--system-ids <ids>` | NAIF IDs of system bodies, e.g. `101,201` |
| `--star <id or file>` | a Gaia `source_id` to keep, or a CSV file of stars searched instead of the catalogue (§3bis) |
| `--asteroid-info <file>` | CSV with name, diameter and diameter error per asteroid (§3bis) |
| `--eq1 <file>` | AstDyS `.eq1` orbit of the single `--asteroid` |
| `--elements-dir <dir>` | directory of `<number>.eq1` orbits (same as `objects.elements_dir`) |
| `--ephemeris <file>` | planetary ephemeris (`ephemeris.file`) |
| `--asteroid-ephemeris <file>` | SPK of the perturbing asteroids (`ephemeris.asteroid_file`) |
| `--off-line-mode` | never go online (§3bis) |
| `--download-observations <dir>` | save the MPC observations of every `--asteroid` in `<dir>/<id>.mpc`, their ADES uncertainties in `<dir>/<id>.rms`, and stop (§8.5) |
| `--observations-since <date>` | with `--download-observations`: only those made since this date (YYYY-MM-DD, UTC) |
| `--publish-orbits <dir>` | fit every `--asteroid` and write `<dir>/<id>.eq1` with covariance and a line of `<dir>/<id>.changelog`, and stop (§8.5) |
| `--update-observatories[=<file>]` | update the MPC observatory codes and stop (§2.2) |
| `--fit-profile <name>` | every choice of the orbit fit: `italoccult` (default) or `legacy` (§8.0) |
| `--gaia-fpr`, `--night-weighting`, `--station-floor`, `--catalog-debiasing`, `--fit-covariance`, `--jackknife-min-groups`, `--outlier-rejection`, `--carpino-keeps-gaia`, `--group-weighting`, `--gaia-fpr-cache` | one choice of the fit each, as the `diffcorr.*` key of the same name (`--fit-covariance`: `diffcorr.covariance`, since `--covariance` is the covariance file) (§8.0) |

Where a setting exists in both places, the configuration file takes precedence
over the command line, which in turn takes precedence over the legacy flat keys.

---

## 3bis. Off-line use with local data (OccultWatcher Cloud)

`ioccultcalc` can run with every input supplied locally, one asteroid and one star at a
time, for example to compute an AstDyS-based prediction next to a JPL-based one:

```bash
ioccultcalc --off-line-mode \
    --asteroid 9091 --eq1 9091.eq1 --asteroid-info asteroids.csv \
    --star star.csv \
    --ephemeris de440s.bsp --asteroid-ephemeris sb441-n16.bsp \
    --jd-start 2461399.5 --duration 1 \
    --xml-output 9091.xml
```

| Input | Option | Format |
|---|---|---|
| Orbit, H and G | `--eq1` (one asteroid) or `--elements-dir` | AstDyS `.eq1`; H and G from its `MAG` record |
| Name, diameter, diameter error | `--asteroid-info` | CSV, see `docs/FORMATS.md` §6 |
| Stars | `--star <file.csv>` | CSV with Gaia `gaia_source` column names, see `docs/FORMATS.md` §5 |
| Planetary ephemeris | `--ephemeris` | JPL DE `.bsp` |
| Perturbing asteroids | `--asteroid-ephemeris` | JPL `sb441-n16.bsp` (optional; without it the 16 asteroids are not perturbers). The file gives only their positions: a larger file such as `sb441-n373s.bsp` adds no perturbers, the set is chosen by `physics.asteroids` (§6.2) |
| Earth orientation (UT1−UTC, polar motion) | `ASTDYN_EOP_FILE` environment variable, or the configuration key `earth_orientation.file` | IERS `finals2000A.all` |

**Earth orientation file.** Download it from
<https://datacenter.iers.org/data/9/finals2000A.all> and give its path:

```bash
export ASTDYN_EOP_FILE=/data/iers/finals2000A.all
```

or, in the file passed with `--conf`:

```yaml
earth_orientation:
  file: "/data/iers/finals2000A.all"
```

The configuration key wins over the variable. With neither, the program looks for
`~/.ioccultcalc/iers/finals2000A.all`, where `~` is `HOME` or, when `HOME` is not defined (a
normal Windows process), `USERPROFILE`. `ioccultcalc_setup.py` does not install this file. IERS
updates it regularly, with predictions for about a year ahead: keep the copy recent enough to
cover the event. Outside the dates of the file the nearest value is held, with a warning.

With `--off-line-mode`:

- any attempt to reach JPL Horizons, the Gaia archive, AstDyS or the MPC stops the program
  with exit code 3 and a message naming the service;
- a missing or unreadable `.eq1` is an error (exit code 1), never a silent fall back to a
  Horizons orbit; the same holds whenever `--eq1` is given, on line or not;
- a missing or unreadable Earth orientation file is an error (exit code 1), never a silent use
  of the built-in table;
- an asteroid without a diameter (from `--asteroid-info` or the local diameter catalogue) or
  without a `MAG` record is an error, not a default value;
- any error in one asteroid stops the run instead of skipping it.

Without `--off-line-mode` the same files can be used, and Horizons fills only what they leave
empty. When the orbit comes from `--eq1` or `--elements-dir` and the `.eq1` has a
covariance, the path uncertainty is computed from it. The diameter error goes into the
occelmnt `<Object>` record, H and G into `<Orbit>`. Without an Earth orientation file the
program then warns and uses a built-in yearly UT1−UTC table with no polar motion; a file named
by `earth_orientation.file` that cannot be read is an error in both modes.

**Star diameter.** A star file may give the apparent diameter of the star, in the column
`diameter_mas` or as a Gaia DR3 radius with the parallax (`radius_flame`, the radius Occult4 uses, or else `radius_gspphot`) (`docs/FORMATS.md` §5). The
shadow is then wider than the asteroid by the star diameter times the asteroid's distance. As in
Occult4, the `<Object>` diameter is that shadow width and the path error of `<Errors>` is
measured in it: for (516314) on 2026-12-01, a 1.0 mas star and a 5.3 km asteroid at 4.5166 AU
give 8.576 km, the value of the OWC prediction. Without the column nothing changes;
`star.diameter_source: none` ignores it (§9bis).

Exit codes: 0 done (also with no event found), 1 error in the input or the computation,
3 network access refused in off-line mode, 4 Gaia FPR required
(`diffcorr.gaia_fpr_required`) and not available (§8.3bis), 5 a
requested orbit fit failed for some asteroid (§8.1): the prediction is written
with the given orbit, and `orbit_used.fit_failure` in the JSON says why, 6 the
run ended but a download failed (JPL Horizons, the Gaia archive, AstDyS, DAMIT):
the outputs are written without those data. The lines `[rete] ERRORE` on the
standard error name each service and the reason. With both a failed fit and a
failed download the code is 5. The options `--download-observations` and
`--update-observatories`, which only download, give 1 when the download fails.

`ioccultcalc --version` prints the version and exits.

---

## 4. Configuration files

Configuration is read through the `IOCConfig` system, which accepts **YAML**
(`.yaml`, `.yml`) and **JSON** (`.json`). Both are parsed into the same internal
representation, so any setting can be written in either.

```yaml
integrator:
  type: RKF78
  step_size: 0.05
  tolerance: 1.0e-13
```

```json
{ "integrator": { "type": "RKF78", "step_size": 0.05, "tolerance": 1e-13 } }
```

> **The OrbFit-style braced format is no longer supported.** Files written as
> `integrator { type = RKF78 }` are rejected rather than silently ignored.
> Older documentation describing `.oop` files is obsolete.

Settings are addressed by dot-path — `integrator.tolerance`,
`physics.asteroids.enabled` — which is how they are named throughout this
manual.

---

## 5. Selecting objects and the time window

### 5.1 Objects

```yaml
objects:
  asteroids: "100-34244"    # inclusive numeric range
  # asteroids: "1,5,203,820987"   # explicit list
  # asteroids: "@targets.txt"     # one designation per line
```

Two further keys control where orbital elements come from:

- `objects.elements_dir` — directory of `<id>.eq1` files in AstDyS format. When
  set, elements are read from disk instead of being fetched from Horizons.
- `objects.observations_dir` — directory of `<id>.rwo` observation files, used
  by the orbit fit (§8).

`"*"` for all numbered asteroids is not implemented: it would need a defined
enumeration source.

### 5.2 Time window

`start` and `end` accept three interchangeable forms:

| form | example |
|------|---------|
| calendar date | `"2026-07-27"` |
| Modified Julian Date | `"mjd:61248.5"` |
| Julian Date | `"jd:2461248.5"` |

```yaml
time:
  start: "2026-07-27"
  end:   "2026-08-15"      # or: duration_days: 19
```

A bare number is read as JD if ≥ 2 400 000, otherwise as MJD.

### 5.3 Filters

The diameter filter is applied **before** path generation, so a body outside the
bounds costs nothing; the others act on the events found.

```yaml
filters:
  diameter_min_km: 0.0
  diameter_max_km: 5.0
  star_mag_max: 14.5
  event_duration_s_min: 0.5
  drop_mag_min: 0.2
  max_gaia_ruwe: 1.4
```

> A body whose diameter is unknown is treated as the default 100 km, so
> `diameter_max_km` excludes it too — which is appropriate for a "small bodies
> only" campaign, but worth knowing.

RUWE deserves a note: it measures how well a star's astrometry fits a
single-star model. Values above about 1.4 suggest an unresolved binary, whose
photocentre may not coincide with the occulting body's target — a real source of
negative observations.

---

## 6. The physical model

### 6.1 Ephemerides

```yaml
ephemeris:
  type: DE441                                    # or Analytical
  file: "~/.ioccultcalc/ephemerides/de440s.bsp"
  asteroid_file: "~/.ioccultcalc/ephemerides/sb441-n16.bsp"
```

Planetary positions come from a native, stateless SPK reader rather than from
CSPICE. Being stateless it carries no global buffers, so several integrators can
query the same kernel concurrently without locking — which is what makes the
parallel corridor scan possible.

Orbital elements are referred to ECLIPJ2000, which JPL, SPICE and AstDyS define
as the ICRF rotated about its x axis by the IAU 1976 obliquity, 84381.448″ —
**without** the FK5→ICRS frame bias. Horizons returns the same vector with the
x component identical to the bit in the two frames; inserting the bias moved the
heliocentric position of (3830) by 47 km and its shadow path by up to 50 km.

`Analytical` selects a built-in VSOP87 theory as a fallback when no kernel is
available. It is accurate to a few arcseconds, against sub-millimetre for DE440,
so it is suitable for screening but not for prediction.

### 6.2 Force model

```yaml
physics:
  planets: true             # all major planets
  moon: true                # the Moon as a distinct perturber
  relativity: true          # PPN correction
  sun_j2: true
  earth_j2: true
  asteroids:
    enabled: true
    use_default_17: true    # 16 massive asteroids + Pluto
    # use_30_set: true      # BC405 extended set
    # list: [1, 4, 10]      # explicit set
```

Individual planets can be switched off with `physics.mercury` … `physics.neptune`.

The perturber positions come from the asteroid SPK, whose states are
equatorial (ICRF) and are rotated into the ecliptic integration frame. Without
that rotation every perturber sat 23.4° off its place: propagated backwards,
JPL's own orbit of (3930) missed JPL by 2718 km in 1949 — worse than with no
perturbers at all. With it: 2.9 km in 2015, 34 km in 2000, 213 km in 1949.

When `physics.asteroids.list` is present and non-empty it **becomes** the
perturber set: it enables asteroid perturbations and disables the default sets.
The list you give is the list you use.

> Asteroid perturbations require `ephemeris.asteroid_file` to point at a kernel
> containing those bodies. With `enabled: true` but no file, the perturbations
> are simply not applied.

---

## 7. Numerical integrators

```yaml
integrator:
  type: RKF78
  step_size: 0.05          # initial step, days
  tolerance: 1.0e-13
```

### 7.1 Choosing one

| purpose | method |
|---------|--------|
| propagation, fitting, general use | **RKF78** |
| maximum accuracy over long arcs, close encounters | **RADAU** |
| efficiency over long arcs | **GRKN64** |
| long-term stability studies | **AAS** |
| teaching, short arcs | **RK4** |

### 7.2 Measured behaviour

Asteroid 820987 propagated backwards from MJD 61200, compared against RKF78 at
tolerance 1e-13, with planetary perturbations. Errors in AU; 1e-6 AU is 150 km,
about 0.1″ at 2 AU.

| method | 10 d | 100 d | 1000 d | 3650 d | time (3650 d) |
|--------|------|-------|--------|--------|---------------|
| RKF78  | 5.3e-14 | 2.9e-10 | 2.1e-08 | 7.9e-07 | 21.9 ms |
| GRKN64 | 1.1e-11 | 1.1e-09 | 4.2e-08 | 1.9e-07 | 19.1 ms |
| RADAU  | 7.7e-13 | 2.5e-10 | 7.5e-09 | **2.1e-08** | 177.8 ms |
| GAUSS  | 1.1e-13 | 2.8e-11 | 4.0e-10 | 3.7e-08 | 248.8 ms |
| RK4    | 1.7e-12 | 4.3e-11 | 2.8e-10 | 3.7e-08 | 308.8 ms |
| AAS    | 2.8e-11 | 1.6e-09 | 1.8e-07 | 4.7e-07 | 1125.4 ms |

Two observations worth drawing from this table.

**RADAU is the most accurate over a decade** — ten times better than RKF78 — at
eight times the cost. It is the implicit collocation method Everhart introduced
as RA15 and which OrbFit offers as `imet=3`; when accuracy matters more than
speed, it is the right choice.

**The five working methods agree with each other to about 1e-7 AU**, while
RKF78 differs from JPL Horizons by about 2e-6. When independent methods agree
among themselves ten times better than they agree with an external oracle, the
residual discrepancy is not in the integration but in the **force model**.

### 7.3 The methods

**RK4** — fixed-step fourth-order Runge-Kutta. The step must be chosen for the
most demanding part of the orbit and stays needlessly small elsewhere; on
eccentric orbits the cost becomes prohibitive, and nothing signals when accuracy
degrades. It is still the compiled-in default, which is a trap for long
propagations.

**RKF78** — embedded 7(8) Runge-Kutta-Fehlberg pair sharing thirteen stages;
their difference estimates the local error and drives the step. Best
accuracy-to-cost ratio, and the reference against which the others are validated.

**RADAU** — three-stage implicit Radau IIA, order 5, A-stable. Each step
requires solving a nonlinear system, so the per-step cost is high, but the steps
are long and the accuracy excellent.

**GRKN64** — generalised Runge-Kutta-Nyström. Nyström methods exploit the fact
that the equation of motion is second-order, saving evaluations at a given
order. Fastest over long arcs in these tests.

**GAUSS** — Gauss-Jackson multistep. Accurate but roughly ten times slower than
RKF78 here, with no compensating advantage in our use.

**AAS** — adaptive symplectic method with Hessian-based step control, developed
for this library. Symplectic integrators preserve the geometric structure of the
Hamiltonian problem, so energy error stays bounded rather than accumulating —
valuable over very long integrations. About fifty times slower than RKF78 for
comparable accuracy over a decade.

**SABA4** — **not supported.** The implementation is defective: 1.60 AU of error
over an arc of 0.1 days, where every other method gives about 1e-15. Selecting
it raises an exception rather than returning meaningless numbers.

### 7.4 On tolerance

The default is `1e-13`. Measured on (3830) Trelleborg over 565 days, against
RADAU at 1e-13:

| RKF78 tolerance | position error |
|-----------------|----------------|
| 1e-9  | 817 km |
| 1e-11 | 55 km |
| 1e-12 | 1.5 km |
| 1e-13 | 0.07 km |

The 55 km of the old default landed directly on the shadow path, and were as
large as the 1-sigma cross-track uncertainty. A full 15-month campaign costs 27%
more at 1e-13 (386 s against 305 s). The earlier warning that 1e-12 made the
step collapse predates the fix of the integrator deadlock and no longer holds.

---

## 8. Observations and orbit fitting

By default `ioccultcalc` predicts from the orbital elements it is given. It can
instead **refine each orbit on its own astrometric observations** first, and
derive the prediction uncertainty from that fit.

```yaml
objects:
  observations_dir: "~/campaigns/obs"

diffcorr:
  enabled: true
  obs_years: 0              # 0 = all observations
  compute_covariance: true
```

For each body the engine looks for `<observations_dir>/<id>.rwo`. If found, the
orbit is refined by weighted least squares; **the fitted orbit replaces the
starting one only if the fit converges.** A failed fit leaves the original orbit
untouched and says so, so a bad fit can never silently degrade a good orbit.

### 8.0 The fit profile: `italoccult` (default) and `legacy`

Every choice of the fit — where the Gaia astrometry comes from, the weights,
the catalogue debiasing, the covariance, the rejection of outliers — is a
key of its own (§8.3–8.4 and Appendix A). `fit.profile` sets all of them at
once; a single key, when given, overrides the profile.

```yaml
fit:
  profile: italoccult     # default; legacy = the fit of release 4.2.1
diffcorr:
  enabled: true
  covariance: formal      # one choice changed, the rest from the profile
```

| choice | key | `italoccult` (default) | `legacy` |
|---|---|---|---|
| Gaia FPR astrometry | `diffcorr.gaia_fpr` | `archive`: beside the `.rwo`, else cache, else downloaded (§8.3bis) | `companion`: only beside the `.rwo` |
| night weights | `diffcorr.night_weighting` | `jpl` | `veres` |
| station floor | `diffcorr.station_floor` | `true` | `true` (no effect with `veres`) |
| smallest factor of the station weights | `diffcorr.station_weight_min` | `1` (they only widen the sigmas, §8.3ter) | `0.5` |
| catalogue debiasing | `diffcorr.catalog_debiasing` | `eggl2020` | `fcct14` |
| covariance | `diffcorr.covariance` | `jackknife`, never below the formal one (formal under `jackknife_min_groups` = 10 groups) | `formal` |
| outlier rejection | `diffcorr.outlier_rejection` | `carpino` | `ramp` |
| Gaia out of the Carpino rejection | `diffcorr.carpino_keeps_gaia` | `true` | — |
| Sun's deflection of the Gaia positions | `diffcorr.gaia_light_deflection` | `true` (§8.3bis) | `false` |
| light deflection of the star (§9bis) | `star.light_deflection` | `occult` | `star` (4.3.1) |
| group weights | `diffcorr.group_weighting` | `off` | `off` |
| integrator of the fit | `diffcorr.fit_rkf78` | `true`: RKF78 at `integrator.tolerance`, as the predictions (§8.3octies) | `false`: `integrator.type` (RK4, fixed step 0.1 day) |

On the command line `--fit-profile italoccult|legacy` and one option per key
(`--gaia-fpr`, `--night-weighting`, `--station-floor on|off`,
`--station-weight-min`,
`--catalog-debiasing`, `--fit-covariance`, `--jackknife-min-groups`,
`--outlier-rejection`, `--carpino-keeps-gaia on|off`,
`--gaia-light-deflection on|off`, `--gaia-photocentre on|off`,
`--group-weighting`,
`--gaia-fpr-cache`) do the same; as for every option, a key set in the
configuration file wins over the command line.

**Why these defaults.** The profile was chosen on the observed geocentric
conjunctions of 20 occultations of 2026 in Occult4's archive
(`Asteroid~Observations.xml`), each orbit fitted on the observations up to the
day before the event:

- Gaia FPR is what matters most. On the same 8 events, with JPL night weights
  and the floor, the median cross-track error went from 19.1 km without Gaia
  to 1.0 km with it, the along-track one from 36.5 to 8.1 km.
- With Gaia, the treatments differ little in the centre of the track: median
  |cross-track| 1.5–1.7 km, |along-track| 6.4–6.9 km over the 20 events.
- Only the jackknife covariance describes the errors: 80% of the events within
  1σ across the track and 70% along it (95% and 95% within 2σ), against 20–35%
  along the track with the formal covariance.
- On (316) Goberta the Carpino rejection set aside about 430 Gaia observations
  (χ² over 8 with sigmas of a few mas) and the track moved 53 km off the
  chords: hence `carpino_keeps_gaia`.

`legacy` gives the results of release 4.2.1 bit for bit (checked on (9091)
and (420248) against the 4.2.1 build). The corrections of the weights that came
after 4.2.1 (§8.3, §8.3ter) are off in it, and each can be switched on with its
own key.

### 8.1 What the fit does

When a requested fit fails — observations missing or unreadable (a Gaia file
cut short, say), or no convergence — the given orbit is kept and the prediction
goes on with it; the log says so (`[fit] N: errore (...), orbita AstDyS
mantenuta`), each event of that asteroid carries `orbit_used` with `fitted:
false` and the reason in the JSON, and the program exits with code 5 once the
outputs are written (until 4.3.1 only in off-line mode).

Each iteration computes residuals between observed and predicted positions,
builds the design matrix from the state-transition matrix, solves the normal
equations, and applies the correction through a line search that only accepts
steps which reduce the RMS.

The computed position is **astrometric**, because the observations are reduced
against catalogue stars that share the observer's aberration and (almost all of)
the solar light deflection. The model therefore includes the light-time delay —
with the barycentric motion of the Sun during the flight of the light — and the
topocentric parallax, but neither annual aberration nor a full deflection of the
asteroid. Against JPL Horizons (3830, three dates in 2027, elements and
astrometric positions from Horizons) it agrees to 0.1 mas; applying the full
deflection, as it did before, cost up to 12 mas. For this reason
`diffcorr.aberration` and `diffcorr.light_deflection` do not act on the fit.

Observation times are converted with the TAI−UTC of their own date — leap
seconds from 1972, the 1961–1971 rate offsets, and before 1961 the time is taken
as UT and converted with ΔT. A fixed 37 s, as before, put 1–2 s on Gaia's 2014–2016
transits and 30–40 s on 1950s plates, 0.3–0.6″ on a main-belt asteroid: enough
to tilt the mean motion of a 77-year fit.

The observations are read with the FCCT14 catalogue debiasing that AstDyS
publishes in the `.rwo` (§12.2) already subtracted, and satellite observations
(TESS, WISE, … — the `S`/`s` line pairs) are reduced from the position of the
spacecraft given in the file. On (3830) this brings 2521 more observations into
the fit, and our residuals agree with those of AstDyS to 0.014″ in RA and 0.005″
in Dec over 6057 observations since 2015.

A fit that stops because the line search finds no better step has reached a
minimum and is reported as **converged** — this is the normal outcome when the
starting orbit is already good.

### 8.2 Choosing the arc

`obs_years` restricts the fit to observations from the last N years relative to
the element epoch. Shorter arcs fit faster but constrain the orbit less:
accuracy depends on the temporal baseline, not on the number of points alone.

Measured on 820987, whose observations span 16 years:

| arc | observations | RMS |
|-----|--------------|-----|
| all | 90 | 0.26″ |
| 3 years | 19 | 0.32″ |
| 1 year | 3 | *refused* |

The fit is refused below six observations: six orbital elements cannot be
determined with fewer constraints than unknowns.

### 8.3 Weights of same-night batches

Observations taken by one observatory in one night share their systematic
errors, so N of them do not carry N independent pieces of information. With
`diffcorr.batch_deweighting` (on by default) the sigma of each of the N > 4
observations of such a batch is multiplied by √(N/4), the scheme of Vereš et al.
(2017) used by JPL and the MPC.

On (3830) it decides the result. 2425 TESS positions in 20 nights of March 2021,
up to 144 a night at σ = 0.6″, outweighed every ground observation together:
the orbit fitted on them, like AstDyS's own, ran 180–265 km on the shadow plane
away from JPL's. With the batches deweighted the gap falls to 68–85 km on all
7177 observations; it is 45–68 km if TESS is dropped altogether.

**Night models.** The sigmas of an AstDyS `.rwo` already contain AstDyS's own
night factor: each is the station's sigma times √N, N being the `.rwo`
observations of that station on the same UTC date (on `pompeja_203.rwo` and
`820987.rwo` this holds for 4740 of 4786 observations; T05, 0.6″, is written
1.039″ with 3 observations a night and 1.200″ with 4). The √(N/4) above then
counts those nights twice, while the newer MPC observations are counted once.
`diffcorr.night_weighting` chooses the model:

| value | sigmas it starts from | night factor |
|---|---|---|
| `veres` (profile `legacy`) | as read, `.rwo` night factor included | √(N/4) for N > 4, UTC day |
| `jpl` (default) | `.rwo` divided by √N | √(N/4) for N > 4, local night (JPL, Vereš 2017) |
| `astdys` | `.rwo` divided by √N | √N, UTC day: every night worth one observation |
| `correlated` | `.rwo` divided by √N | √(1 + (N − 1) ρ), local night |

A local night runs from noon to noon in the observatory's solar time, so an
evening in Europe and the morning after are one night. In `correlated`, ρ is
the correlation of the residuals of one night of the station and year, measured
by the station weight table (§8.5); without a table, or with fewer than 50
same-night pairs, ρ = 0.25: a night is then worth at most four observations, the
limit of the √(N/4) rule.

In `jpl`, `astdys` and `correlated` no sigma goes below the scatter of the
residuals of its station for the starting orbit (per year with at least 20
residuals, otherwise all years together). Without this floor, once AstDyS's
night factor is removed the TESS points (C57) keep about 0.55″ against a real
scatter of 1–3″: on (89776) and (33272) the 3-sigma rejection then dropped
120–150 of them and moved the orbit by 80–120 km. With `veres` the scatter is
not computed and the results do not change. `diffcorr.station_floor: false`
turns the floor off (default `true`).

`jpl` is the default of the `italoccult` profile (§8.0); `veres` is the
model of the `legacy` profile.

### 8.3ter Weights per observatory

With `diffcorr.station_weights` (on by default) the fit runs twice: after the
first pass the sigmas of each observatory with at least 20 observations are
scaled so that its normalised residuals have unit spread — a robust variance
component, median(z²)/0.455, clipped to [1, 10]. This is what a station table
such as Vereš et al. (2017) encodes, measured on the object's own data. Gaia
observations keep their own covariance.

The factor never goes below 1: the residuals can only widen a station's sigmas.
Up to 4.2.1 the floor was 0.5. Most stations of a `.rwo` fit better than their
a priori sigmas, so they were halved and the ellipse came out about half as
wide as AstDyS's on the same observations. On Hristo Pavlov's OWC events only
54% of the tracks fell within 1σ of JPL's; with the floor at 1, 75% did (24
events with newer MPC observations).
The minimum is the key `diffcorr.station_weight_min` (`--station-weight-min`):
1 by default, 0.5 in the `legacy` profile, which gives the results of 4.2.1.

On (316) Goberta it moves the orbit 2 mas towards JPL's (16 → 14 mas at the
July 2026 event); on (3930) it changes nothing measurable. The rest of the
Goberta difference is the catalogue debiasing: AstDyS supplies FCCT14, JPL uses
Eggl et al. (2020).

### 8.3quater Weights per group

`diffcorr.group_weighting` adds one more pass after the fit, with weights
measured on its residuals (Vavilov et al. 2026: one pass, no iteration). The
groups are a station and a year; for TESS (C57) a sector, that is a run of
observations without a pause longer than 5 days. A group with fewer than 30
accepted residuals joins its station's other years, and keeps its sigmas if it
is still short.

| value | what the second pass changes |
|---|---|
| `off` (default) | nothing: no second pass |
| `k` | each sigma of the first fit times K of its group, when K > 1 |
| `k_block` | the station sigmas (floor of §8.3, no night factor) times K, plus an error b shared by the observations of one night (TESS: one sector) |
| `k_block_bias` | as `k_block`; a TESS sector whose mean residual is more than 3 standard errors from zero gets an RA and a Dec bias fitted with the orbit, in place of b |

K² is the mean of the squared normalised residuals of the group, less the
shared part, over 1 − m/n, with the m = 6 elements spread over all n equations.
K only raises a sigma: with the night models only 62% of the OWC tracks fell
within 1σ of JPL's, so the sigmas were too tight, not too wide. b² is the mean
of the products rᵢrⱼ of the residuals of different observations of the same
night, over all the nights of the group, set to zero when negative. Inside a
night the covariance is σ²I + b²11ᵀ, so the night mean is worth N b² + σ²/N
(Desmars et al. 2015) and never less than b²; the normal equations take it
exactly, one rank-one update per night (Sherman–Morrison).

The bias is there because the TESS residuals of some sectors are offset as a
whole: on (519), 0.25–0.30″ along and across the motion in both sectors, more
than 30 standard errors, and not a common clock error (the time shift that
would explain the along-track part is −30 s on (519) and between −18 and +13 s
on the other asteroids). The covariance of the elements includes the
uncertainty of the fitted biases. Each bias has a zero-mean prior of
0.2″: without it, on (89776) the two sector biases took +0.5″ and moved the
track from 8 to 33 km from JPL's, absorbing an error of the orbit rather than
of TESS.

The second pass rejects as Carpino et al. (2003): an observation with χ² over
8 is set aside, one set aside comes back under 7. The first fit stays when the
second does not converge. The log lists K and b of each group (`[gruppi]`
lines) and each fitted bias with its sigma.

### 8.3quinquies Jackknife covariance

With `diffcorr.covariance: jackknife` the covariance of the fit, and with it
every sigma of the track, comes from the spread of the solutions obtained by
leaving out one group of observations at a time: a station in one year (its
other years together when a year has fewer than 30 observations), a TESS
sector. Each solution uses the normal equations of the other groups around
the converged orbit, so no refit is needed. The formal covariance
(A^T W A)^-1 assumes independent errors with the stated sigmas; errors
shared by a station or a sector make it too small, and the jackknife
measures how much the orbit really depends on any one source. With fewer
than 10 groups the spread cannot fill the six dimensions of the state and
the covariance stays the formal one; `diffcorr.jackknife_min_groups` changes
that threshold (default 10). `jackknife` is the default (§8.0); `formal`
keeps the inverse of the normal matrix.

The jackknife is never below the formal covariance, in any direction of the
state. With 10-25 groups the spread of the solutions can be small by chance,
and the formal covariance is what the stated sigmas alone allow. **Behaviour
change:** up to 4.5.0 there was no such floor. The orbit and the track do not
change; the ellipse can only grow.

`cr2` uses the same groups in another way (Bell and McCaffrey 2002). The
residuals of each group are scaled by the weight of the group in the fit and
summed, without leaving any group out, and the result is never below the
formal covariance in any direction. It avoids what the jackknife does when
one group, usually Gaia, fixes the orbit almost alone: an ellipse far too
large. It changes the ellipse only, not the orbit.

It is an option, not the default. On 141 observed occultations (75 of
them of Trojans; fits on the observations of before the event), the errors within 1 and 2 sigma, along the track, were:

| | `jackknife` | without floor (4.5.0) | `cr2` | `formal` |
|---|---|---|---|---|
| with Gaia FPR | 74 / 92% | 72 / 91% | 61 / 85% | 47 / 73% |
| without | 68 / 94% | 62 / 90% | 67 / 92% | 57 / 84% |

(68 / 95% expected). With Gaia `cr2` and `formal` give ellipses that are too
small.

### 8.3sexies TESS sector bias

`diffcorr.tess_sector_bias` names a CSV table (sector, start and end MJD
UTC, bias RA·cos Dec and Dec in arcsec, ...) whose bias is subtracted from
every TESS (C57) observation of that sector before the fit. The biases are
the mean O-C, against AstDyS orbits, of the asteroids observed in the
sector: some sectors share 0.15-0.35", mostly in declination. Only the bias
common to the sector is removed; each asteroid has a larger one of its own,
which the weights (§8.3quater) and the jackknife covariance (§8.3quinquies)
deal with. Empty (default): no correction.

### 8.3septies Observations treated as JPL does

Three keys bring the treatment of the observations close to JPL's; each
can be used alone.

`diffcorr.catalog_debiasing` is `eggl2020` (default), `fcct14` (profile
`legacy`), `none` (the FCCT14 bias of the `.rwo` added back) or the path of
a `bias.dat`. `eggl2020` reads `~/.ioccultcalc/debias/bias.dat`, installed by
`ioccultcalc_setup.py --debias` (or `tools/scarica_debias_jpl.py`); when it
is missing the fit keeps FCCT14 and says so. The table is that of Eggl et al.
(2020, Icarus 339), from `ssd.jpl.nasa.gov/ftp/ssd/debias/debias_2018.tgz`:
offsets and proper motions of 26 star catalogues from Gaia DR2 on a
HEALPix grid (NSIDE 64, RING ordering). The FCCT14 debiasing of the .rwo
(§8.3) is added back and this one subtracted, by the catalogue letter of
each observation; catalogues not in the table (Gaia) stay as they are.

`diffcorr.station_sigmas: veres2017` gives every observation JPL's a
priori sigma (Veres et al. 2017, Icarus 296, Tables 2-5): station values
for the main surveys and follow-up observers, 1.0" for the other CCD
observations with a star catalogue and 1.5" without, the technique values
for photographic, satellite (TESS: 1.5"), occultation and other
observations. It replaces the .rwo sigmas and the station floors; the
night factor of the night model stays. `astdys` (default) keeps the .rwo
sigmas.

`diffcorr.outlier_rejection: carpino` (default) rejects as Carpino et al.
(2003), with a recovery threshold below the rejection one, instead of the
ramp of §8.4 (`ramp`, profile `legacy`). The group weighting (§8.3quater)
always uses it. With `diffcorr.carpino_keeps_gaia: true` (default) it never
sets aside a Gaia FPR observation (code 258): their sigmas of a few mas put
their χ² over the threshold as soon as the rest of the orbit is a few mas
off, and on (316) Goberta it set aside about 430 of them.

### 8.3bis Gaia astrometry

Gaia's asteroid astrometry (Focused Product Release, table
`gaiafpr.sso_observation`) is distributed neither by the MPC nor by AstDyS, but
JPL uses it. With `diffcorr.gaia_fpr: archive` (default) the fit of a numbered
asteroid takes it from `<observations_dir>/<id>_gaia_fpr.csv` when that file
exists, else from the cache `~/.ioccultcalc/gaia_fpr/<id>_gaia_fpr.csv`
(`diffcorr.gaia_fpr_cache`), and downloads it there from the Gaia archive the
first time. The FPR is a closed release: a cached file is never downloaded
again, and an asteroid without FPR observations is cached as an empty table.
In off-line mode, with nothing in the cache, the fit goes on without Gaia and
says so on the standard output. When the archive cannot be reached or refuses
the query the fit goes on too, but the program ends with exit code 6. In both
cases each event of that asteroid carries
`"warnings": ["gaia_fpr_missing"]` in the JSON (the XML is unchanged). With
`diffcorr.gaia_fpr_required: true` the program stops instead, with exit
code 4. `companion` (profile `legacy`) reads only the file beside the `.rwo`,
`off` never uses Gaia. Gaia records already in the `.rwo` or `.mpc` at the
epoch of an FPR one are replaced by it. When Gaia observations are used the
orbit is no longer AstDyS's and its source becomes `ITALOccult` (§8.5).

The file can also be downloaded by hand:

```bash
python3 tools/scarica_gaia_sso.py 3930 ~/campaigns/obs   # -> 3930_gaia_fpr.csv
```

The reading is the same either way. Each record
is reduced from Gaia's own position, with its full (α*, δ) covariance: a transit
measures to ~2 mas along the scan and ~500 mas across it, a correlation of
−0.99999 that independent sigmas would throw away. The systematic error, common
to the ~8 CCD observations of a transit, is counted once per transit.

`diffcorr.gaia_light_deflection` (true by default, false in `legacy`) bends the
computed Gaia positions by the Sun, for the asteroid at its finite distance
(ERFA's `eraLd`). Gaia publishes the positions of asteroids corrected for
aberration but not for light deflection; positions from the ground, measured
against stars that are bent too, are left as they are. It is ~4 mas on each
Gaia position. Releases 4.3.0 to 4.4.0, the first ones with Gaia FPR in the
default fit, did not apply it. Measured on occultations observed by Occult4,
each fitted on the observations up to the day before (median / 90th percentile,
km):

| Events | Cross-track, 4.4.0 | Cross-track, 4.4.1 | Along-track, 4.4.0 | Along-track, 4.4.1 |
|---|---|---|---|---|
| 75 of Jupiter Trojans, since 2020 | 55.1 / 189.9 | 9.4 / 29.0 | 144.9 / 325.9 | 18.7 / 76.7 |
| 41 of 2026 (the bench of §8.3septies) | 2.4 / 7.9 | 2.8 / 6.4 | 9.8 / 29.2 | 10.1 / 21.0 |

In the main belt (64 events) the change is not significant (Wilcoxon p = 0.74
across the path, 0.75 along it).

`diffcorr.gaia_photocentre` (true by default from 4.4.2, false in `legacy`)
computes the Gaia positions at the centre of light instead of the centre of the
asteroid: towards the subsolar point, projected on the sky, by
2/3 · radius · sin(phase/2). The factor 2/3 is that of a Lommel-Seeliger sphere
at small phase angles (a Lambert sphere has 3/4); it is not fitted. It was
turned on after a confirmation with criteria written before any fit, on 80
main-belt asteroids never used before (occultations of 2025-2026, one each;
median / 90th percentile of the error, km):

| Events | Direction | 4.4.1 | With the photocentre | Better / worse by > 0.5 km | Wilcoxon p |
|---|---|---|---|---|---|
| all 80 | across (primary test) | 2.5 / 9.6 | 1.8 / 7.3 | 32 / 9 | 0.0001 |
| all 80 | along | 5.2 / 18.1 | 3.3 / 14.3 | 45 / 15 | 0.0001 |
| 30 above 60 km | across | 5.1 / 14.5 | 4.1 / 12.9 | 20 / 7 | 0.03 |
| 25 of 20-60 km | across | 2.1 / 5.6 | 1.4 / 5.6 | 10 / 2 | 0.01 |
| 25 below 20 km | across | 1.4 / 2.9 | 1.1 / 3.3 | 2 / 0 | 0.11 |

On 76 events of Jupiter Trojans the median cross-track error goes from 9.4 to
6.7 km (p = 0.009). The deflection alone, as in 4.4.1, does not help the main
belt: on the same 80 events the cross-track error of 4.4.0 is 2.2 / 7.6 km, and
above 60 km 4.4.1 is better in 10 events and worse in 20 (p = 0.26). The two
effects partly cancel, so correcting one alone uncovers the other.

The diameter is, first found: that of `--asteroid-info`; the measured one of
`~/.ioccultcalc/database/allnum.db` (JPL SBDB, installed by
`tools/ioccultcalc_setup.py --diameters`, also in `--essential`). The rule is the same in the search, in
`--publish-orbits`, in the pipeline API, in `AstDynEngine` and in the app. With
neither, nothing is shifted, the log warns and the JSON has
`orbit_used.gaia_diameter_missing`. A diameter estimated from H is never used:
compared with the measured ones it is off by 30-45% (median). Of the 156 792
asteroids with Gaia FPR 51% have a measured diameter, but 98% of those
with H between 9 and 12; the others are mostly below 10 km, where the shift
moves the path by 0.1 km (median) against a 1-sigma of 3 km. An error of 10% on the
diameter changes the path by 10% of the shift: 0.2 km (median) above 60 km. The
confirmation used the diameters of Occult4; those of SBDB are within 13% of
them for 90% of the 77 asteroids that have both, and scaling the shift to them
gives 1.9 / 7.4 km across.

`diffcorr.gaia_fpr_size_factor` (0, off, by default) adds in quadrature to
each FPR sigma that fraction of the apparent diameter of the asteroid at the
epoch (diameter as above): Gaia measures the photocentre, whose
offset from the centre of figure — shape, albedo, phase — grows with the
apparent size and is not in the FPR uncertainties. It is there for
measurements on large asteroids, such as the Jupiter Trojans.

On (3930) Vasilev the fitted orbit with the 472 FPR observations agrees with
JPL#64 to ≤ 9 km on the shadow plane over 2026–2027; without them it is 37 km
away, and the published AstDyS orbit 55 km.

### 8.3octies Yarkovsky parameters in the fit

`diffcorr.nongrav_fit` (`none` by default) adds non-gravitational parameters
to the six elements of the fit: `a2` the transverse A2 (Yarkovsky), `a1a2`
also the radial A1, `a1a2a3` also the normal A3. The model is the one of
JPL and OrbFit, an acceleration A_k·(1 AU/r)² along the radial, transverse and
normal directions. The partials of the residuals with respect to A_k are
central finite differences, the A_k are solved for with the elements, and the
covariance becomes 7×7 to 9×9.

An orbit file that already carries A2 (the OrbFit records `LSP` and `NGR`, as
in the NEOCC files of the near-Earth asteroids) is propagated with it, fitted
or not. The fitted values are printed (`[fit] 99942: A2 = … au/d^2`) and, with
`--publish-orbits` (§8.5), written to the `.eq1` in the same records, with the
whole covariance in its `COV` lines (28 values for A2).

> Readers that expect exactly 21 `COV` values, the 4.3.1 one included, refuse
> such a file. Without `diffcorr.nongrav_fit` the published files are the usual
> 6×6 ones (`LSP 0 0 6`), which every version reads.

Measured on the NEOCC observations (`.rwo` version 3, read as such), starting
from the NEOCC orbit with A2 set to zero:

| asteroid | observations | fitted A2 (10⁻¹⁴ au/d²) | reference |
|---|---|---|---|
| (99942) Apophis | 9527 | −2.88 ± 0.21 | JPL −2.90 ± 0.02, NEOCC −2.90 |
| (101955) Bennu | 603 | −2.81 ± 0.49 | NEOCC −4.60 ± 0.02 (with radar and OSIRIS-REx) |
| (1620) Geographos | 10913 | −0.32 ± 0.05 | JPL −0.37 ± 0.02 |
| (3200) Phaethon | 9614 | −0.62 ± 0.06 | JPL −0.63 ± 0.01 |

Phaethon, at 0.14 AU from the Sun at perihelion, is why the fit integrates
with RKF78 (`diffcorr.fit_rkf78`, profile `italoccult`): the RK4 with a fixed
step of 0.1 day of release 4.3.1 puts it 4″ off its observations, and the fit
then returns A2 = +18.6, which only stands for the integration error. On
main-belt asteroids the two integrators differ by at most 1.8 mas over a
century of observations, 0.04 mas since 2025; on Apophis, Geographos and
Bennu by 9 to 75 mas.

### 8.3nonies Occultations as astrometry

`diffcorr.occultations` names Occult4's `Asteroid~Observations.xml`. Each
occultation of the asteroid with a fitted shape becomes one geocentric
observation (code `244`) at its reference time: the position of the star of
the event (ICRS at the date, with proper motion and parallax) plus the offsets
of the asteroid's centre fitted by Occult4. Its sigma is the uncertainty of
those offsets and of the star in quadrature, at least 1 mas, and no weighting
of stations or nights changes it. Events without astrometry (quality 5 and 6,
no chord, primary not seen) are skipped. `diffcorr.occultations_before_mjd`
keeps only the earlier ones. Off by default; when occultations are used the
orbit becomes an ITALOccult one.

`diffcorr.occultations_sigmas` chooses the uncertainty: `radec` (default),
the `UncertRA` and `UncertDec` above, uncorrelated; `path`, the ellipse of
`<MainAtConjunction>` along and across the path, plus the star's, as a full
covariance. With one chord the ellipse is typically four times longer across
the path than along it, and `radec` gives the same sigma to both axes.
`diffcorr.occultations_replace_catalog` (default false) takes out of the
`.rwo` and `.mpc` the records of the same events (codes `275` and `244`,
within 10 minutes), which otherwise count twice. The log lists the O − C and
the chi-square of each occultation for the fitted orbit.

Measured on the 23 events of the Occult4 bench that had earlier occultations
of the same asteroid (172 in all), fitting the observations up to the day
before with and without them, against the conjunction Occult4 observed: the
median cross-track offset goes from 20.4 to 16.2 km, the along-track one from
18.4 to 14.2 km; the cross-track offset is smaller on 16 events, larger on 1
((954) Li, 3.5 km instead of 2.2) and unchanged on 6, whose earlier
occultations carry no astrometry. Along the track (247) Eukrate and (5368)
get worse, by 15 and 18 km.

### 8.4 Outlier rejection

With `diffcorr.outlier_rejection: ramp` (profile `legacy`; the default is
Carpino's rejection, §8.3septies) observations whose residuals exceed a
threshold are rejected. The threshold tightens progressively from
`outlier_max_sigma` to `outlier_min_sigma` over `outlier_ramp_steps`
iterations.

On asteroid 433 Eros, with 16 324 observations going back to 1893, this removes
around 700 aberrant measurements regardless of the arc used — and the RMS
improves as the arc lengthens, which is the expected behaviour of an orbit
determination:

| arc | used | rejected | RMS |
|-----|------|----------|-----|
| 1 year | 2899 | 679 | 0.855″ |
| 3 years | 4047 | 695 | 0.776″ |
| 10 years | 6155 | 708 | 0.634″ |

### 8.5 Covariance and the error ellipse

With `compute_covariance: true` the covariance from the fit — the jackknife one
by default (§8.3quinquies), the formal `(AᵀWA)⁻¹` with `diffcorr.covariance:
formal` — **replaces** the covariance imported from the AstDyS elements. Orbit and
uncertainty then both come from the same solution.

The two stay coupled: a converged fit contributes both, a failed fit neither.
Using a fitted orbit with an imported covariance would describe an uncertainty
that does not belong to the orbit actually used.

For the 27 July 2026 event of 820987:

| | semi-major | semi-minor | PA | cross-track |
|---|-----------|------------|-----|-------------|
| AstDyS covariance | 0.117721″ | 0.064415″ | 71.3895 | 131.80 km |
| from our fit | 0.107151″ | 0.063296″ | 71.3871 | 120.40 km |

The orientations coincide and the axes agree to 9% and 2% — the kind of
agreement expected between two independent determinations of the same quantity.

> A formal covariance assumes the observation weights are correct. If the RMS of
> the fit greatly exceeds the quoted sigmas, the resulting ellipse will be
> optimistic. Compare the two before trusting it on an unfamiliar object.

### 8.6 Observatory positions

Topocentric parallax matters: about 4″ at 2.2 AU, far more for near-Earth
objects. It requires the MPC observatory catalogue (§2).

The site is built directly from the catalogue's parallax constants
(ρ cos φ′, ρ sin φ′ are already geocentric) and rotated to the GCRF with the full
IAU 2006/2000 chain, precession-nutation included. Treating φ′ as a geodetic
latitude applied the Earth's flattening twice — ~18 km of site at ±30°, ~15 mas
on a main-belt asteroid with the sign of the hemisphere.

Some codes carry no catalogue coordinates. Spacecraft (`C51` WISE, `C57` TESS,
`250` HST …) give their geocentric position in the second line of the record and
are reduced from it. Roving observers such as `270` (Unistellar Network) still
fall back to the geocentre. On 433 Eros they account for 832 of 16 324 observations.

### 8.5 Newer observations: the ITALOccult orbit

When AstDyS is behind, its orbit can be refined with the observations that the
MPC has published in the meantime:

```bash
ioccultcalc --asteroid 9091 --download-observations ~/campaigns/obs \
            --observations-since 2026-01-21     # -> ~/campaigns/obs/9091.mpc
```

With `9091.rwo` and `9091.mpc` in `observations_dir`, the fit starts from the
AstDyS orbit and uses the whole `.rwo`, with its weights and debiasing, plus the
MPC observations made **after the last one of the `.rwo`**; earlier ones are
ignored, so the whole MPC file can be downloaded without counting anything twice.
The refined orbit is called **ITALOccult**: this is the source written in the
occelmnt `<Elements>` record and in the JSON `source`. Every other orbit keeps the
label `AstDyn`, also a fit on the `.rwo` alone.

The downloads need the network and are a separate run; with `--off-line-mode` they
are refused (exit code 3). The fit itself works off line.

Limits:

- the new observations enter with σ = 0.5″, then corrected by §8.3 and §8.3ter, and
  without catalogue debiasing (almost all are reduced with Gaia DR2/DR3, which
  needs none);
- with `fit_use_rwo_selection` the outlier rejection is off, for the new
  observations too, which have no AstDyS selection flag;
- an observation made before the last one of the `.rwo` but published later is not
  added.

**Reported uncertainties.** The download also asks for the ADES fields and
writes, next to `9091.mpc`, `9091.rms`: one line per observation whose observer
reported both rmsRA and rmsDec — MJD UTC, station, rmsRA (of α·cos δ), rmsDec, in
arcseconds. With `diffcorr.reported_uncertainties: true` the fit gives each newer
MPC observation its reported sigmas (same station, nearest time within 2·10⁻⁵ day),
raised to at least 0.2″; the others keep 0.5″. It is off by default because on the
OWC events it did not bring the tracks closer to JPL's:

| 24 events with newer observations | median track − JPL | 90% | within 1σ / 2σ |
|---|---|---|---|
| σ = 0.5″ (default) | 25.2 km | 47.6 km | 75 / 96 % |
| reported σ | 31.8 km | 60.6 km | 42 / 83 % |
| reported σ, at least 0.2″ | 32.6 km | 62.3 km | 50 / 92 % |

On the five events where AstDyS is farthest from JPL (Hristo Pavlov's list) the
reported sigmas did help: median 48 km with 0.5″, 34 km with the 0.2″ floor,
17 km without it. 95% of the newer observations of those 29 objects had a report.

**Station weight table.** A table of the astrometric sigma of each observatory and
year, measured on the residuals of many well-determined orbits, can replace the
0.5″. `astdyn_weight_table` builds it and keeps it up to date:

```bash
astdyn_weight_table --table weights.txt --elements-dir eq1 --observations-dir obs \
    --since 2020-01-01 --conf fit.json --obscodes ObsCodes.txt 97499 174018 ...
```

For every id it reads `eq1/<id>.eq1` and `obs/<id>.mpc` and adds the residuals of
the observations for that orbit, computed as the fit computes them, to the sums of
their station and year; residuals above 3″ are left out. The file keeps the sums and,
for every object, the time of the last observation counted: running it again after
new downloads adds only the newer observations, so the table grows with the data.
A station-year with fewer than 20 residuals uses the station's all-years value, a
station with fewer than 20 in all keeps 0.5″. With
`diffcorr.station_weight_table: weights.txt` the fit gives each newer MPC observation
the sigmas of its station and year. The library API is
`observations::StationWeightTable` and `pipeline::add_to_weight_table`.

The table also keeps, per station and year, the products of the residuals of
the same local night, from which `StationWeightTable::correlations` gives ρ for
`diffcorr.night_weighting: correlated`. Tables written before this have no such
sums: rebuild them from scratch to measure ρ (adding the same files again adds
only newer observations).

The fit uses the table's RMS times `diffcorr.station_weight_table_factor`
(default 3). The residuals of one night share errors (catalogue zone, timing,
reduction) that the RMS of single residuals does not show: a table from 300 numbered
asteroids (95 313 residuals since 2020, 35 stations with at least 20) gives 0.10″ for
Pan-STARRS (F51, F52) and 0.25″ for Catalina (G96), and the residuals of observations
the orbit was not fitted to are only 10–15% larger. On 24 OWC events, track distance
from JPL's (median) and share within 1σ:

| Sigmas of the newer observations | Median | Within 1σ |
|---|---|---|
| 0.5″ (default) | 25.2 km | 75% |
| table × 1 | 34.7 km | 42% |
| table × 2 | 29.4 km | 62% |
| table × 3 | 21.4 km | 79% |

On the 5 events where the AstDyS orbit is farthest from JPL's (median 239 km) the
table × 3 gives 65 km, the 0.5″ default 48 km. The table stays off by default until it
is measured on all the OWC events.

#### Publishing the ITALOccult orbits

`--publish-orbits <dir>` fits each `--asteroid` (list or range) to its
observations, with the same keys as a prediction (`diffcorr.*`,
`objects.observations_dir`, `fit.profile`), writes `<dir>/<id>.eq1` and adds a
line to `<dir>/<id>.changelog`; it searches for no event.

```bash
ioccultcalc --conf fit.json --asteroid 9091,3451 --publish-orbits ~/orbits
```

The `.eq1` is the OEF2.0 file of AstDyS (`EQU`, `MJD`, `MAG`, 21 `COV`
values: the covariance of the equinoctial elements), with two comment lines:

```
! ITALOccult orbit, fitted 2026-12-20T06:45Z (fit.profile italoccult)
! observations 3886, rejected 63, RMS 0.331 arcsec, Gaia FPR yes
```

`--eq1` reads it back as any AstDyS file, and the outputs name its source
`ITALOccult`. Written and read back, it gives the prediction of the orbit in
memory: for (9091) on 2026-12-25 the track moves by 1 cm and the time by less
than 0.01 s, the error ellipse is the same to 10 digits.

Each line of the changelog gives the date, the profile and the fit, then how far
the new orbit is from the one the folder held before, at the new epoch: position
(km and in units of the new 1σ), velocity, semimajor axis and mean longitude:

```
2026-12-20T06:52Z  italoccult  observations 3886, rejected 63, RMS 0.331 arcsec, Gaia FPR yes  change 0.0 km, 0.00 mm/s (0.0 sigma); a +0.000 km, lambda +0.00 mas
```

An asteroid whose fit fails gets no file (the previous one stays); the
program goes on with the others and exits with code 5.

---

## 8bis. Binary asteroids and their satellites

`ioccultcalc` can predict occultations by the satellites of binary asteroids,
producing a separate shadow track for each body of the system.

Two ways of describing a satellite are supported, and they differ in what data
they need.

### From an SPK kernel

If a kernel with the satellite's ephemeris exists, it is the better source: it
carries positions that already include the measured perturbations.

```yaml
bsp: "~/.ioccultcalc/ephemerides/haumea_system.bsp"
system-ids: "136108,20136108,30136108"
```

NAIF numbers satellites of asteroids as `20000000 + number` for the first and
`30000000 + number` for the second, so Hi'iaka is `20136108` and Namaka
`30136108`. Kernels can be generated through the JPL Horizons SPK service.

Such kernels exist only for a handful of well-studied systems.

### From the mutual orbit

For most known binaries no kernel exists, but the literature publishes the
orbit of the satellite **around the primary**: semi-major axis, eccentricity,
inclination and period. The satellite's position is then derived by propagating
that orbit and adding the result to the primary's heliocentric position.

```yaml
objects:
  asteroids: "22"

system_bodies:
  "22":
    name: "Kalliope"
    diameter_km: 150.0
    H: 6.45
  "22-S1":
    name: "Linus"
    primary: "22"              # explicit: which body it orbits
    diameter_km: 28.0
    H: 10.4
    orbit:
      a_km: 1099.0             # semi-major axis of the mutual orbit
      e: 0.005
      i_deg: 103.7
      node_deg: 100.6
      peri_deg: 0.0
      M_deg: 0.0
      period_days: 3.5951      # required: the system's GM comes from this
      epoch_mjd: 61200.0
      plane: equatorial        # equatorial | ecliptic
```

The primary must be among the campaign's asteroids: its elements are reused.

### Two settings that decide whether the result is meaningful

**`plane`** — published orbital angles are usually referred to the **J2000
equator**, while the library works in the ecliptic. Getting this wrong rotates
the mutual orbit by 23.4°, which places the satellite's track elsewhere in a way
that still looks plausible. The default is `equatorial`, matching the common
convention, but check your source.

**`diameter_km`** — the diameter sets the shadow width and the event duration.
Without it a placeholder of 10 km is used, with a warning: for a body like
Hi'iaka (~320 km) that would make the track thirty-two times too narrow.

### Where the system's GM comes from

The gravitational parameter is derived from the **period**, through Kepler's
third law μ = 4π²a³/P², rather than from published masses. Periods are measured
well from lightcurves; binary masses are often uncertain by 20–30%.

This gives a useful consistency check: the implied mass, divided by the volume
of a sphere of the primary's diameter, should give a plausible asteroid density.
For the three systems used in testing:

| system | implied mass | implied density |
|--------|--------------|-----------------|
| (22) Kalliope | 8.14e18 kg | 4605 kg/m³ (M-type, metallic — expected high) |
| (45) Eugenia | 5.89e18 kg | 1365 kg/m³ (C-type) |
| (87) Sylvia | 1.48e19 kg | 1423 kg/m³ (C-type) |

A density outside roughly 500–6000 kg/m³ means the semi-major axis, the period
or the diameter do not agree with each other.

### Limits worth knowing

**The mutual orbit is treated as Keplerian.** Real satellite orbits are
perturbed by the primary's non-sphericity — the J2 of an irregular body is
large — by tides and by the Sun. Over long spans the node and pericentre precess
appreciably. The prediction is reliable near the element epoch and degrades away
from it. Where an SPK kernel exists, prefer it.

**The satellite's position is usually less certain than the system's
heliocentric orbit.** The prediction ellipse does not currently account for this,
so the uncertainty on a satellite track is understated.

## 9. How events are discovered

1. **Preparation** — orbital states are obtained from the local catalogue, from
   AstDyS elements or from JPL Horizons.
2. **Stellar corrections** — Gaia DR3 proper motion, annual parallax and the
   solar light deflection and the Gaia bright-star frame rotation (keys
   `star.*`, §9bis) are applied to catalogue positions.
3. **Corridor scan** — the sky path is swept for stars within a discovery
   corridor, in parallel across cores.
4. **Refinement** — closest approach is refined analytically to sub-millisecond
   timing.
5. **Shadow projection** — the track is projected onto the Earth's surface
   through the full IAU transformation chain, using UT1.
6. **Uncertainty** — the covariance is mapped onto the sky plane to give the
   1-sigma ellipse and the cross-track uncertainty in kilometres.

Occultation-specific thresholds:

```yaml
occultation:
  min_sun_alt: -6.0         # Sun below this altitude; none = no limit
  min_obj_alt: 10.0         # asteroid above this altitude
  min_moon_dist: 5.0        # degrees from the Moon
  min_mag_drop: 0.05        # detectable light drop
  max_mag_star: 16.0
  max_shadow_dist: 10000    # km
  min_duration: 0.0         # seconds
  filter_daylight: true
  use_proper_motion: true
  use_parallax: true
```

With `filter_daylight` an event is kept only if **somewhere on its track** the
shadow is on the Earth, the star is at least `min_obj_alt` above the horizon and
the Sun at most `min_sun_alt` — the track is sampled at 200 points, because a
path often crosses the terminator and is observable only at one end.
`min_sun_alt` is −6° (civil twilight) when the key or the whole file is missing;
up to 4.5.0 a file without the key used −12°, so the same search could lose
events only because `--conf` was given. `min_sun_alt: none` (or `off`) removes
the limit on the Sun and keeps the others; `filter_daylight: false` removes the
limits on the Sun and on the asteroid's altitude together.
`max_shadow_dist` alone admits axes passing up to 1.57 Earth radii from the
geocentre: before this test, 54 events of (3830) in December 2027, 2–5° from the
Sun, survived the old daylight filter, which judged them at a "centre" that was
not on the Earth at all.

### Batch robustness

The per-asteroid loop is wrapped so that a body which fails to load or to
integrate is logged and skipped, and the run continues. Query-cone generation is
capped at 200: a path that would exceed it is regenerated with a wider radius,
covering the same ground with fewer, larger queries — no events are lost.

## 9bis. The occulted star: corrections, diameter and quality

How the star is placed and judged is set by the keys `star.*`. Their defaults
reproduce ioccultcalc 4.3.1, except the light deflection, which is now
`occult` (in the `legacy` profile it stays `star`, as in 4.3.1):

```yaml
star:
  light_deflection: occult      # none | star | differential | owc | occult
  rotation_correction: true     # Gaia DR3 bright-star frame, G < 13
  diameter_source: auto         # auto | csv | flame | gspphot | none
  inflate_unreliable: true      # El-Badry f(G) on unreliable stars only
  gaia_error_inflation: false   # El-Badry f(G) on every star
  catalog_comparison: false     # Hipparcos-2 and Tycho-2 (--analyze-star)
```

**Light deflection.** The Sun bends the light of the star and, a little less,
that of the asteroid, which is at a finite distance (ERFA `eraLd`, Klioner 2003).
Only the difference moves the shadow. The asteroid's geocentric place, from
which the path is computed, has always carried the deflection of a source at
infinity; the models act on the star:

| model | star | asteroid | star relative to the asteroid |
|-------|------|----------|-------------------------------|
| `star` (4.3.1 and earlier; profile `legacy`) | as a source at infinity | as a source at infinity | none |
| `differential` | infinity minus the asteroid's own | as a source at infinity | minus the asteroid's own |
| `none` | not bent | as a source at infinity | minus the star's |
| `occult` (default) | infinity minus the asteroid's own | not bent | the physical difference, as Occult4 |
| `owc` | 0.47 (G < 13) or 0.25 of infinity | as a source at infinity | empirical, see below |

So `star`, the default up to 4.3.1, leaves no deflection between star and
asteroid; only `occult`, the default now, gives the physical geometry, the one
Occult4 uses. The `legacy` profile (`fit.profile`, `--fit-profile`) keeps
`star`; a `star.light_deflection` key wins over either profile. The relative
deflection is the star's minus the asteroid's: about 4 mas minus 0.7 mas at
opposition, 2–4 mas 40° from the Sun: from a few tenths of a km to several km
on the ground.
On the 95 OWC predictions of 1 December 2026 recomputed with the same JPL
orbits, `occult` brings the median cross-track distance from OWC's path from
0.27 to 0.11 km (87 events with OWC's own JPL solution; p90 from 1.07 to
0.72 km). On 215 observed events of 2024–2026 within 90° of the Sun the
chords favour `occult` over `star`: the share of the `occult` shift that
the chords want is +0.59 ± 0.27 (+0.74 ± 0.32 weighted), and the residuals do
not grow. `owc` bends the star by the share of its deflection found in
OccultWatcher's J2000 star records (93 OWC predictions): it reproduces those
records, for comparisons, not the geometry. Any other value is an error.

**Gaia bright-star frame.** Gaia DR3 stars brighter than G = 13 sit in a frame
that spins slowly against the faint one; `rotation_correction` applies the
spin by magnitude of Cantat-Gaudin & Brandt (2021, A&A 649, A124), from
J2016.0 to the event. On the same 93 OWC stars the fit gives a coefficient
0.98 ± 0.13 for this correction: Occult4 applies it as AstDyn does.

**Diameter.** `auto` takes the column `diameter_mas` of the `--star` file, else
Gaia DR3 `radius_flame` with the parallax (the radius Occult4 uses), else
`radius_gspphot`; `csv`, `flame` and `gspphot` take only that source, `none`
leaves the star a point (§3bis).

**Quality verdict.** Every event carries a verdict on its star, written in
the JSON (`star.quality`) and in the output of `--analyze-star`:

| verdict | when |
|---------|------|
| `unreliable` | RUWE ≥ 1.4, or a position-only (2-parameter) Gaia solution |
| `caution` | RUWE ≥ 1.2, astrometric excess noise ≥ 1 mas, `duplicated_source`, `non_single_star` > 0, or no RUWE nor solution type |
| `good` | none of the above |

The reasons are written next to the verdict, with their thresholds. With
`inflate_unreliable` (default) the Gaia covariance of an **unreliable** star
is multiplied by f(G)², the factor of El-Badry, Rix & Heintz (2021, MNRAS 506,
2269, Eq. 16) by which Gaia EDR3 underestimates its errors (1.14–1.30); a
position-only star, whose contribution used to be left out, gets its
catalogue position errors times f(G), a lower bound since its motion is
unknown. Good and caution stars keep exactly the uncertainty of 4.3.1.
`gaia_error_inflation: true` inflates every star.

### Analysing one star: `--analyze-star`

```bash
ioccultcalc --analyze-star 4084131680770514048 --epoch 2461375.502 \
            --asteroid-distance 4.5166 --json-output star.json
ioccultcalc --analyze-star stars.csv --epoch 2461375.502 --xml-output stars.xml
```

The argument is a Gaia DR3 `source_id` (the whole archive row, with
`radius_flame`, `non_single_star`, `duplicated_source` and radial velocity; off
line, the local catalogue) or a CSV of `gaia_source` columns (every star of
it). `--epoch` is the Julian Date (TDB) of the place; `--asteroid-distance`
(AU) gives the star in km at the asteroid and is required by
`light_deflection: differential`; without it the `occult` deflection, which
needs the asteroid, is shown as the star's own (`star`). The search is not run. For each star the
program prints, and writes as JSON or XML:

- identity and origin of the data;
- the catalogue place at J2016.0 with its 6×6 covariance (α*, δ, ϖ, μα*, μδ,
  radial velocity; mas, mas/yr, km/s);
- the place at the epoch seen from the Earth's centre, with its 2×2
  covariance in mas² and the inflation factor used;
- one row per correction, in mas along α cos δ and δ, and whether the place
  uses it: light deflection, Gaia bright-star frame rotation, perspective
  acceleration (shown, never applied: below 0.001 mas for occultation stars);
- the final place — the one the prediction uses;
- the diameter with its error and method;
- the quality verdict and its reasons;
- with `catalog_comparison`, the Hipparcos-2 and Tycho-2 stars that Gaia DR3
  cross-matched to it (Gaia archive copies), propagated linearly to the epoch,
  minus Gaia, with their σ. At 10–70 mas they find only gross errors;
- with `--asteroid-distance`, the diameter, its error and the place's σ in km.

The same analysis is in the Python module:

```python
import pyastdyn as p
p.PlanetaryEphemeris.set_provider(p.DE441Provider("de440s.bsp"))
options = p.StarAnalysisOptions(); options.light_deflection = "owc"
epoch = p.AnalysisEpoch(p.EpochTDB.from_jd(2461375.502), 4.5166)
report = p.analyze_star_csv("stars.csv", options, epoch, p.PlanetaryEphemeris())
report["stars"][0]["position"]["corrections"]
```

`p.analyze_star(source_id, options, epoch, ephemeris)` takes a `source_id`.

---

## 10. Output and visualisation

```yaml
out-dir: "campaign_2026"
prefix: "occ"
xml-output: "xml/occultations.xml"
json-output: "json/occultations.json"
svg-output: "map/worldmap.svg"
kml: "map/paths.kml"

output:
  write_empty: true
```

**XML** is the occelmnt format that Occult4 and OccultWatcher exchange. It is
written field by field as Occult4's own `OccultationElements.XML_Elements()`
writes it — same decimals, CRLF line ends, no XML declaration, the trailing
comma of `<Object>` — and every field that Occult4's reader parses with
`double.Parse` is always a number: an empty field there is an exception that
rejects the file. The asteroid's V and R magnitudes follow Occult4's fallback
(V, V − 0.45); a missing B or R of the star is derived with its relation
V = (R + 0.54 B) / 1.54. The unit test `test_occelmnt_occult4.cpp` checks the
output against the rules transcribed from Occult4's reader.

**JSON** is the native format, richer than the XML, and is what the orchestrator
reads to identify positive detections.

**SVG** maps are produced globally, and individually for every event found,
named `{prefix}_{body}_{star_id}_{mjd}.svg`. For regional views use `zoom` with
`map-lat` and `map-lon`.

`output.write_empty` decides whether an empty result file is written when
nothing is found. In a batch this distinguishes "ran, found nothing" from "run
failed" — worth keeping on.

### Observer-specific output

```yaml
lat: 41.9      # geocentric latitude, degrees
lon: 12.5      # longitude, degrees
alt: 100.0     # altitude, metres
```

---

## 11. Two-stage campaigns

`tools/orchestrator.py` runs a campaign in two passes: a cheap screening over
many bodies, then a full-physics refinement over the few that showed an event.

```yaml
astdyn_base: ~/campaigns/july2026
ioccultcalc: ~/.../build/tools/bin/ioccultcalc
ephemeris_file: ~/.ioccultcalc/ephemerides/de440s.bsp

source: astdys            # db | astdys | user | jpl-horizons
objects:
  asteroids: "100-34244"

time:
  start: "2026-07-01"
  duration_days: 31

first_pass:
  profile: light

second_stage:
  profile: full
  fit: true               # refine orbits on their observations
```

```bash
python3 tools/orchestrator.py campaign.yaml --dry-run   # check first
python3 tools/orchestrator.py campaign.yaml --yes
```

The screening pass uses a light force model; bodies with a detected event are
extracted from the JSON output and re-run with full physics. With `fit: true`
the orchestrator downloads `.rwo` observation files for the positives only —
they are large, and are needed only where fitting happens.

`source` selects where elements come from: `db` from the local catalogue,
`astdys` downloaded per object with covariance, `user` from files you place in
`elements/`, `jpl-horizons` from the network at run time.

---

## 12. Data formats

### 12.1 AstDyS elements (`.eq1`)

```
format  = 'OEF2.0'
rectype = 'ML'
refsys  = ECLM J2000
END_OF_HEADER
11234
! Equinoctial elements: a, e*sin(LP), e*cos(LP), tan(i/2)*sin(LN), tan(i/2)*cos(LN), mean long.
 EQU   2.6808535916678031E+00   0.032872036471001   0.036254405825130   0.103391596538937   -0.042907901689093   235.8395861037268
 MJD     61000.000000000 TDT
 MAG  12.874  0.150
```

Equinoctial elements avoid the singularities of the Keplerian set (Ω undefined
at zero inclination, ω undefined at zero eccentricity):

| symbol | quantity | definition | unit |
|--------|----------|------------|------|
| a | semi-major axis | — | AU |
| h | eccentricity component | e·sin(ϖ) | — |
| k | eccentricity component | e·cos(ϖ) | — |
| p | inclination component | tan(i/2)·sin(Ω) | — |
| q | inclination component | tan(i/2)·cos(Ω) | — |
| λ | mean longitude | Ω + ω + M | degrees |

with ϖ = Ω + ω the longitude of perihelion. Conversion back:

    e = √(h² + k²)
    i = 2·atan(√(p² + q²))
    Ω = atan2(p, q)
    ϖ = atan2(h, k)
    ω = ϖ − Ω
    M = λ − ϖ

The reference system is the mean ecliptic of J2000.0 and the epoch is MJD in TDT.

Files carrying `COV` records also contain the 6×6 covariance matrix, which
ioccultcalc uses for the prediction ellipse unless a fit supersedes it.

### 12.2 AstDyS observations (`.rwo`)

Astrometric observations with AstDyS's own residuals and weights. Each optical
line carries, for right ascension and declination separately: the assumed sigma,
a rejection flag, a catalogue debiasing correction, and the residual from
AstDyS's own fit.

Those residuals are useful as an external reference: comparing them with ours,
observation by observation, is far more revealing than comparing aggregate RMS
values — which are not even defined the same way. AstDyS publishes an RMS
normalised by the sigmas; ours is the plain arcsecond RMS of the residuals.

### 12.3 Download URLs

    https://newton.spacedys.com/~astdys2/epoch/numbered/{group}/{number}.eq1
    https://newton.spacedys.com/~astdys2/mpcobs/numbered/{group}/{number}.rwo

where `{group}` is the asteroid number divided by 1000 (so 820987 → 820,
11234 → 11, 704 → 0). The orchestrator handles this automatically, with caching
and a courtesy delay between requests.

---

## Appendix A — complete key reference

### integrator

| key | type | default | meaning |
|-----|------|---------|---------|
| `type` | string | `RK4` | `RK4`, `RKF78`, `GAUSS`, `RADAU`, `AAS`, `GRKN64` |
| `step_size` | double | 0.1 | initial step, days |
| `tolerance` | double | 1e-13 | relative error tolerance (§7.4) |
| `aas_precision` | double | 1e-4 | step-control metric for AAS |

### ephemeris

| key | type | default | meaning |
|-----|------|---------|---------|
| `type` | string | `DE441` | `DE441` or `Analytical` |
| `file` | string | — | path to the SPK kernel |
| `asteroid_file` | string | — | SPK with asteroid perturbers |

### earth_orientation

| key | type | default | meaning |
|-----|------|---------|---------|
| `file` | string | — | IERS `finals2000A.all`; if unset, `ASTDYN_EOP_FILE`, then `~/.ioccultcalc/iers/finals2000A.all` (§3bis) |

### observatories

| key | type | meaning |
|-----|------|---------|
| `file` | string | MPC `ObsCodes.txt`; if unset, standard locations are tried |

### physics

| key | type | default |
|-----|------|---------|
| `planets` | bool | true |
| `mercury` … `neptune` | bool | true |
| `moon` | bool | true |
| `relativity` | bool | true |
| `ppn_beta`, `ppn_gamma` | double | 1.0 |
| `sun_j2`, `earth_j2` | bool | true |
| `asteroids.enabled` | bool | true |
| `asteroids.use_default_17` | bool | true |
| `asteroids.use_30_set` | bool | false |
| `asteroids.list` | int array | — |
| `yarkovsky.enabled` | bool | false |
| `yarkovsky.a2` | double | — |

### fit

| key | type | default | meaning |
|-----|------|---------|---------|
| `profile` | string | italoccult | every choice of the orbit fit at once: `italoccult` or `legacy` (release 4.2.1); the `diffcorr.*` keys override it (§8.0) |

### diffcorr

| key | type | default | meaning |
|-----|------|---------|---------|
| `enabled` | bool | false | run the orbit fit |
| `obs_years` | double | 0 | limit to the last N years (0 = all) |
| `tolerance` | double | 0 | integrator tolerance during the fit (0 = unchanged) |
| `compute_covariance` | bool | true | derive the ellipse from the fit |
| `station_weight_table` | string | — | station weight table for the sigmas of the newer MPC observations (§8.5) |
| `station_weight_table_factor` | double | 3 | the table's RMS times this are the sigmas used |
| `reported_uncertainties` | bool | false | sigmas of the newer MPC observations from the `.rms` ADES file, at least 0.2″ (§8.5) |
| `max_iter` | int | 10 | maximum iterations |
| `convergence` | double | 1e-6 | threshold in AU on the state |
| `outlier_sigma` | double | 3.0 | rejection threshold |
| `outlier_max_sigma` | double | 10.0 | initial threshold of the ramp |
| `outlier_min_sigma` | double | 3.0 | final threshold of the ramp |
| `outlier_ramp_steps` | int | 3 | iterations over which it tightens |
| `light_time` | bool | true | light-time delay |
| `batch_deweighting` | bool | true | σ·√(N/4) for N > 4 observations per night and site (§8.3) |
| `night_weighting` | string | jpl | night model: `veres`, `jpl`, `astdys`, `correlated` (§8.3) |
| `station_floor` | bool | true | sigmas not below the scatter of their station (§8.3) |
| `station_weight_min` | double | 1 | smallest factor of the station weights of the second pass: 1, they only widen the sigmas; 0.5 in 4.2.1 and in the `legacy` profile (§8.3ter) |
| `gaia_fpr` | string | archive | Gaia FPR astrometry: `archive`, `companion`, `off` (§8.3bis) |
| `gaia_fpr_cache` | string | ~/.ioccultcalc/gaia_fpr | cache of the downloaded Gaia FPR files (§8.3bis) |
| `gaia_fpr_required` | bool | false | stop (exit code 4) when `archive` cannot have the Gaia FPR (§8.3bis) |
| `station_weights` | bool | true | second pass with per-observatory weights from the residuals (§8.3ter) |
| `group_weighting` | string | off | pass with weights per group: `off`, `k`, `k_block`, `k_block_bias` (§8.3quater) |
| `covariance` | string | jackknife | covariance of the fit: `formal`, `jackknife` or `cr2` over groups (§8.3quinquies) |
| `jackknife_min_groups` | int | 10 | fewer groups: formal covariance (§8.3quinquies) |
| `tess_sector_bias` | string | (empty) | CSV table of TESS sector biases removed before the fit (§8.3sexies) |
| `catalog_debiasing` | string | eggl2020 | `eggl2020`, `fcct14`, `none`, or the path of a `bias.dat` (§8.3septies) |
| `station_sigmas` | string | astdys | a priori sigmas: `astdys` (.rwo) or `veres2017` (JPL) (§8.3septies) |
| `outlier_rejection` | string | carpino | `ramp` or `carpino` (§8.3septies) |
| `carpino_keeps_gaia` | bool | true | the Carpino rejection never sets aside Gaia FPR (§8.3septies) |
| `gaia_light_deflection` | bool | true | the Sun's deflection of the computed Gaia positions (§8.3bis) |
| `gaia_photocentre` | bool | true | computed Gaia positions at the centre of light; needs a measured diameter (§8.3bis) |
| `occultations` | string | — | Occult4's `Asteroid~Observations.xml`, its occultations as astrometry (§8.3bis) |
| `occultations_before_mjd` | number | 0 | only the occultations before this date; 0 = all |
| `occultations_sigmas` | string | radec | `radec` or `path`, the full covariance along and across the path |
| `occultations_replace_catalog` | bool | false | takes the same events (codes `275`, `244`) out of the `.rwo` and `.mpc` |
| `aberration` | bool | — | not used by the fit: astrometric positions (§8.1) |
| `light_deflection` | bool | — | not used by the fit: astrometric positions (§8.1) |

> `diffcorr.tolerance` is measured to have **no effect** on cost: four orders of
> magnitude produce no measurable difference, because the expense lies in the
> state-transition matrix rather than in state propagation. It is kept for
> completeness.

### system_bodies

Physical properties and, optionally, mutual orbit of the bodies of a multiple
system. Keys are the body identifiers.

| key | type | meaning |
|-----|------|---------|
| `<id>.name` | string | display name |
| `<id>.diameter_km` | double | diameter; sets shadow width and duration |
| `<id>.H` | double | absolute magnitude; sets the light drop |
| `<id>.primary` | string | for a satellite: which body it orbits |
| `<id>.orbit.a_km` | double | semi-major axis of the mutual orbit |
| `<id>.orbit.e` | double | eccentricity |
| `<id>.orbit.i_deg` | double | inclination |
| `<id>.orbit.node_deg` | double | longitude of the ascending node |
| `<id>.orbit.peri_deg` | double | argument of pericentre |
| `<id>.orbit.M_deg` | double | mean anomaly at epoch |
| `<id>.orbit.period_days` | double | orbital period — **required**, the GM derives from it |
| `<id>.orbit.epoch_mjd` | double | epoch of the elements |
| `<id>.orbit.plane` | string | `equatorial` (default) or `ecliptic` |

### objects, time, filters, occultation, output

See §5, §9 and §10; the keys are listed there with their defaults. The keys
`star.*` are in §9bis.

---

## Appendix B — the JSON result format

The JSON file is the **native** output: everything the engine computes about an
event is there, including quantities the Occult4 interchange format has no place
for. The XML is a projection of it, written for compatibility with Occult4 and
OccultWatcher.

Set it with `json-output`; the campaign orchestrator reads it to find which
bodies showed an event.

### Top level

```json
{
  "count": 12,
  "events": [ … ]
}
```

### Each event

Nine groups. Angles are in degrees unless the field name says otherwise,
distances in AU or km as marked, times in UT.

#### `event` — when

| field | meaning |
|-------|---------|
| `year`, `month`, `day` | date of closest approach |
| `ut_closest_h` | UT of closest approach, decimal hours |
| `duration_s` | maximum duration on the centre line, seconds |

#### `elements` — Besselian elements

| field | meaning |
|-------|---------|
| `source` | provenance of the orbital elements |
| `x`, `y` | shadow axis position at closest approach, Earth radii |
| `dx`, `dy` | first derivatives, Earth radii per hour |
| `d2x`, `d2y` | second-order terms |
| `d3x`, `d3y` | third-order terms |
| `nonlinearity_index` | *(ours only)* how far the covariance mapping departs from linearity |

The shadow axis follows
`x(t) = x + dx·t + d2x·t² + d3x·t³` with `t` in hours from closest approach.
The higher-order terms matter: dropping them displaces the track by about
100 km two hours from the centre.

`nonlinearity_index` has no counterpart in the Occult4 format. It measures how
much the projection of the covariance onto the sky plane departs from the linear
approximation; small values mean the error ellipse is trustworthy.

#### `earth` — Earth orientation

| field | meaning |
|-------|---------|
| `substellar_lon_deg`, `substellar_lat_deg` | where the star is at the zenith |
| `subsolar_lon_deg`, `subsolar_lat_deg` | where the Sun is at the zenith |
| `jwst` | prediction for the James Webb Space Telescope |

The substellar latitude is **geocentric**, and equals the star's apparent
declination — the convention Occult4 uses.

#### `star` — the occulted star

| field | meaning |
|-------|---------|
| `id` | positional designation `Jhhmmss.ss±ddmmss.s` |
| `ra_h`, `dec_deg` | BCRS position at the epoch of the event, no parallax |
| `app_ra_h`, `app_dec_deg` | apparent position of date |
| `mag_b`, `mag_v`, `mag_r` | B, V, R magnitudes; **99.0 means not available** |
| `mag_drop_v`, `mag_drop_r` | light drop during the event; 0 when not computable |
| `diameter_mas` | stellar diameter (§9bis); 0 when unknown |
| `double_star_code` | 0 none, 1 WDS, 2 other source, 4 variable; cumulative |
| `k2_flag` | `K` for a K2 star |
| `mag_drops_adjusted` | drops adjusted for nearby stars |
| `bright_nearby_count`, `total_nearby_count` | **−1: no check performed** |
| `quality` | `verdict` (`good`, `caution`, `unreliable`) and `reasons` (§9bis) |

The identifier is positional rather than a catalogue number because Occult4's
Gaia record carries no `source_id`: it identifies stars by position. Right
ascension is rounded, declination truncated — the convention its own
predictions follow.

Only the G band is available from the distributed stellar catalogue, so `mag_b`
and `mag_r` come out as 99.0 and the R-band drop cannot be computed. See
`docs/TODO_catalogo_multifile.md`.

#### `object` — the occulting body

| field | meaning |
|-------|---------|
| `number`, `name` | designation; the name comes from the local AstDyS catalogue |
| `mag` | apparent magnitude from the HG model |
| `diameter_km` | diameter, augmented by the stellar diameter |
| `diameter_uncertainty_km` | uncertainty on it |
| `distance_au` | geocentric distance |
| `d_ra_s_hr` | hourly change in RA, **seconds of time** per hour |
| `d_dec_as_hr` | hourly change in Dec, arcseconds per hour |
| `n_rings`, `n_moons` | rings and moons |
| `taxonomy` | taxonomic class |
| `moon_in_planet_shadow` | for planetary satellites |
| `mag_v`, `mag_r` | V and R magnitudes of the asteroid — **not computed, always 0** |

#### `orbit` — low-precision elements

Enough to plot the body's motion on a star chart, not to reproduce the
prediction: `equinox`, `mean_anomaly_deg`, `epoch_year`/`month`/`day`,
`peri_deg`, `node_deg`, `inclination_deg`, `eccentricity`,
`semi_major_axis_au`, `perihelion_au`, `h0`, `coeff_log_r`, `g_param`.

#### `errors` — prediction uncertainty

| field | meaning |
|-------|---------|
| `major_as`, `minor_as`, `pa_deg` | 1-sigma error ellipse on the sky plane |
| `sigma1_as` | quadrature sum of the two semi-axes |
| `path_widths` | cross-track uncertainty divided by the shadow width |
| `basis` | `Star+PEU`, `Star+Assumed`, `Known errors` or `Assumed` |
| `reliability` | the star's RUWE; **−1 not set** |
| `duplicate_source`, `non_gaia_pm`, `pm_added_from_ucac4` | **−1: not checked** |

`path_widths` says how uncertain the track position is *relative to how wide the
track is*. A value of 1.75 means the shadow could fall almost two path widths
away from where it is drawn — for a small body with a poorly determined orbit it
can reach the tens.

When `diffcorr.compute_covariance` is on, the ellipse comes from our own fit
rather than from the imported AstDyS covariance (§8.5).

#### `orbit_used` and `warnings` — the orbit behind the prediction

| field | meaning |
|-------|---------|
| `orbit_used.source` | `AstDyn` (the given orbit), `ITALOccult` (refitted with data AstDyS did not have) |
| `orbit_used.fit_requested` | `diffcorr.enabled` with an observations folder |
| `orbit_used.fitted` | the fitted orbit replaced the given one |
| `orbit_used.gaia_fpr` | the fit used Gaia FPR observations |
| `orbit_used.observations` | observations of the fit (0 when not fitted) |
| `orbit_used.gaia_photocentre_diameter_km` | diameter that put the Gaia positions at the photocentre (absent: no shift) |
| `orbit_used.gaia_diameter_missing` | `true` when the photocentre was wanted and no diameter is measured (absent otherwise) |
| `orbit_used.fit_failure` | why the fit was not used (absent when it was, or not requested) |
| `warnings` | `gaia_fpr_missing` (§8.3bis); absent when empty |

#### `id`

| field | meaning |
|-------|---------|
| `event_id` | `yyyymmdd_xxxxxx`: date plus the tail of the star identifier |
| `prediction_mjd` | when the prediction was computed |

`event_id` is what OccultWatcher uses to recognise two predictions as referring
to the same event, so its tail must come from the identifier actually written,
not from an internal catalogue number.

### A note on missing values

Three different conventions appear, each meaning something specific:

- **99.0** — a magnitude that the catalogue does not carry;
- **−1** — a check that was not performed, as distinct from a check that found
  nothing;
- **0.0** — a quantity that is genuinely zero, or one we do not model
  (`diameter_mas`, `object.mag_v`).

The distinction matters: writing 0 where a check did not happen claims a result
that was never obtained.

---

## Appendix C — troubleshooting

**Residuals of the fit are several arcseconds, not sub-arcsecond.**
The most likely cause is a missing observatory catalogue: check with
`ioccultcalc_setup.py`. Without it every observation is reduced from the
geocentre. Measured effect: 1.59″ instead of 0.26″.

**A propagation is extremely slow.**
Check `integrator.type`. The compiled-in default is `RK4`, which is fixed-step:
over long arcs it needs an enormous number of steps. Use `RKF78`.

**Selecting SABA4 raises an exception.**
It is deliberate. That implementation is defective and would return meaningless
results.

**No events found, but the object should show one.**
Check `filters.diameter_max_km`: a body whose diameter is unknown is treated as
100 km and will be excluded by a small limit. Check also `star_mag_max` and
`occultation.min_obj_alt`.

**The prediction ellipse does not change when the fit is enabled.**
If `diffcorr.compute_covariance` is false, the ellipse keeps coming from the
imported covariance and the fit affects only the geometry — which typically
moves it by a negligible amount.

**No stars are found at all.**
The stellar catalogue is probably missing. Check with `ioccultcalc_setup.py`;
install it with `--packages`. It is not among the datasets that `--essential`
fetches, because it is a 1.2 GB download.

**A satellite's track is far from the primary's, or missing.**
Check `system_bodies.<id>.primary`: without it the body cannot be placed and is
skipped with a message. Check `orbit.plane` as well — published angles are
usually equatorial, and reading them as ecliptic rotates the orbit by 23.4°.

**A `.oop` configuration file is rejected.**
That format was removed. Convert to YAML or JSON; the settings map one to one.

**The engine reports fewer observatory codes than expected.**
It is falling back to a built-in list of sixteen codes. Install the full MPC
catalogue with `ioccultcalc_setup.py --obscodes`.

---

*ioccultcalc — ITALOccult / AstDyn. This manual documents the state of the
software as of July 2026.*
