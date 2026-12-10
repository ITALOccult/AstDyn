# Repeatable validation

This folder checks AstDyn against independent references using real data that was
downloaded once and frozen in `data/`. The comparisons run on the library alone and need
no network: the program `astdyn_validation` calls only the public API, and
`run_validation.py` compares its output with the frozen references.
The comparisons live in `horizons_checks.py` (tests A-C), `owc_checks.py`
(test D) and `horizons_tables.py`; references and tolerances are in
`validation_constants.py`.

## Running it

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_VALIDATION=ON
cmake --build build --target astdyn_validation
export ASTDYN_EPHEMERIS_PATH=$HOME/.ioccultcalc/ephemerides/de440s.bsp
export ASTDYN_ASTEROID_SPK=$HOME/.ioccultcalc/ephemerides/sb441-n16.bsp
python3 astdyn/validation/run_validation.py build/astdyn/validation/astdyn_validation
```

Each comparison is printed with its value, its tolerance and PASS or FAIL. The exit code is 0
only if all of them pass.

### External data that is not in the repository

| File | Size | Source | Installed by |
|---|---|---|---|
| `de440s.bsp` | 31 MB | JPL planetary ephemeris DE440, 1849–2150 | `tools/ioccultcalc_setup.py --ephemerides` |
| `sb441-n16.bsp` | 646 MB | JPL ephemerides of the 16 most massive asteroids | `tools/ioccultcalc_setup.py --perturbers` |

They are too large to be frozen here. `de440_full.bsp` (120 MB) gives the same 166 values to
the last printed digit: this was checked on 2026-12-06.

## The four tests

The force model is the default of the IOccultCalc application. It includes:

- DE440 planets and the Moon;
- the 16 asteroids of sb441-n16, with the target excluded;
- general relativity;
- J2 of the Earth and of the Sun.

The integrator is RKF78 with tolerance 1e-14.

| Test | What is compared | Tolerance |
|---|---|---|
| A | Heliocentric position after propagating the JPL state from MJD 61200 TDB to ±180 days, against Horizons. The 3D distance is divided by the geocentric distance, which gives an upper bound on the angular error. | 0.1 mas; Bennu 3 mas |
| B | Geocentric astrometric RA/Dec from the same JPL state at 9 epochs, against Horizons `QUANTITIES=1`. | 0.1 mas; Bennu 3 mas |
| C | The same astrometric place starting from the AstDyS `.eq1` orbit, against Horizons. This measures the difference between two orbit solutions, not an error of the engine. | 600 mas |
| D | The occultations of 2026-12-25 by (9091) and (420248), computed with the JPL orbit, against the OWC Besselian elements: impact parameter, TCA and shadow speed. The 1σ cross-track uncertainty is propagated from the AstDyS covariance and compared with the published report. The AstDyS-orbit impact must fall within 1σ of OWC. | 0.5 km, 0.1 s, 0.01 km/s; σ within 1 km; within 1σ |

Asteroids: (9091) Ishidatakaki, (1) Ceres, (2) Pallas, (433) Eros, (101955) Bennu and
(420248) 2011 JW2.

**Bennu.** The Horizons ephemeris (`ORX_merged_DE424`, from the OSIRIS-REx mission) contains
non-gravitational forces that the default force model does not include. That is why its
tolerance is wider.

**Test D filters.** Test D compares geometry, so the observing-condition filters (Sun, Moon,
daylight) are switched off. With them on, the Moon, full on 2026-12-24, excludes the (420248)
event.

## Frozen data

| Folder | Content | Source and date |
|---|---|---|
| `data/horizons/` | `VECTORS` tables (heliocentric, ecliptic J2000, TDB) and `OBSERVER` tables (geocentric, astrometric, TT) at MJD 61020–61380 | JPL Horizons API, 2026-12-06; script `scripts/fetch_horizons.py`. Solutions: JPL#67, #48, #74, #659, #23, ORX_merged_DE424 |
| `data/astdys/` | `.eq1` orbits with covariance, epoch MJD 61200 TDT; observations `420248.rwo` (used by the `fit_orbit` example) | AstDyS-2, 2026-12-05 (`.rwo` 2026-12-06) |
| `data/owc/` | Records of the two 2026-12-25 events (`<Elements>` = Besselian elements) | Occult Watcher Cloud |
| `data/gaia/event_stars.db` | The two Gaia DR3 stars of the events (3363101199707149440, 3381329040909932032): position, proper motion, parallax, G, RUWE, uncertainties and correlations | Gaia DR3, from the local catalogue and the Gaia archive |
| `data/iers/finals2000A_2025-2027.all` | Lines MJD 60900–61500 of the IERS file (UT1−UTC, polar motion) | IERS Rapid Service, file of 2026-12-03 |

`run_validation.py` runs the program with a temporary `HOME` that holds only the frozen Gaia
uncertainties, so no query reaches the Gaia archive. It sets `ASTDYN_EOP_FILE` to the frozen
IERS file.

Running `scripts/fetch_horizons.py` again downloads the current Horizons solution. When JPL
publishes a new orbit, the frozen values change, and so does the comparison with OWC.

## Result on 2026-12-06

All 166 comparisons are within tolerance:

- **Test A:** at most 0.046 mas for five objects; 1.85 mas for Bennu at −180 days.
- **Test B:** at most 0.045 mas for five objects; 1.86 mas for Bennu.
- **Test C:** from 2.3 mas ((9091)) to 490 mas (Bennu).
- **Test D:** impact parameter within 0.09 km ((9091)) and 0.18 km ((420248)) of OWC, TCA within 0.016 s. The 1σ is 23.2 km and 102.2 km.

The complete output of both runs (de440s and de440_full) is in `results/`.
