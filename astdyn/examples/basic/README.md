# Basic examples

Built with `-DASTDYN_BUILD_EXAMPLES=ON`. They read the real AstDyS files frozen in
`astdyn/validation/data/astdys/`. They need DE440 and the sb441-n16 asteroid ephemerides:

```bash
export ASTDYN_EPHEMERIS_PATH=$HOME/.ioccultcalc/ephemerides/de440s.bsp
export ASTDYN_ASTEROID_SPK=$HOME/.ioccultcalc/ephemerides/sb441-n16.bsp
```

`tools/ioccultcalc_setup.py --ephemerides --perturbers --obscodes` installs both files and the MPC
observatory codes.

| Example | What it does |
|---|---|
| `propagate_orbit <orbit.eq1> <MJD TDB>` | Propagates an AstDyS orbit to another date with the full force model. |
| `astrometric_position <orbit.eq1> <MJD TT>` | Gives the geocentric astrometric RA and Dec, the same quantity JPL Horizons gives with `QUANTITIES=1`. |
| `predict_occultation <orbit.eq1> <stars.csv> <asteroid-info.csv> <start> <days> <out.xml>` | Off-line occultation prediction, one `astdyn::pipeline` call per phase ([API_PIPELINE.md](../../../docs/API_PIPELINE.md)). Needs only `ASTDYN_EPHEMERIS_PATH` and the IERS file `finals2000A.all` (`ASTDYN_EOP_FILE`). |
| `fit_orbit <orbit.eq1> <observations.rwo> <ObsCodes.txt>` | Fits an orbit to the AstDyS observations in "fit as AstDyS" mode, then prints the RMS, the reduced χ² and the 1σ of the position. |

Output measured on 2026-12-06 with de440s.bsp:

- `astrometric_position .../9091.eq1 61200.0` gives RA 04 08 27.219808, Dec +19 29 31.753446. Horizons, from the JPL orbit, gives 04 08 27.220540, +19 29 31.75504. The 10.5 mas between them is the difference between the AstDyS and JPL orbits (validation, test C).
- `fit_orbit .../420248.eq1 .../420248.rwo` uses 288 observations: RMS 0.352″, reduced χ² 0.694, 1σ position 188.1 km (measured again on 2026-12-20 with 4.4.0; 4.3.1 gives the same values, 188.0 km). It takes about 50 s.
