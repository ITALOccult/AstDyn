# Data formats

This document covers the external formats that AstDyn reads or writes:

- the AstDyS orbit file `.eq1`;
- the AstDyS observation file `.rwo`;
- the Occult4 occultation-elements XML;
- the same XML as exported by Occult Watcher Cloud (OWC);
- the two local CSV files of `ioccultcalc` for off-line use: stars and asteroid data.

All the examples are real files frozen in `astdyn/validation/data/`.

---

## 1. AstDyS orbit: `.eq1` (OEF2.0)

Reader: `io::parsers::OrbFitEQ1Parser` for the elements and `io::CovarianceIO::read_eq1` for the elements with their covariance.

```
format  = 'OEF2.0'       ! file format
rectype = 'ML'           ! record type (1L/ML)
refsys  = ECLM J2000     ! default reference system
END_OF_HEADER
9091
! Equinoctial elements: a, e*sin(LP), e*cos(LP), tan(i/2)*sin(LN), tan(i/2)*cos(LN), mean long.
 EQU   2.4422006007606352E+00  -0.127068240804894   0.160903058776970   -0.000117172683929   -0.021044979438539  34.3772845966664
 MJD     61200.000000000 TDT
 MAG  14.249  0.150
! RMS    5.35111E-09   2.82567E-08   2.91461E-08   2.59345E-08   2.80404E-08   4.24256E-06
 COV   2.863433011682976E-17  2.289560913879461E-17 -2.771682484964256E-18
 ...
 NOR   1.339430021463289E+17 -5.211669538669655E+15 -2.109265727298785E+15
 ...
```

| Record | Content | Units |
|---|---|---|
| `refsys` | Reference system: `ECLM J2000` is the ecliptic and mean equinox of J2000, heliocentric | — |
| object line | Number or designation | — |
| `EQU` | Equinoctial elements: a; h = e sin ϖ; k = e cos ϖ; p = tan(i/2) sin Ω; q = tan(i/2) cos Ω; λ = mean longitude. Here ϖ = Ω + ω. | a in AU; λ in degrees |
| `MJD` | Epoch of the elements and of the covariance | MJD, TDT (= TT) |
| `MAG` | Absolute magnitude H and slope G. `ioccultcalc` writes both into `<Orbit>` of the occelmnt output when the orbit comes from the `.eq1`. | mag |
| `! RMS` | Square roots of the covariance diagonal (comment line) | same as `EQU` |
| `COV` | The 21 independent entries of the 6×6 covariance of (a, h, k, p, q, λ), upper triangle, row by row: C00 C01 … C05 C11 … C55 | AU and degrees, as `EQU` |
| `NOR` | Normal matrix, the inverse of the covariance (not used by AstDyn) | — |

Notes:

- **COV order.** The `COV` records are the *upper* triangle. Reading them as the lower one scrambles four of the six variances and gives a matrix that is not positive definite. `read_eq1` checks that the square roots of the diagonal reproduce the `! RMS` line.
- **Units before use.** `CovarianceIO::to_si` converts a to km and λ to radians. The covariance transforms as C′ = D C D, with D = diag(AU in km, 1, 1, 1, 1, π/180).
- **To Cartesian.** The covariance is in equinoctial elements. Before propagating it, it is rotated to the Cartesian state with the Jacobian `EquinoctialElements::jacobian_to_cartesian()`. Both matrices are 6×6, so nothing flags the error if this step is skipped. `astdyn/validation/astdyn_validation.cpp` shows the full chain, ending in AU and AU/day.

---

## 2. AstDyS observations: `.rwo`

Reader: `observations::RWOReader` (`readFile`, `parseLine`).

```
version =   2
errmod  = 'fcct14'
RMSast  =   5.17062E-01
RMSmag  =   2.86672E-01
END_OF_HEADER
! Object   Obser ============= Date ============= ================== Right Ascension =================  ...
! Design   K T N YYYY MM DD.dddddddddd   Accuracy HH MM SS.sss  Accuracy      RMS  F     Bias    Resid ...
 420248    O C   2005 02 21.02071       1.000E-05 14 17 51.660  1.500E-01    1.414 F    0.000    0.559 +12 28 14.50 ...
```

Each observation is one fixed-width line of at least 150 characters. Lines that start with `!` are comments.

| Field | Content |
|---|---|
| Object | Number or designation |
| K (column 12) | `O` optical, `R` radar. `S` is a satellite observation, followed by its `s` line with the observer position. |
| T | MPC note / technique (`C` = CCD) |
| Date | UTC, YYYY MM DD.dddddd, with its accuracy in days |
| RA | hh mm ss.sss; accuracy; a priori **RMS** (″); `F` flag; bias; residual (″) |
| Dec | ±dd mm ss.ss; accuracy; a priori **RMS** (″); flag; bias; residual (″) |
| Magnitude | Value and band, RMS, residual |
| Cat | Star catalogue code of the reduction |
| Cod | MPC observatory code |
| Chi | χ of the observation in the AstDyS fit |
| A | **AstDyS selection**: 1 = used in the AstDyS fit, 0 = rejected |
| M | Selection for the photometry |

How AstDyn uses these fields:

- **Weight.** The a priori RMS gives each observation's weight, w = 1/RMS². An RMS of 999 means a weight of practically zero for AstDyS. It is kept as is: until 2026-12-05 it was replaced by 1″, which gave those observations full weight.
- **Fit as AstDyS** (`AstDynConfig::fit_use_rwo_selection`, the application default). The fit keeps only the observations with A = 1, uses the weights above, and applies no outlier rejection of its own. The flag is read into `OpticalObservation::astdys_selected`.
- **Observer's place.** Spacecraft (`S` line followed by its `s` line) and roving observers (codes 247 and 270, `O … V` line followed by `O … v`) are reduced from the place given in the second line. The same holds for the MPC 80-column records (`S`/`s`, `V`/`v`).
- **Observatory codes.** An observation whose station is unknown to the MPC `ObsCodes` file stops the fit with an error. Without the file, observations would be reduced from the geocentre. Observations with RMS ≥ 100″ (weight negligible) are exempt.

---

## 3. Occult4 occultation elements (XML, "occelmnt")

Writer and reader: `astrometry::OccultationXMLIO`. The structure is `astrometry::OccultationEvent`, whose field names and order follow Occult4's specification. `ioccultcalc --xml-output` writes this format. With `--json-output` it also writes a native JSON copy that adds the Gaia DR3 `source_id` and the nonlinearity index.

```xml
<Occultations>
  <Event>
    <Elements>…</Elements>
    <Earth>…</Earth>
    <Star>…</Star>
    <Object>…</Object>
    <Orbit>…</Orbit>
    <Errors>…</Errors>
    <StarQuality>…</StarQuality>
    <ID>…</ID>
  </Event>
</Occultations>
```

Each tag holds comma-separated values:

| Tag | Fields, in order |
|---|---|
| `<Elements>` | source of the orbit and date; maximum duration (s); year; month; day; **UT of closest approach to the geocentre (h)**; **x, y** (Earth radii); **dX, dY** (Earth radii per hour); d2X, d2Y; d3X, d3Y |
| `<Earth>` | sub-star longitude and latitude; sub-solar longitude and latitude (deg); JWST flag |
| `<Star>` | identifier; RA (h) and Dec (deg), ICRS at the event epoch; magnitudes B, V, R; diameter (mas); double-star code; K2 flag; apparent RA and Dec; magnitude drop V and R; magnitude-drops-adjusted flag; bright and total nearby counts |
| `<Object>` | number; name; magnitude; diameter (km); geocentric distance (AU); number of rings; number of moons; dRA (s of time per hour); dDec (″ per hour); taxonomy; diameter uncertainty (km, one decimal; from `--asteroid-info` or the local diameter catalogue, 0 when unknown); in-planet-shadow flag; magnitudes V and R |
| `<Orbit>` | equinox; M; epoch year, month and day; ω; Ω; i; e; a; q; H0; coefficient of log r; G. Low precision, for plotting only. |
| `<Errors>` | path-location error in path widths; ellipse major axis (″); minor axis (″); PA (deg); **1σ (″)**; error basis; reliability (usually the RUWE); duplicate flag; non-Gaia proper-motion flag; proper motion from UCAC4 |
| `<StarQuality>` | quality verdict of the star (`good`, `caution`, `unreliable`), then its reasons (`IOCCULTCALC_MANUAL.md` §9bis). Written by ioccultcalc only, not part of Occult4's format |
| `<ID>` | event identifier; MJD on which the prediction was computed. This is not the epoch of the event. |

**Closest approach from `<Elements>`.** The shadow axis at time t, in hours from the reference UT, is x(t) = x + dX·t + d2X·t² + d3X·t³, and likewise for y. Minimising √(x² + y²) gives:

- the TCA;
- the impact parameter, in Earth radii (6378.137 km);
- the shadow speed, |(dx/dt, dy/dt)| in Earth radii per hour.

`owc_event()` in `astdyn/validation/run_validation.py` is a complete implementation in 20 lines.

---

## 4. Occult Watcher Cloud (OWC)

OWC exports each event in the same occelmnt XML as Occult4. A real example, from
`astdyn/validation/data/owc/owc_9091_20261225.xml`:

```xml
<Elements>JPL#67:2026-08-11@2026-12-25[OWC],0.33,2026,12,25,0.1546171,0.0284723,0.2435211,-7.3884727,0.8668129,-0.0014782,0.0005549,0.0000014,-0.0000001</Elements>
<Star>TYC 1350-00553-1,7.25268918,18.6867227,10.10,10.01,9.84,0.0,0,,7.27953866,18.6385860,8.37,7.64,0,0,0</Star>
<Errors>1.104,0.0014,0.0003,97,0.0014,Known errors,1.00,1,-1,-1</Errors>
```

Points to watch:

- **Orbit source.** The first field of `<Elements>` names the orbit: `JPL#67:2026-08-11`. To compare with AstDyn on equal terms, use the same orbit solution.
- **Star identifier.** The star is identified by its Tycho-2 or UCAC4 name, not by Gaia DR3. The position in `<Star>` lets you match it to Gaia. For the two validation events, the Gaia coordinates propagated to the event differ from OWC's by 0.06 and 0.65 mas.
- **Event uncertainty.** The 1σ of the event is the **fifth** field of `<Errors>`, in arcseconds. To get km, multiply it by the geocentric distance in `<Object>`.
- **Time scale.** The UT in `<Elements>` is UTC. AstDyn computes the TCA in TDB. In 2025–2027, TT − UTC = 69.184 s, and TDB − TT is below 2 ms.

---

## 5. Local stars for `ioccultcalc --star <file.csv>`

Reader: `catalog::read_gaia_star_csv`. One or more stars, one per row, with a header row that
uses the column names of the Gaia archive table `gaiadr3.gaia_source`. A query of the archive
with `FORMAT=csv` gives a valid file as it is:

```
source_id,ra,dec,parallax,pmra,pmdec,ra_error,dec_error,parallax_error,pmra_error,pmdec_error,astrometric_params_solved,ra_dec_corr,ra_parallax_corr,ra_pmra_corr,ra_pmdec_corr,dec_parallax_corr,dec_pmra_corr,dec_pmdec_corr,parallax_pmra_corr,parallax_pmdec_corr,pmra_pmdec_corr,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,astrometric_excess_noise
```

| Column | Content | Units |
|---|---|---|
| `source_id` | Gaia DR3 identifier (required) | — |
| `ra`, `dec` | ICRS position at the Gaia epoch J2016.0 (required) | deg |
| `parallax`, `pmra`, `pmdec` | parallax and proper motion (`pmra` is μα*) | mas, mas/yr |
| `*_error` | formal errors of the five parameters | mas, mas/yr |
| `astrometric_params_solved` | Gaia's code (31 = five parameters, 95 = six, 3 = position only); correlations are used only for five- and six-parameter solutions | — |
| `*_corr` | the ten correlation coefficients | — |
| `phot_g_mean_mag`, `phot_bp_mean_mag`, `phot_rp_mean_mag` | G, BP, RP; V and R for the occelmnt `<Star>` are derived from them | mag |
| `ruwe`, `astrometric_excess_noise` | quality; the RUWE goes into the reliability field of `<Errors>` | —, mas |
| `diameter_mas` | apparent (angular) diameter of the star, optional | mas |
| `radius_flame` | Gaia DR3 FLAME radius (table `astrophysical_parameters`), optional; used with the parallax when `diameter_mas` is absent. It is the radius Occult4 uses | R☉ |
| `radius_gspphot` | Gaia DR3 GSP-Phot radius, optional; used with the parallax when `diameter_mas` and `radius_flame` are absent | R☉ |
| `diameter_error_mas` | error of `diameter_mas`, optional | mas |
| `non_single_star`, `duplicated_source` | Gaia DR3 multiplicity flags, optional; they enter the quality verdict and the duplicate flag of `<Errors>` | —, `True`/`False` |
| `radial_velocity`, `radial_velocity_error` | Gaia DR3 radial velocity, optional; reported by `--analyze-star` | km/s |

Rules:

- Columns may be in any order; unknown columns are ignored; only `source_id`, `ra` and `dec` are required.
- An empty field, `null` or `nan` means "not available", as in the archive output. A missing magnitude is not a magnitude of zero.
- Blank lines and lines starting with `#` are skipped. Windows line ends are accepted. Numbers always use the decimal point.
- The star diameter widens the shadow by the diameter times the asteroid's distance. As in
  Occult4, the occelmnt `<Object>` diameter is then the asteroid diameter plus that widening, the
  `<Star>` record carries the star diameter, and the path error of `<Errors>` is measured in the
  widened path. Without a diameter column the star diameter is 0 and nothing changes. The key
  `star.diameter_source` chooses the column (`IOCCULTCALC_MANUAL.md` §9bis); `none` ignores them.
- With a star file, the search looks only at these stars (same corridor geometry as with the full catalogue), and no magnitude limit is applied unless `--mag` is given. The star errors and photometry come from the file: the Gaia archive is never queried.

---

## 6. Asteroid data for `ioccultcalc --asteroid-info <file.csv>`

Reader: `io::read_asteroid_info_csv`. The `.eq1` carries the orbit, H and G, but not the name or
the diameter. This file supplies them, one row per asteroid:

```
number,name,diameter,diameter_error
4337,Arecibo,24.03,0.21
9091,Ishidatakaki,4.3,0.4
```

| Column | Content | Units |
|---|---|---|
| `number` | the designation passed to `--asteroid` (required, unique) | — |
| `name` | name written in `<Object>`; empty → local name catalogue, then the number | — |
| `diameter` | diameter written in `<Object>` and used for the shadow width | km |
| `diameter_error` | 1σ of the diameter, written in `<Object>` | km |

Unknown columns are ignored, so columns can be added later without breaking existing files.
