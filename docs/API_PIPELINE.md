# The occultation pipeline API (`astdyn::pipeline`)

`ioccultcalc` predicts stellar occultations by asteroids in ten phases. Each phase
is a documented C++ call in `astdyn/include/astdyn/pipeline/`, so another program,
for example OccultWatcher running predictions off line, can call one phase,
several, or the whole chain without going through the command line.
`tools/ioccultcalc.cpp` is itself built only on these calls.

```cpp
#include <astdyn/pipeline/Pipeline.hpp>   // all phases
using namespace astdyn::pipeline;
```

Link against the `astdyn` library (CMake target `astdyn`). The headers carry the
Doxygen reference (`docs/Doxyfile`); this page shows how the phases fit together.

| Phase | Header | Calls | What it does |
|---|---|---|---|
| 1 | `Session.hpp` | `Session`, `load_observatory_codes()` | Engine, planetary ephemeris, off-line mode |
| 2 | `Inputs.hpp` | `parse_asteroid_list()`, `parse_epoch_to_jd()`, `TimeWindow`, `parse_star_selection()`, `load_star_csv()`, `use_star_list()`, `use_star_catalog()` | What to compute: asteroids, time window, stars |
| 3 | `Orbit.hpp` | `load_orbit_eq1()`, `load_orbit_horizons()`, `load_orbit()`, `refine_orbit()` | Orbit of each asteroid, with covariance and H, G |
| 4 | `AsteroidPhysics.hpp` | `read_asteroid_info()`, `resolve_asteroid_physics()` | Name, diameter and its σ, H, G |
| 5 | `BodySet.hpp` | `BodySet::add_asteroid()`, `add_spk_body()`, `add_satellite()` | Chebyshev ephemerides over the window |
| 6 | `Search.hpp` | `find_occultations()`, `find_spk_system_occultations()` | Closest approaches and event geometry, with the search filters |
| 7 | `Search.hpp` | `apply_uncertainty()`, `read_covariance_file()` | 1σ ellipse, cross-track uncertainty, nonlinearity index |
| 8 | `Search.hpp` | `filter_near_observer()`, `filter_observable()`, `keep_star()` | Filters on the events found |
| 9 | `Search.hpp` | `compute_shadow_path()` | Centre line, shadow limits and 1σ limits on the Earth |
| 10 | `Export.hpp` | `prefetch_star_photometry()`, `prefetch_star_errors()`, `to_occult_event()`, `write_occelmnt_xml()`, `write_events_json()`, `write_map_svg()`, `write_paths_kml()` | Occult4 occelmnt XML, native JSON, SVG maps, KML |

## A complete off-line prediction

This is `astdyn/examples/basic/predict_occultation.cpp`, shortened. The inputs are
the same as `ioccultcalc --off-line-mode`: an AstDyS `.eq1`, a CSV of Gaia stars and
a CSV of asteroid data (formats in [FORMATS.md](FORMATS.md), sections 1, 5 and 6).

```cpp
SessionOptions options;
options.planetary_ephemeris_file = "~/.ioccultcalc/ephemerides/de440s.bsp";
options.is_offline = true;                       // any network access throws
Session session(options);                                             // 1

use_star_list(load_star_csv("stars.csv"));                            // 2
const TimeWindow window = TimeWindow::from_jd(parse_epoch_to_jd("2026-12-12"), 2.0);

const LoadedOrbit orbit = load_orbit_eq1("9091.eq1");                 // 3

const auto info = read_asteroid_info("asteroids.csv");                // 4
astdyn::io::HorizonsClient horizons;             // not called off line
const AsteroidPhysics physics =
    resolve_asteroid_physics("9091", {&info.at("9091"), orbit.h_and_g, true}, horizons);

BodySet bodies(session.config(), window);                             // 5
bodies.add_asteroid("9091", orbit, physics);

SearchSettings settings = session.config().occultation_settings;      // 6
settings.max_mag_star = 99.0;                    // stars chosen by the caller
auto candidates = find_occultations(bodies, settings, session.engine());

apply_uncertainty(candidates, bodies, std::nullopt, session.engine()); // 7

std::vector<OccultationEvent> records;                                // 9-10
for (const auto& candidate : candidates) {
    const ShadowPath path = compute_shadow_path(candidate, physics.diameter_km,
                                                session.planetary_ephemeris());
    records.push_back(to_occult_event(candidate, orbit.elements, physics));
}
write_occelmnt_xml(records, "9091.xml");
shutdown_stars();
```

Build it with `-DASTDYN_BUILD_EXAMPLES=ON` and run:

```bash
ASTDYN_EPHEMERIS_PATH=~/.ioccultcalc/ephemerides/de440s.bsp \
  predict_occultation 9091.eq1 stars.csv asteroids.csv 2026-12-12 2 9091.xml
```

## The phases one by one

### 1. Session

`Session` holds the `AstDynEngine` and the planetary ephemeris, which it also installs
as the process-wide provider. There should be one per process.

- `SessionOptions::config_file`: AstDyn configuration; when empty, the engine
  defaults are used, with the planetary ephemeris from
  `default_planetary_ephemeris_path()` (de441, de440_full or de440s in
  `~/.ioccultcalc/ephemerides/`).
- `planetary_ephemeris_file`, `asteroid_ephemeris_file`: override the configuration.
- `is_offline`: sets `io::set_offline_mode()`. Any access to Horizons, the Gaia
  archive, AstDyS or MPC then throws `io::OfflineModeError`, and a missing
  planetary ephemeris or Earth orientation file is an error at construction. The latter is
  the file already loaded with `time::load_dut1_data(path)` or with the configuration key
  `earth_orientation.file`, else `$ASTDYN_EOP_FILE`, else
  `~/.ioccultcalc/iers/finals2000A.all`.

- `fit`: the choices of the orbit fit (`std::optional<FitOptions>`); when set
  they replace those of the configuration file. `Session::set_fit_options()`
  and `Session::fit_options()` change and read them later.

#### Choices of the orbit fit: `FitOptions` (`pipeline/FitOptions.hpp`)

Every choice of the fit is a field of `FitOptions`, grouped in five small
structs; the defaults are the `italoccult` profile, `FitOptions::of(FitProfile::LEGACY)`
the fit of release 4.2.1 (results unchanged). The same choices are the keys
`fit.profile` and `diffcorr.*` of the configuration and the options of
`ioccultcalc` (manual §8.0); in the file the single keys override the profile.

| field | key | `italoccult` (default) | `legacy` |
|---|---|---|---|
| `profile` | `fit.profile` | `FitProfile::ITALOCCULT` | `FitProfile::LEGACY` |
| `gaia_fpr.source` | `diffcorr.gaia_fpr` | `GaiaFprSource::ARCHIVE` | `COMPANION` |
| `gaia_fpr.cache_dir` | `diffcorr.gaia_fpr_cache` | `~/.ioccultcalc/gaia_fpr` | same |
| `weights.night_weighting` | `diffcorr.night_weighting` | `NightWeightingModel::JPL` | `VERES_ON_INPUT` |
| `weights.has_station_floor` | `diffcorr.station_floor` | `true` | `true` |
| `weights.group_weighting` | `diffcorr.group_weighting` | `GroupWeightingMode::OFF` | `OFF` |
| `weights.station_weight_min` | `diffcorr.station_weight_min` | `1.0` | `0.5` |
| `debiasing.catalog` | `diffcorr.catalog_debiasing` | `CatalogDebiasing::EGGL2020` | `FCCT14` |
| `debiasing.eggl2020_table` | (path value of the same key) | `~/.ioccultcalc/debias/bias.dat` | same |
| `covariance.is_jackknife` | `diffcorr.covariance` | `true` | `false` |
| `covariance.jackknife_min_groups` | `diffcorr.jackknife_min_groups` | 10 | 10 |
| `covariance.is_cluster` | `diffcorr.covariance: cr2` | `false` | `false` |
| `rejection.is_carpino` | `diffcorr.outlier_rejection` | `true` | `false` |
| `rejection.keeps_gaia_fpr` | `diffcorr.carpino_keeps_gaia` | `true` | `false` |

```cpp
SessionOptions options;
options.config_file = "conf.yaml";
options.fit = FitOptions::of(FitProfile::LEGACY);   // the fit of 4.2.1
Session session(options);

FitOptions fit = session.fit_options();             // or change one choice
fit.covariance.is_jackknife = true;
session.set_fit_options(fit);
```

`fit_options_of(config)` and `apply_fit_options(options, config)` convert to and
from `AstDynConfig`; `apply_fit_profile(profile, config)` and
`read_fit_choices(ioc, config)` (`FitProfile.hpp`) are the engine-level
equivalents. The Python module exposes the same `FitOptions` and
`AstDynEngine.fit_options()` / `set_fit_options()`.

`load_observatory_codes()` loads the MPC `ObsCodes.txt`. Only the orbit fit (phase 3)
needs it, to reduce observations from the observatory rather than the geocentre.

### 2. Inputs

- `parse_asteroid_list("9091,100-120,@list.txt")`: numbers, ranges, and a file with one
  entry per line (a missing file is an error).
- `parse_epoch_to_jd()`: `2026-12-12`, `2026-12-12 18:30` (or `2026-12-12T18:30:00`),
  `2026 12 12.5`, `jd:2461386.5`, `mjd:61386`,
  or a bare number (JD when ≥ 2400000, MJD otherwise). The result is TDB.
- Stars: `use_star_list(load_star_csv(path))` makes the CSV the only stars the
  search sees (no catalogue, no network). `use_star_catalog(json)` opens the local
  Gaia DR3 catalogue instead. `initialize_stars(parse_star_selection(value))` does
  what `--star` does: an existing file is a star list, digits are a source_id to
  keep in phase 8.

### 3. Orbit

- `load_orbit_eq1(path)`: Keplerian elements (heliocentric ecliptic J2000), the
  covariance from the `COV` records turned into Cartesian AU, AU/day, and H, G from
  the `MAG` record.
- `load_orbit(id, files, epoch, horizons)`: the local `.eq1` first
  (`OrbitFiles::single_eq1` or `<elements_dir>/<id>.eq1`), then Horizons. With
  `is_offline` or `single_eq1` set, a missing `.eq1` is an error rather than a
  fallback.
- `refine_orbit(orbit, "dir/9091.rwo", config)`: differential correction on the
  observations of the `.rwo`, plus those of `dir/9091.mpc` made after the last one
  of the `.rwo`, and the Gaia FPR astrometry: `dir/9091_gaia_fpr.csv` when present,
  otherwise (default `GaiaFprSource::ARCHIVE`) the cached or downloaded file of
  `fit_gaia_fpr_file()` (`pipeline/GaiaFprObservations.hpp`); off line and not
  cached, the fit goes on without Gaia. The Gaia positions are computed at the
  photocentre (`fit_gaia_photocentre`) with `config.fit_target_diameter_km` or, when 0,
  the measured diameter of the local `allnum.db` (`GaiaTargetDiameter.hpp`):
  `LoadedOrbit::fit` says which one, or that none was found. With newer MPC or Gaia
  observations `LoadedOrbit::source` becomes `ITALOccult`; `io::MPCClient`
  (`io/MPCClient.hpp`) downloads them, with the ADES uncertainties in
  `dir/9091.rms`, and updates the observatory codes. Those uncertainties are used
  only with `AstDynConfig::fit_use_reported_uncertainties`
  (`observations/ReportedUncertainties.hpp`).
- `add_to_weight_table(table, {id, "dir/9091.mpc", since}, orbit, config)`
  (`pipeline/WeightTableUpdate.hpp`): adds to an `observations::StationWeightTable`
  the residuals, for a well-determined orbit, of the observations not counted yet;
  `AstDynEngine::orbit_residuals()` computes them as the fit does. The table file
  (`StationWeightTable::read/write`) keeps the sums, so it is updated rather than
  rebuilt; `AstDynConfig::fit_station_weight_table` makes the fit use it. It returns
  nothing when the fit is impossible or does not converge, and then the input orbit
  stays in use.

### 4. Physical data

`resolve_asteroid_physics(id, sources, horizons)` takes the first available value
from each source in turn: the asteroid-info CSV row, the measured diameters of
`~/.ioccultcalc/database/allnum.db`, H and G of the `.eq1`, then Horizons. Off line,
an unknown diameter or H, G is an error. On line, an unknown diameter becomes
100 km (`kDefaultAsteroidDiameterKm`).

### 5. Bodies and ephemerides

`BodySet` is built for a `TimeWindow`. Each `add_asteroid()` integrates the orbit
with the full force model of the session and fits Chebyshev polynomials over the
window. This is the expensive step. `add_spk_body()` reads a body from an SPK
kernel. `add_satellite()` places a satellite on its mutual orbit around a primary
already in the set. `find(id)` returns the elements, covariance and physical data
the later phases use.

### 6. Search

`find_occultations(bodies, settings, engine)` returns one `Candidate` per star occulted:
`asteroid_id`, the `catalog::Star`, and `params` with the time of closest
approach, the Besselian elements and their rates, the shadow centre, the sub-star
and sub-solar points, distances and the phase angle. `SearchSettings` (the existing
`OccultationConfig`) holds the filters applied during the search:

| Field | Default | Meaning |
|---|---|---|
| `max_mag_star` | 14 | faintest star |
| `min_mag_drop` | 0.05 | smallest magnitude drop |
| `min_duration_s` | 0 | shortest central duration |
| `min_asteroid_diameter_km`, `max_asteroid_diameter_km` | 0, 0 (off) | body size |
| `min_sun_altitude`, `filter_daylight` | −6°, on | night only |
| `min_moon_dist`, `max_moon_phase` | 5°, 1 | Moon |
| `min_object_altitude` | 10° | |
| `max_gaia_ruwe` | 99 | star astrometric quality |
| `max_shadow_distance` | 10 000 km | shadow centre from the Earth's centre |
| `obs_lat`, `obs_lon`, `max_obs_dist_km` | off | distance from a site |

### 7. Uncertainty

`apply_uncertainty(candidates, bodies, fallback, engine)` propagates each body's
covariance to the event and fills `err_major`, `err_minor`, `err_pa`,
`cross_track_uncertainty` and `nonlinearity_index`. Bodies without a covariance use
`fallback` (`read_covariance_file()`: an `.eq1`, or a plain 6×6 matrix). With
neither, the fields stay at zero and the export writes `Star+Assumed`.

### 8. Filters on the events

`filter_near_observer(candidates, lat, lon, radius_deg = 25)` keeps paths whose
centre is within a great-circle distance of a site.
`filter_observable(candidates, session.planetary_ephemeris(), limits = {})` keeps the
events with a point of the central line, within half an hour of the TCA, where the Sun
is below −12° and the star above 10° (`VisibilityLimits`); `ioccultcalc --only-observable`
uses it. `keep_star(candidates, source_id)` keeps one star.

### 9. Path

`compute_shadow_path(candidate, diameter_km, session.planetary_ephemeris())` gives the
centre line, the shadow limits, the 1σ limits and time markers, as geographic points.

#### Optional: the real shape (`pipeline/ShapeBands.hpp`)

`shape_bands(candidate, archive.shapes_of("216"), diameter_km)` gives one path
per DAMIT model and the report that goes in `OccultationEvent::shape_report`
(JSON `shape`). Rules, limits and credits: [SHAPE_MODELS.md](SHAPE_MODELS.md).

### 10. Export

- `prefetch_star_photometry(candidates)`: optional, before `to_occult_event()`. One
  Gaia archive query for the colours of all the stars, instead of one per event. It
  does nothing with a local star list or off line.
- `prefetch_star_errors(candidates)`: the same for the astrometric errors of the
  stars; call it before `OccultationLogic::apply_uncertainty()`. The pipeline's own
  `apply_uncertainty()` already does.
- `to_occult_event(candidate, elements, physics)`: the occelmnt record that Occult4
  and OccultWatcher read. The star is named by its positional designation
  (`J175336.90-214720.9`), because Occult4 does not know Gaia source_ids. The
  source_id stays in the JSON.
- `write_occelmnt_xml()`, `write_events_json()`: create the directory, then write;
  `false` when the file cannot be written (`ioccultcalc` then exits with 1). Each is
  independent of the other.
- `write_map_svg(entries, path, view, ephemeris)`: world map with one or more paths.
- `write_paths_kml(entries, path)`: the same paths as KML for Google Earth
  (`ioccultcalc --kml`).
- All four writers return `false` when the file cannot be written, also when its
  directory cannot be created; `ioccultcalc` then exits with 1.

## Threads and global state

`Session` sets four process-wide values: the planetary ephemeris provider, the
Earth orientation tables, the off-line switch, and (through `use_star_list` or `use_star_catalog`) the star
catalogue. Run one prediction chain per process, or keep all chains on the same
ephemeris and star set.

## Errors

Calls report a failure with an exception, except `write_occelmnt_xml()` and
`write_events_json()` (they return `false`), `refine_orbit()` (it returns nothing and
the input orbit stays) and `load_observatory_codes()` (it returns 0). `io::OfflineModeError` means that
network access was refused in off-line mode (`ioccultcalc` exits with code 3).
`std::runtime_error` means a missing or invalid input. `ioccultcalc` skips an
asteroid whose phase 3–5 fails and carries on with the others, except in off-line
mode.
