# Release notes (draft) — the `italoccult` fit profile

*Draft: not released, numbers from the bench of December 2026.*

## What changes

- **New default treatment of the orbit fit.** The fit now takes the Gaia FPR
  astrometry, weights the nights as JPL does (Vereš et al. 2017) with the
  station floor, debiases the star catalogues with the tables of Eggl et al.
  (2020), rejects outliers as Carpino et al. (2003) without ever rejecting a
  Gaia observation, and gives the covariance of the jackknife over groups of
  observations (station and year, TESS sector).
- **`fit.profile`** (`--fit-profile`) sets every choice at once: `italoccult`
  (default) or `legacy`, the fit of 4.2.1 with results unchanged. Each choice
  also has its own key and command-line option, which override the profile.
- **Gaia FPR downloaded by itself.** For a numbered asteroid the fit reads
  `<id>_gaia_fpr.csv` beside the `.rwo`, else the cache
  `~/.ioccultcalc/gaia_fpr`, else downloads it from the Gaia archive once.
  Off line and not cached, the fit goes on without Gaia and says so.
  A fit with Gaia observations gives an orbit of source `ITALOccult`.
- **New keys**: `diffcorr.gaia_fpr`, `diffcorr.gaia_fpr_cache`,
  `diffcorr.station_floor`, `diffcorr.station_weight_min`,
  `diffcorr.jackknife_min_groups`,
  `diffcorr.carpino_keeps_gaia`; `diffcorr.catalog_debiasing` also takes
  `eggl2020`, `fcct14` and `none`. Changed defaults: `night_weighting` jpl,
  `catalog_debiasing` eggl2020, `covariance` jackknife, `outlier_rejection`
  carpino.
- **C++ API**: `astdyn::pipeline::FitOptions` (`pipeline/FitOptions.hpp`),
  `SessionOptions::fit`, `Session::set_fit_options()`,
  `apply_fit_profile()`, `fit_gaia_fpr_file()`. Python: `FitOptions`,
  `AstDynEngine.fit_options()` / `set_fit_options()`.
- **`ioccultcalc_setup.py --debias`** installs `bias.dat` of Eggl et al.
  (2020) in `~/.ioccultcalc/debias`; without it the fit keeps FCCT14 and says
  so.
- **Fix**: the Vereš 2017 sigmas no longer replace those of the Gaia FPR
  observations (a few mas) with 1.5".

## Why

On 20 occultations of 2026 with an observed geocentric conjunction in
Occult4's archive, each orbit fitted on the observations up to the day
before the event:

| treatment, with Gaia FPR | \|cross\| median | p90 | \|along\| median | p90 | within 1σ / 2σ, cross | within 1σ / 2σ, along |
|---|---|---|---|---|---|---|
| JPL weights + floor | 1.7 km | 5.5 | 6.9 km | 20.4 | 60 / 95% | 20 / 65% |
| + Eggl 2020 | 1.6 | 5.0 | 6.4 | 20.6 | 55 / 95% | 25 / 70% |
| + Vereš, Carpino, TESS bias, groups | 1.5 | 4.7 | 6.4 | 17.2 | 60 / 95% | 35 / 65% |
| JPL weights + floor + jackknife | 1.6 | 5.4 | 6.7 | 19.6 | 80 / 95% | 70 / 95% |

Without Gaia FPR, on 8 of the same events, the median cross-track error was
19.1 km (1.0 km with it) and the along-track one 36.5 km (8.1 km).

With the new default itself (`ioccultcalc`, no option), on the 41 events of
the sample, (3930) Vasilev included: median |cross| 2.3 km (p90 8.3),
|along| 8.3 km (p90 28.9), 0.69 s in time; 80% / 98% of the events within
1σ / 2σ across the track, 80% / 95% along it; none beyond 3σ, two beyond 2σ
((116) at 2.8σ across, (161463) at 2.1σ along). (11044), beyond 4σ with
every treatment of the bench, is at 1.2σ. On the 23 events that also have the
bench's jackknife run: 1.6 / 5.7 km against 1.7 / 7.0 km (median cross /
along). On (316) Goberta the time from the chords is −0.3 and 0.0 s (−3 s
with the bench's jackknife).

## Compatibility

`fit.profile: legacy` (or `--fit-profile legacy`) gives the predictions of
4.2.1 bit for bit (checked on (9091) and (420248) against the 4.2.1 build).
The corrections of the weights that came after 4.2.1 are off in it; each has
its own key, among them the new `diffcorr.station_weight_min` (1, 0.5 in
4.2.1). Configurations that set `diffcorr.catalog_debiasing` to the
path of a `bias.dat` keep working.
