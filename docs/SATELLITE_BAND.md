# Satellite search band for Gaia DR4 binary candidates

`satellite_band` tells occultation observers how far from the primary's central
line the satellite of a Gaia DR4 binary candidate can pass, and where to place a
given number of chords to cover that band best.

It is a first version, command line only, built on the library module
`astdyn/astrometry/SatelliteSearchRegion.hpp`.

## What Gaia DR4 provides, and what it does not

Gaia DR4 searched the orbit-fit residuals of the asteroids for a periodic wobble
of the photocentre and lists **718 candidates** (719 rows of
`gaiadr4.astrometric_satellite_phys_model`, counted on 2026-12-06). For each one
it gives:

- the pole of the primary, with the mutual orbit **assumed** in its equatorial plane;
- the satellite separation in primary radii, as two intervals (mean and sigma of a
  Monte Carlo);
- the size ratio for each interval.

225 of the 719 rows have no pole: their samples get a random orbit plane.

`gaiadr4.astrometric_satellite_detections` adds, per window of at most 10 days, the
wobble period and amplitude and the primary radius Gaia assumed.

DR4 does **not** give the orbital phase. Years separate the Gaia data (2014-2020)
from an event, and carrying the phase that far would need the period to about a
second. So the result is a band, not a point.

## Method

For each Monte Carlo sample:

1. pick a DR4 model (weighted by its `weight` column) and one of its two intervals;
2. draw the separation from that interval, optionally widened (`--sigma-scale`);
3. take the orbit plane as the primary's equator, or, for a share of the samples
   (`--isotropic-fraction`, default 0.25), a random plane: about one radar binary in
   four has a satellite off the equator (Margot et al. 2015);
4. draw the phase uniformly and project the position onto the fundamental plane of
   the event (east, north), then onto the direction across the track.

The output gives the 68% and 95% half-widths of the band across the track. It also
gives the chords chosen greedily to cover the most samples. Each chord is as wide
as the band where the satellite's chord is longer than `--min-chord-km` (default
0.34 km, the Fresnel scale that Lallemand et al. 2026 quote).

With a known orbit plane the satellite crowds towards the edges of the band, so
the recommended chords are not evenly spaced.

The DR4 size solution is two-valued (a small satellite or a large one), so the
output gives the band for all samples and then for each size solution apart, with
the satellite's central-chord duration (diameter / shadow speed) for each.
The 1-sigma cross-track uncertainty of the primary's own path is read from the
event (`errors.path_widths` times the diameter, written by ioccultcalc when the
orbit has a covariance) or given with `--primary-sigma-km`. When it is zero the
tool warns and the band is relative to the predicted central line.
The output also gives the probability covered by 5, 10, 20 and 30 stations, to
decide how many observers to ask for. `--sigma-scale` is 2 by default, after the
Arecibo validation below; pass 1 for the DR4 sigma as published.
Recommended chords never overlap: each new chord is placed in the best window
that does not cross one already chosen.

## Usage

```bash
# 1. Download the DR4 model of the candidate (here (4337) Arecibo)
scarica_gaia_satelliti.py 4337 --cartella data/

# 2. Find the events with ioccultcalc, in JSON
ioccultcalc --asteroid 4337 --jd-start 2461400.5 --duration 30 --json-output events.json

# 3. Build the band for one event
satellite_band --models data/4337_gaia_dr4_satellite.csv --events events.json \
               --event-index 0 --radius-km 9.873 --stations 10 --json-output band.json
```

`--radius-km` defaults to half the diameter in the event; the radius Gaia used is the
`radius` column of the detections file.

## Validation on real data

(4337) Arecibo is the only DR4 candidate whose mutual orbit is published:
a = 46.8 km, from Gaia astrometry plus two occultations (Liu et al. 2024, A&A 688,
L23). DR4 gives a primary radius of 9.873 km and separations of 7.85 ± 1.32 and
8.45 ± 1.58 radii, that is 77.5 and 83.4 km.

The real separation (4.74 radii) lies **2.4 sigma below** both DR4 intervals. With
the DR4 sigma, only 0.9% of the samples have an orbit that small. With
`--sigma-scale 2`, 12% do. The DR4 wobble period, 35.4 ± 2.6 h, is consistent
with the orbital period of 32.97 h.

So on the one case we can check, the DR4 separation is too large by a factor of
about 1.7. Until more cases are checked, widen the band with `--sigma-scale 2`,
and do not leave the area near the primary without observers.

The unit tests (`tests/test_satellite_search_region.cpp`) check the geometry exactly:

- a face-on orbit projects onto its radius;
- an edge-on orbit across the track gives P(|x| > a/2) = 2/3;
- an isotropic plane gives P(|x| > a/2) = 1/2.

They also pin the Arecibo figures above, using the DR4 row frozen in
`tests/data/gaia_dr4_satellite_4337.csv`.

## Limits

- The orbit is circular; eccentric orbits are not sampled.
- The phase is unknown by construction.
- The primary's path uncertainty is included only when ioccultcalc ran with an
  orbit covariance (or `--primary-sigma-km` is given).
- One validation case only.

## Sources

- Gaia DR4 data model, chapter 25.11 (astrometric_satellite_phys_model,
  astrometric_satellite_detections) and 25.16 (sso_observation, sso_source).
- Liberato et al. 2024, A&A 688, A50; Liberato et al. 2026, A&A 711, A299.
- Liu, Hestroffer, Desmars, David 2024, A&A 688, L23 ((4337) Arecibo).
- Lallemand et al. 2026, arXiv:2606.13353.
- Margot et al. 2015, Asteroids IV (arXiv:1504.00034).
