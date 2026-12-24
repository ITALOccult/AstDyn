# Where to put the observers

`station_planner` takes one event found by `ioccultcalc`, the uncertainty of the
path, the size of the asteroid and the stations available, and finds the
positions that make the wanted chords most likely. It also handles a satellite.

Library modules: `astdyn/astrometry/StationPlan.hpp` (the plan) and
`astdyn/astrometry/ShadowTrack.hpp` (from an offset across the track to a place
on the ground, and back).

## The question it answers

"I have N mobile stations, and perhaps some observers who cannot move. Each one
works with probability p. Where do I put the mobile ones so that I am most likely
to get **at least k chords of the asteroid and at least m of the satellite**?"

It prints the positions, the probability of the goal, the probability for other
numbers of stations (how many observers to ask for), and the odds of each station
alone.

## Method

1. Only the offset across the track matters. The program draws random states of
   the system (`--samples`): the error of the path, the diameter, and for the
   satellite its offset from the primary and its diameter. An error of the path
   moves both bodies together.
2. A station records a body when the chord at its offset is longer than
   `--min-chord-km`, and its sky is clear (`--clear-probability`).
3. In each state the numbers of chords of the two bodies have an exact joint
   distribution over clear and cloudy stations. The average over the states is
   the probability of the goal.
4. The stations are placed one by one where they help most, then moved one at a
   time, and all together, until no move helps.
5. The probabilities printed are measured on other random states, ten times as
   many, so they are not flattered by the search.

## Usage

```bash
# The .eq1 file (AstDyS) gives the covariance, hence the error of the path
ioccultcalc --asteroid 4337 --eq1 4337.eq1 --jd-start 2461496.9 --duration 0.2 \
            --json-output events.json

# Three chords of the asteroid with six stations, 70% of clear sky each
station_planner --events events.json --stations 6 --goal-primary 3 \
                --clear-probability 0.7 --longitudes -117.0 --kml-output stations.kml

# The same, and at least one chord of a satellite 8.2 +/- 2.9 km to the right
station_planner --events events.json --stations 8 --goal-primary 3 --goal-satellite 1 \
                --satellite-offset-km -8.2 --satellite-sigma-km 2.9 \
                --satellite-diameter-km 11 --clear-probability 0.7 --sites sites.csv
```

| Option | Meaning |
|---|---|
| `--diameter-km`, `--diameter-sigma-km` | Size of the asteroid; by default the event's, with no uncertainty |
| `--primary-sigma-km` | 1-sigma cross-track error of the path; by default from the event (`errors.path_widths` times the diameter). Without either the program stops |
| `--primary-offset-km` | Expected shift from the predicted line |
| `--satellite-offset-km`, `--satellite-sigma-km` | Satellite from the primary, across the track, when its orbit is known |
| `--satellite-diameter-km`, `--satellite-diameter-sigma-km` | Its size |
| `--satellite-models` | Gaia DR4 models (as for `satellite_band`), when the orbit is not known |
| `--sites` | Observers who do not move, CSV: `name,latitude,longitude[,height_m[,clear_probability]]`. Lines starting with `#` are skipped |
| `--min-separation-km` | Smallest distance between a mobile station and any other; by default a tenth of the smallest body |
| `--longitudes` | Print where each line crosses these meridians, with the UT |
| `--ground-height-m` | Height of the ground for the printed places and the KML |

The event is the first of the JSON file unless `--event-index` says otherwise.
Without a covariance (`--eq1`, or the fit) the error of the path in the event is
zero: `--primary-sigma-km` is then needed, or the program stops.

Offsets are positive to the left of the shadow motion, as in `satellite_band`.

**Height of the ground.** The lower the star, the more the height moves the
chord. Give the height of the real place: with the star at 33 degrees, 1000 m
shift the shadow by 1.5 km on the ground, part of it across the track.

**Separation.** Chords close together count as separate chords but say little
about the size. To measure a diameter, ask for a separation of a fifth or a
quarter of it.

## Checks

`tests/test_station_plan.cpp`: closed forms of the normal distribution for one
station and for a fence of stations; the probability against the enumeration of
all the skies; the plan against an exhaustive search with three stations, for six
goals. `tests/test_shadow_track.cpp`: places, times and star altitudes against a
separate program based on astropy, for (4337) Arecibo on 2027-04-01.

## Limits

- The probabilities are as good as the uncertainties given. An orbit error that
  the covariance does not describe is not seen.
- Clouds are independent between stations. Real clouds cover neighbours together:
  the true probability of a goal with several chords is different, usually
  lower when the stations are close.
- The search finds a local optimum, not a proven best one.
- Bodies are circles, also when the event carries the DAMIT silhouettes of
  `ioccultcalc --shape-models`; errors are normal. A satellite is given by its offset
  across the track only.
- The random draws depend on the C++ standard library: the same seed gives
  slightly different plans on macOS and Linux.
- Roads, borders and access are not considered: choose the place along the line.
