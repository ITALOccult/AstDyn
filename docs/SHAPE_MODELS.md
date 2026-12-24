# Shadow of the DAMIT shape models

`ioccultcalc --shape-models` adds to a prediction the shadow of the real shape
of the asteroid, from the models of [DAMIT](https://damit.cuni.cz), beside the
circular one. The option is **off** by default: without it nothing changes in
any output.

```bash
ioccultcalc --asteroid 216 --jd-start 2461401.5 --duration 95 \
    --shape-models --json-output 216.json --kml 216.kml --svg-output 216.svg
```

| Option | Configuration key | Default |
|---|---|---|
| `--shape-models` | `shape.models` | off |
| `--shape-cache <dir>` | `shape.cache_dir` | `~/.ioccultcalc/damit` |

## Which band is the main one

- **Calibrated models** (DAMIT gives their size): the band of the silhouette,
  with the DAMIT size, is the primary one; the circle stays as a reference.
- **The others** (shape without size): the circle stays primary; the silhouette
  is indicative, scaled so that its mean projected diameter is that of the
  prediction.
- Every model is written, none is chosen and nothing is averaged. With several
  calibrated models there are as many primary bands: where they disagree, that
  is how much the shape is unknown.

The rule comes from 577 real occultations (Occult archive) with a good observed
ellipse. RMS distance of the observed limb points from the profile, over the
diameter, median: silhouettes 0.047, circle 0.057. The silhouette is the better
one in 75% of the events with a calibrated model, in 59% of those with a model
from photometry alone.

## What is computed

- **Silhouette**: the projection of every triangle of the mesh on the
  fundamental plane (xi east, eta north) at the time of the event less the
  light time. The union of the triangles, not a convex hull: concave bodies
  keep their gaps in the durations.
- **Edges**: the points of the silhouette furthest from the centre on either
  side of the motion of the shadow *over the ground* (Earth rotation included).
  They are not symmetric. `left` and `right` are those of somebody moving with
  the shadow; the numbers are positive to the left.
- **Rotation**: the body turns while the shadow crosses the Earth (4.8 degrees
  in 257 s for (216) Kleopatra on 2027-01-05), so the edges are computed again
  at every step of the path.
- **Durations**: the length of the silhouette on a line parallel to the motion,
  over the speed relative to the ground at the centre of the shadow. The JSON
  gives the duration of the circle on the same basis (`circle`); the duration
  in the `event` block of the prediction is on its own basis and is untouched.
- **1-sigma lines** of a silhouette: its edges moved outwards by the
  cross-track uncertainty of the orbit.

## Limits

- **The place of the edges with respect to the orbit is not validated.** In the
  comparison with the observed occultations the centre was free: it tested the
  shape and the orientation, not where the silhouette lies around the orbit.
- **Which point is on the orbit**: the centre of the body at uniform density.
  In the 578 models used in the comparison it coincides with the DAMIT origin,
  except in models 786 ((3) Juno, 20.1 km) and 3083 ((433) Eros, 0.05 km). The
  distance is in the JSON (`centre_offset_km`). A real centre of mass can be
  elsewhere.
- **Rotation angle**: DAMIT gives no uncertainty for the period. One unit of
  its last digit is assumed, growing from the date of the model (from its epoch
  when it has none). The threshold is the rotation that changes the silhouette
  as much as a circle differs from it; beyond half of it `ioccultcalc` warns
  and the JSON says `"reliable": false`. Rotations are tried up to 90 degrees:
  when none reaches the threshold it is `null`, and the warning comes beyond 45.
  It is an estimate, not a bound.
- **Time scale**: DAMIT does not state the scale of its epochs. UTC is used, as
  in the comparison; TDB would turn a body with a 5 hour period by 1.4 degrees.
- The durations use one silhouette and one speed for the whole passage over an
  observer. The speed is that under the centre of the shadow at the closest
  approach.
- Tumbling asteroids have no such model: the circle stays, and the reason is
  printed and written in `notes`. The same for asteroids without a model and
  for unreadable files.

## Local copy and network

The first use downloads the four index tables of DAMIT (7 MB in all), then
`spin.txt` and `shape.obj` of the models of the requested asteroids only, with
a pause of at least 1.1 s between requests. When `shape.obj` cannot be had, the
original `shape.txt` is used. With `--off-line-mode` only the local copy is
read. The copy is never refreshed: delete the directory to get newer models.

## Outputs

- **JSON**: a `shape` block in the event (source, licence, citation,
  `primary_band`, `circle`, `models`, `notes`). For each model: size, spin,
  version, quality, references, `phase`, and `shadow` with the edges at the
  closest approach and along the track, the durations and the silhouette
  (`outline_xi_eta_km`, km from the centre).
- **KML and maps**: one path per model with its role in the name; the KML folder
  carries the credits.
- **Occult XML**: unchanged. Its schema has only a circular diameter.

## Credits

The models are those of DAMIT, distributed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): whoever publishes a
band made with them must cite

- Durech, J., Sidorin, V., Kaasalainen, M. 2010, *DAMIT: a database of asteroid
  models*, A&A 513, A46;
- the paper of each model, given in `references` and in the KML.

The API is `astdyn::shape` (`include/astdyn/shape/`) and
`pipeline/ShapeBands.hpp`.
