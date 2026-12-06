#!/usr/bin/env python3
"""Repeatable validation of AstDyn on frozen real data (see README.md).

Usage:
  python3 run_validation.py <path to the astdyn_validation program>

Needs ASTDYN_EPHEMERIS_PATH (de440_full.bsp) and ASTDYN_ASTEROID_SPK (sb441-n16.bsp).
Prints every comparison with its tolerance; the exit code is 0 only if all pass.
"""
import datetime
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data"
ASTEROIDS = ["9091", "1", "2", "433", "101955", "420248"]
ELEMENTS_EPOCH_MJD = 61200.0
AU_KM = 149597870.700
EARTH_RADIUS_KM = 6378.137
MAS_PER_RADIAN = 180.0 / math.pi * 3600e3
TT_MINUS_UTC_S = 69.184          # 37 leap seconds + 32.184 s, valid in 2025-2027

# Declared tolerances. Bennu: the frozen Horizons ephemeris (ORX_merged_DE424) contains the
# non-gravitational forces of the OSIRIS-REx solution, which the default force model omits.
PROPAGATION_TOLERANCE_MAS = {"101955": 3.0}
DEFAULT_PROPAGATION_TOLERANCE_MAS = 0.1
ASTDYS_ORBIT_TOLERANCE_MAS = 600.0
EVENT_TOLERANCES = {"impact_km": 0.5, "tca_s": 0.1, "velocity_km_s": 0.01}
EVENTS = [
    {"number": "9091", "gaia": "3363101199707149440", "owc": "owc_9091_20261225.xml", "sigma_km": 23.2},
    {"number": "420248", "gaia": "3381329040909932032", "owc": "owc_420248_20261225.xml", "sigma_km": 102.2},
]
EVENT_WINDOW_MJD = (61398.95, 61399.05)
SIGMA_TOLERANCE_KM = 1.0


def ephemeris_block(text):
    return text[text.index("$$SOE") + 5:text.index("$$EOE")]


def read_vectors(number):
    """Heliocentric ecliptic states of the Horizons VECTORS table, by MJD TDB."""
    block = ephemeris_block((DATA / "horizons" / f"{number}_vectors.txt").read_text())
    states = {}
    for epoch, body in re.findall(r"(\d+\.\d+) = A\.D\.[^\n]*\n([^$]*?)(?=\n\d+\.\d+ = |\Z)", block):
        values = [float(v) for v in re.findall(r"[-+]?\d\.\d+E[-+]\d+", body)]
        states[round(float(epoch) - 2400000.5, 6)] = values[:6]
    return states


def sexagesimal(hours_or_degrees, minutes, seconds):
    sign = -1.0 if hours_or_degrees.startswith("-") else 1.0
    return sign * (abs(float(hours_or_degrees)) + float(minutes) / 60 + float(seconds) / 3600)


def read_observer(number):
    """Geocentric astrometric RA, Dec (deg) and distance (AU) of the OBSERVER table, by MJD TT."""
    places = {}
    for line in ephemeris_block((DATA / "horizons" / f"{number}_observer.txt").read_text()).strip().splitlines():
        fields = line.split()
        date = datetime.datetime.strptime(f"{fields[0]} {fields[1]}", "%Y-%b-%d %H:%M:%S.%f")
        mjd = (date - datetime.datetime(1858, 11, 17)).total_seconds() / 86400
        ra = sexagesimal(fields[2], fields[3], fields[4]) * 15
        places[round(mjd, 6)] = (ra, sexagesimal(fields[5], fields[6], fields[7]), float(fields[8]))
    return places


def run_program(program, arguments, environment):
    result = subprocess.run([str(program), *arguments], capture_output=True, text=True, env=environment)
    if result.returncode != 0:
        raise RuntimeError(f"{' '.join(arguments[:3])}: {result.stderr.strip()}")
    return [line.split() for line in result.stdout.strip().splitlines()]


def state_argument(number):
    state = read_vectors(number)[ELEMENTS_EPOCH_MJD]
    return "state:" + ",".join([str(ELEMENTS_EPOCH_MJD)] + [repr(v) for v in state])


def angular_difference_mas(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * math.cos(math.radians(dec2))
    return math.hypot(dra, dec1 - dec2) * 3600e3


class Report:
    def __init__(self):
        self.failures = 0

    def check(self, label, value, tolerance, unit):
        passed = abs(value) <= tolerance
        self.failures += 0 if passed else 1
        print(f"  {label:<34} {value:>12.4f} {unit:<5} tolerance {tolerance:g} {unit:<5} {'PASS' if passed else 'FAIL'}")


def test_a_propagation(program, environment, report):
    print("Test A: propagation of the JPL state from MJD 61200 TDB, heliocentric position vs Horizons")
    for number in ASTEROIDS:
        horizons, distances = read_vectors(number), read_observer(number)
        epochs = [m for m in sorted(horizons) if m != ELEMENTS_EPOCH_MJD]
        rows = run_program(program, ["propagate", number, state_argument(number), *map(str, epochs)], environment)
        tolerance = PROPAGATION_TOLERANCE_MAS.get(number, DEFAULT_PROPAGATION_TOLERANCE_MAS)
        for mjd, row in zip(epochs, rows):
            difference_km = math.dist([float(v) for v in row[1:4]], horizons[mjd][:3]) * AU_KM
            angle_mas = difference_km / (distances[mjd][2] * AU_KM) * MAS_PER_RADIAN
            report.check(f"({number}) MJD {mjd:.0f}  {difference_km:9.4f} km", angle_mas, tolerance, "mas")


def compare_astrometric_places(program, environment, report, number, orbit, tolerance):
    horizons = read_observer(number)
    epochs = sorted(horizons)
    rows = run_program(program, ["astrometric", number, orbit, *map(str, epochs)], environment)
    for mjd, row in zip(epochs, rows):
        ra, dec, _ = horizons[mjd]
        report.check(f"({number}) MJD {mjd:.0f} TT", angular_difference_mas(float(row[1]), float(row[2]), ra, dec), tolerance, "mas")


def test_b_astrometric_place(program, environment, report):
    print("Test B: geocentric astrometric place from the JPL state vs Horizons (QUANTITIES=1)")
    for number in ASTEROIDS:
        tolerance = PROPAGATION_TOLERANCE_MAS.get(number, DEFAULT_PROPAGATION_TOLERANCE_MAS)
        compare_astrometric_places(program, environment, report, number, state_argument(number), tolerance)


def test_c_astdys_orbit(program, environment, report):
    print("Test C: astrometric place from the AstDyS .eq1 orbit vs Horizons (difference of two orbit solutions)")
    for number in ASTEROIDS:
        orbit = str(DATA / "astdys" / f"{number}.eq1")
        compare_astrometric_places(program, environment, report, number, orbit, ASTDYS_ORBIT_TOLERANCE_MAS)


def owc_event(xml_path):
    """Closest approach of the OWC Besselian elements: TCA (UT hours), impact (km), speed (km/s)."""
    xml = xml_path.read_text()
    elements = re.search(r"<Elements>(.*?)</Elements>", xml).group(1).split(",")
    reference_hours = float(elements[5])
    x, y, dx, dy, d2x, d2y, d3x, d3y = map(float, elements[6:14])
    position = lambda t: (x + dx * t + d2x * t * t + d3x * t ** 3, y + dy * t + d2y * t * t + d3y * t ** 3)
    velocity = lambda t: (dx + 2 * d2x * t + 3 * d3x * t * t, dy + 2 * d2y * t + 3 * d3y * t * t)
    t = -(x * dx + y * dy) / (dx * dx + dy * dy)
    for _ in range(20):
        (px, py), (vx, vy) = position(t), velocity(t)
        t -= (px * vx + py * vy) / (vx * vx + vy * vy + px * (2 * d2x + 6 * d3x * t) + py * (2 * d2y + 6 * d3y * t))
    return reference_hours + t, math.hypot(*position(t)) * EARTH_RADIUS_KM, math.hypot(*velocity(t)) * EARTH_RADIUS_KM / 3600


def tdb_minus_tt_s(mjd):
    g = math.radians(357.53 + 0.98560028 * (mjd - 51544.5))
    return 0.001657 * math.sin(g) + 0.000014 * math.sin(2 * g)


def ut_hours_of_day(mjd_tdb):
    mjd_utc = mjd_tdb - (TT_MINUS_UTC_S + tdb_minus_tt_s(mjd_tdb)) / 86400
    return (mjd_utc - math.floor(mjd_utc)) * 24


def run_event(program, environment, event, orbit):
    catalog = DATA / "gaia" / "event_stars.db"
    covariance = DATA / "astdys" / f"{event['number']}.eq1"
    arguments = ["event", event["number"], orbit, str(catalog), event["gaia"], *map(str, EVENT_WINDOW_MJD), str(covariance)]
    event_lines = [row for row in run_program(program, arguments, environment) if row and row[0] == "event"]
    return [float(v) for v in event_lines[0][1:]]


def test_d_events(program, environment, report):
    print("Test D: occultations of 2026-12-25 vs the OWC Besselian elements (same JPL orbit, same Gaia star)")
    for event in EVENTS:
        tca_hours, impact_km, velocity_km_s = owc_event(DATA / "owc" / event["owc"])
        jpl = run_event(program, environment, event, state_argument(event["number"]))
        astdys = run_event(program, environment, event, str(DATA / "astdys" / f"{event['number']}.eq1"))
        label = f"({event['number']})"
        report.check(f"{label} impact, JPL - OWC", jpl[1] - impact_km, EVENT_TOLERANCES["impact_km"], "km")
        report.check(f"{label} TCA, JPL - OWC", (ut_hours_of_day(jpl[0]) - tca_hours) * 3600, EVENT_TOLERANCES["tca_s"], "s")
        report.check(f"{label} shadow speed, JPL - OWC", jpl[2] - velocity_km_s, EVENT_TOLERANCES["velocity_km_s"], "km/s")
        report.check(f"{label} 1-sigma (AstDyS cov.) - report", astdys[3] - event["sigma_km"], SIGMA_TOLERANCE_KM, "km")
        report.check(f"{label} impact, AstDyS - OWC, in sigma", (astdys[1] - impact_km) / astdys[3], 1.0, "sigma")


def isolated_environment(home):
    """HOME with the frozen Gaia error cache (no network), the frozen IERS file, one thread."""
    (home / ".ioccultcalc").mkdir(parents=True)
    shutil.copy(DATA / "gaia" / "event_stars.db", home / ".ioccultcalc" / "star_errors_cache.db")
    environment = dict(os.environ, HOME=str(home), OMP_NUM_THREADS="1")
    environment["ASTDYN_EOP_FILE"] = str(DATA / "iers" / "finals2000A_2025-2027.all")
    for name in ("ASTDYN_EPHEMERIS_PATH", "ASTDYN_ASTEROID_SPK"):
        if not environment.get(name):
            sys.exit(f"{name} is not set: the validation needs DE440 and sb441-n16 (see README.md)")
    return environment


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    program, report = pathlib.Path(sys.argv[1]).resolve(), Report()
    with tempfile.TemporaryDirectory() as home:
        environment = isolated_environment(pathlib.Path(home))
        for test in (test_a_propagation, test_b_astrometric_place, test_c_astdys_orbit, test_d_events):
            test(program, environment, report)
    print(f"\n{report.failures} comparison(s) out of tolerance" if report.failures else "\nAll comparisons within tolerance")
    return 1 if report.failures else 0


if __name__ == "__main__":
    sys.exit(main())
