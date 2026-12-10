"""Tests A, B and C: propagation and astrometric places vs Horizons."""
import collections
import math

from horizons_tables import read_observer, read_vectors, state_argument
from validation_constants import (
    ASTDYS_ORBIT_TOLERANCE_MAS, ASTEROIDS, AU_KM, DATA,
    DEFAULT_PROPAGATION_TOLERANCE_MAS, ELEMENTS_EPOCH_MJD, MAS_PER_DEGREE,
    MAS_PER_RADIAN, POSITION, PROGRAM_POSITION_COLUMNS,
    PROPAGATION_TOLERANCE_MAS)

PropagationReference = collections.namedtuple(
    "PropagationReference", "mjd state distance_au")
AstrometricCase = collections.namedtuple(
    "AstrometricCase", "number orbit tolerance_mas")


def propagation_tolerance_mas(number):
    """Declared tolerance of the asteroid against the JPL ephemeris."""
    return PROPAGATION_TOLERANCE_MAS.get(
        number, DEFAULT_PROPAGATION_TOLERANCE_MAS)


def propagation_references(number):
    """Horizons states and distances after the elements epoch."""
    horizons, distances = read_vectors(number), read_observer(number)
    epochs = [m for m in sorted(horizons) if m != ELEMENTS_EPOCH_MJD]
    return [PropagationReference(m, horizons[m], distances[m][2])
            for m in epochs]


def propagation_check(number, reference, row):
    """Label and angular error (mas) of one propagated position."""
    position = [float(v) for v in row[PROGRAM_POSITION_COLUMNS]]
    difference_km = math.dist(position, reference.state[POSITION]) * AU_KM
    angle_mas = (difference_km / (reference.distance_au * AU_KM)
                 * MAS_PER_RADIAN)
    label = f"({number}) MJD {reference.mjd:.0f}  {difference_km:9.4f} km"
    return label, angle_mas


def check_propagation(session, number):
    """Compares the propagated positions of one asteroid."""
    references = propagation_references(number)
    rows = session.rows(["propagate", number, state_argument(number),
                         *(str(r.mjd) for r in references)])
    tolerance = propagation_tolerance_mas(number)
    for reference, row in zip(references, rows):
        session.report.check(*propagation_check(number, reference, row),
                             tolerance, "mas")


def test_a_propagation(session):
    """Test A: JPL state propagated by AstDyn vs Horizons positions."""
    print("Test A: propagation of the JPL state from MJD 61200 TDB,"
          " heliocentric position vs Horizons")
    for number in ASTEROIDS:
        check_propagation(session, number)


def angular_difference_mas(ra1, dec1, ra2, dec2):
    """Angular distance (mas) between two nearby places in degrees."""
    dra = (ra1 - ra2) * math.cos(math.radians(dec2))
    return math.hypot(dra, dec1 - dec2) * MAS_PER_DEGREE


def place_difference_mas(row, place):
    """Distance (mas) of the program's RA/Dec from a Horizons place."""
    ra, dec, _ = place
    return angular_difference_mas(float(row[1]), float(row[2]), ra, dec)


def compare_astrometric_places(session, case):
    """Compares the astrometric places of one asteroid and orbit."""
    horizons = read_observer(case.number)
    epochs = sorted(horizons)
    rows = session.rows(["astrometric", case.number, case.orbit,
                         *map(str, epochs)])
    for mjd, row in zip(epochs, rows):
        session.report.check(f"({case.number}) MJD {mjd:.0f} TT",
                             place_difference_mas(row, horizons[mjd]),
                             case.tolerance_mas, "mas")


def test_b_astrometric_place(session):
    """Test B: astrometric place from the JPL state vs Horizons."""
    print("Test B: geocentric astrometric place from the JPL state"
          " vs Horizons (QUANTITIES=1)")
    for number in ASTEROIDS:
        compare_astrometric_places(session, AstrometricCase(
            number, state_argument(number),
            propagation_tolerance_mas(number)))


def test_c_astdys_orbit(session):
    """Test C: astrometric place from the AstDyS orbit vs Horizons."""
    print("Test C: astrometric place from the AstDyS .eq1 orbit vs Horizons"
          " (difference of two orbit solutions)")
    for number in ASTEROIDS:
        orbit = str(DATA / "astdys" / f"{number}.eq1")
        compare_astrometric_places(session, AstrometricCase(
            number, orbit, ASTDYS_ORBIT_TOLERANCE_MAS))
