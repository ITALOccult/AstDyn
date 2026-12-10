"""Frozen data, references and tolerances of the AstDyn validation."""
import datetime
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data"
ASTEROIDS = ["9091", "1", "2", "433", "101955", "420248"]
ELEMENTS_EPOCH_MJD = 61200.0
AU_KM = 149597870.700
EARTH_RADIUS_KM = 6378.137
MAS_PER_RADIAN = 180.0 / math.pi * 3600e3
MAS_PER_DEGREE = 3600e3
TT_MINUS_UTC_S = 69.184          # 37 leap seconds + 32.184 s, 2025-2027

# Horizons tables.
EPHEMERIS_START = "$$SOE"
EPHEMERIS_END = "$$EOE"
JD_MINUS_MJD = 2400000.5
MJD_DECIMALS = 6
STATE_SIZE = 6
POSITION = slice(0, 3)
PROGRAM_POSITION_COLUMNS = slice(1, 4)
OBSERVER_RA = slice(0, 3)
OBSERVER_DEC = slice(3, 6)
OBSERVER_DISTANCE = 6
MJD_ZERO = datetime.datetime(1858, 11, 17)
MINUTES_PER_UNIT = 60
SECONDS_PER_UNIT = 3600
DEGREES_PER_HOUR = 15
SECONDS_PER_DAY = 86400
SECONDS_PER_HOUR = 3600
HOURS_PER_DAY = 24

COMMAND_WORDS_IN_ERRORS = 3

# Declared tolerances. Bennu: the frozen Horizons ephemeris
# (ORX_merged_DE424) contains the non-gravitational forces of the
# OSIRIS-REx solution, which the default force model omits.
PROPAGATION_TOLERANCE_MAS = {"101955": 3.0}
DEFAULT_PROPAGATION_TOLERANCE_MAS = 0.1
ASTDYS_ORBIT_TOLERANCE_MAS = 600.0
EVENT_TOLERANCES = {"impact_km": 0.5, "tca_s": 0.1, "velocity_km_s": 0.01}
EVENTS = [
    {"number": "9091", "gaia": "3363101199707149440",
     "owc": "owc_9091_20261225.xml", "sigma_km": 23.2},
    {"number": "420248", "gaia": "3381329040909932032",
     "owc": "owc_420248_20261225.xml", "sigma_km": 102.2},
]
EVENT_WINDOW_MJD = (61398.95, 61399.05)
SIGMA_TOLERANCE_KM = 1.0

# OWC Besselian elements: reference hour, then x, dx, d2x, d3x per axis.
OWC_REFERENCE_HOUR_FIELD = 5
OWC_POLYNOMIAL_FIELDS = slice(6, 14)
OWC_X_COEFFICIENTS = slice(0, 8, 2)
OWC_Y_COEFFICIENTS = slice(1, 8, 2)
CUBE_POWER = 3
CUBIC_CURVATURE_FACTOR = 6
NEWTON_ITERATIONS = 20

# TDB - TT, two-term series (s), mean anomaly of the Earth in degrees.
TDB_ANOMALY_AT_J2000_DEG = 357.53
TDB_ANOMALY_RATE_DEG_DAY = 0.98560028
J2000_MJD = 51544.5
TDB_FIRST_TERM_S = 0.001657
TDB_SECOND_TERM_S = 0.000014

EVENT_RESULT_FIELDS = slice(1, None)
