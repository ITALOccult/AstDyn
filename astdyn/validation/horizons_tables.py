"""Frozen JPL Horizons tables (VECTORS and OBSERVER) of the validation."""
import datetime
import re

from validation_constants import (
    DATA, DEGREES_PER_HOUR, ELEMENTS_EPOCH_MJD, EPHEMERIS_END, EPHEMERIS_START,
    JD_MINUS_MJD, MINUTES_PER_UNIT, MJD_DECIMALS, MJD_ZERO, OBSERVER_DEC,
    OBSERVER_DISTANCE, OBSERVER_RA, SECONDS_PER_DAY, SECONDS_PER_UNIT,
    STATE_SIZE)

VECTOR_RECORD = (r"(\d+\.\d+) = A\.D\.[^\n]*\n([^$]*?)"
                 r"(?=\n\d+\.\d+ = |\Z)")
VECTOR_VALUE = r"[-+]?\d\.\d+E[-+]\d+"


def ephemeris_block(text):
    """Text between the $$SOE and $$EOE markers of a Horizons table."""
    start = text.index(EPHEMERIS_START) + len(EPHEMERIS_START)
    return text[start:text.index(EPHEMERIS_END)]


def vector_record(epoch, body):
    """MJD TDB and state (AU, AU/day) of one VECTORS record."""
    values = [float(v) for v in re.findall(VECTOR_VALUE, body)]
    return round(float(epoch) - JD_MINUS_MJD, MJD_DECIMALS), \
        values[:STATE_SIZE]


def read_vectors(number):
    """Heliocentric ecliptic states of the VECTORS table, by MJD TDB."""
    path = DATA / "horizons" / f"{number}_vectors.txt"
    block = ephemeris_block(path.read_text())
    return dict(vector_record(epoch, body)
                for epoch, body in re.findall(VECTOR_RECORD, block))


def sexagesimal(hours_or_degrees, minutes, seconds):
    """Signed value of a sexagesimal triple."""
    sign = -1.0 if hours_or_degrees.startswith("-") else 1.0
    return sign * (abs(float(hours_or_degrees))
                   + float(minutes) / MINUTES_PER_UNIT
                   + float(seconds) / SECONDS_PER_UNIT)


def observer_mjd(day, clock):
    """MJD of the date and time columns of an OBSERVER row."""
    date = datetime.datetime.strptime(f"{day} {clock}",
                                      "%Y-%b-%d %H:%M:%S.%f")
    return (date - MJD_ZERO).total_seconds() / SECONDS_PER_DAY


def sky_place(columns):
    """(RA deg, Dec deg, distance AU) of the columns after the time."""
    ra = sexagesimal(*columns[OBSERVER_RA]) * DEGREES_PER_HOUR
    return (ra, sexagesimal(*columns[OBSERVER_DEC]),
            float(columns[OBSERVER_DISTANCE]))


def observer_place(line):
    """MJD TT and (RA deg, Dec deg, distance AU) of one OBSERVER row."""
    day, clock, *columns = line.split()
    mjd = observer_mjd(day, clock)
    return round(mjd, MJD_DECIMALS), sky_place(columns)


def read_observer(number):
    """Geocentric astrometric RA, Dec (deg) and distance (AU), by MJD TT."""
    path = DATA / "horizons" / f"{number}_observer.txt"
    lines = ephemeris_block(path.read_text()).strip().splitlines()
    return dict(observer_place(line) for line in lines)


def state_argument(number):
    """Program argument with the Horizons state at the elements epoch."""
    state = read_vectors(number)[ELEMENTS_EPOCH_MJD]
    values = [str(ELEMENTS_EPOCH_MJD)] + [repr(v) for v in state]
    return "state:" + ",".join(values)
