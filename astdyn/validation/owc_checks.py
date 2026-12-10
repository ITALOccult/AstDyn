"""Test D: occultations of 2026-12-25 vs the OWC Besselian elements."""
import collections
import math
import re

from horizons_tables import state_argument
from validation_constants import (
    CUBE_POWER, CUBIC_CURVATURE_FACTOR, DATA, EARTH_RADIUS_KM, EVENTS,
    EVENT_RESULT_FIELDS, EVENT_TOLERANCES, EVENT_WINDOW_MJD, HOURS_PER_DAY,
    J2000_MJD, NEWTON_ITERATIONS, OWC_POLYNOMIAL_FIELDS,
    OWC_REFERENCE_HOUR_FIELD, OWC_X_COEFFICIENTS, OWC_Y_COEFFICIENTS,
    SECONDS_PER_DAY, SECONDS_PER_HOUR, SIGMA_TOLERANCE_KM,
    TDB_ANOMALY_AT_J2000_DEG, TDB_ANOMALY_RATE_DEG_DAY, TDB_FIRST_TERM_S,
    TDB_SECOND_TERM_S, TT_MINUS_UTC_S)

OwcEvent = collections.namedtuple(
    "OwcEvent", "tca_hours impact_km velocity_km_s")
EventResult = collections.namedtuple(
    "EventResult", "tca_mjd impact_km velocity_km_s sigma_km")


class AxisPolynomial:
    """Cubic of one Besselian coordinate in hours from the reference."""

    def __init__(self, coefficients):
        self.c0, self.c1, self.c2, self.c3 = coefficients

    def value(self, t):
        """Coordinate at t (Earth radii)."""
        return (self.c0 + self.c1 * t + self.c2 * t * t
                + self.c3 * t ** CUBE_POWER)

    def rate(self, t):
        """First derivative at t (Earth radii per hour)."""
        return self.c1 + 2 * self.c2 * t + CUBE_POWER * self.c3 * t * t

    def curvature(self, t):
        """Second derivative at t."""
        return 2 * self.c2 + CUBIC_CURVATURE_FACTOR * self.c3 * t


class BesselianPath:
    """Shadow axis on the fundamental plane, from the OWC elements."""

    def __init__(self, coefficients):
        self.x = AxisPolynomial(coefficients[OWC_X_COEFFICIENTS])
        self.y = AxisPolynomial(coefficients[OWC_Y_COEFFICIENTS])

    def position(self, t):
        """(x, y) at t."""
        return self.x.value(t), self.y.value(t)

    def velocity(self, t):
        """(dx/dt, dy/dt) at t."""
        return self.x.rate(t), self.y.rate(t)

    def newton_step(self, t):
        """Change of t towards the minimum distance from the centre."""
        (px, py), (vx, vy) = self.position(t), self.velocity(t)
        return (px * vx + py * vy) / (vx * vx + vy * vy
                                      + px * self.x.curvature(t)
                                      + py * self.y.curvature(t))

    def closest_time(self):
        """Hours from the reference to the closest approach."""
        x, y = self.x, self.y
        t = -(x.c0 * x.c1 + y.c0 * y.c1) / (x.c1 * x.c1 + y.c1 * y.c1)
        for _ in range(NEWTON_ITERATIONS):
            t -= self.newton_step(t)
        return t


def owc_event(xml_path):
    """Closest approach of the OWC Besselian elements: TCA (UT hours),
    impact (km), speed (km/s)."""
    xml = xml_path.read_text()
    elements = re.search(r"<Elements>(.*?)</Elements>", xml).group(1)
    fields = elements.split(",")
    reference_hours = float(fields[OWC_REFERENCE_HOUR_FIELD])
    path = BesselianPath(
        [float(v) for v in fields[OWC_POLYNOMIAL_FIELDS]])
    t = path.closest_time()
    return OwcEvent(
        reference_hours + t,
        math.hypot(*path.position(t)) * EARTH_RADIUS_KM,
        math.hypot(*path.velocity(t)) * EARTH_RADIUS_KM / SECONDS_PER_HOUR)


def tdb_minus_tt_s(mjd):
    """TDB - TT (s), two-term series."""
    g = math.radians(TDB_ANOMALY_AT_J2000_DEG
                     + TDB_ANOMALY_RATE_DEG_DAY * (mjd - J2000_MJD))
    return (TDB_FIRST_TERM_S * math.sin(g)
            + TDB_SECOND_TERM_S * math.sin(2 * g))


def ut_hours_of_day(mjd_tdb):
    """UTC hour of the day of an MJD TDB."""
    mjd_utc = mjd_tdb - (TT_MINUS_UTC_S + tdb_minus_tt_s(mjd_tdb)) \
        / SECONDS_PER_DAY
    return (mjd_utc - math.floor(mjd_utc)) * HOURS_PER_DAY


def run_event(session, event, orbit):
    """The program's event line for one star and orbit."""
    catalog = DATA / "gaia" / "event_stars.db"
    covariance = DATA / "astdys" / f"{event['number']}.eq1"
    arguments = ["event", event["number"], orbit, str(catalog),
                 event["gaia"], *map(str, EVENT_WINDOW_MJD), str(covariance)]
    event_lines = [row for row in session.rows(arguments)
                   if row and row[0] == "event"]
    return EventResult(
        *[float(v) for v in event_lines[0][EVENT_RESULT_FIELDS]])


def check_event(session, event):
    """Compares one event computed from the JPL and AstDyS orbits."""
    owc = owc_event(DATA / "owc" / event["owc"])
    jpl = run_event(session, event, state_argument(event["number"]))
    astdys = run_event(session, event,
                       str(DATA / "astdys" / f"{event['number']}.eq1"))
    label = f"({event['number']})"
    check = session.report.check
    check(f"{label} impact, JPL - OWC", jpl.impact_km - owc.impact_km,
          EVENT_TOLERANCES["impact_km"], "km")
    check(f"{label} TCA, JPL - OWC",
          (ut_hours_of_day(jpl.tca_mjd) - owc.tca_hours) * SECONDS_PER_HOUR,
          EVENT_TOLERANCES["tca_s"], "s")
    check(f"{label} shadow speed, JPL - OWC",
          jpl.velocity_km_s - owc.velocity_km_s,
          EVENT_TOLERANCES["velocity_km_s"], "km/s")
    check(f"{label} 1-sigma (AstDyS cov.) - report",
          astdys.sigma_km - event["sigma_km"], SIGMA_TOLERANCE_KM, "km")
    check(f"{label} impact, AstDyS - OWC, in sigma",
          (astdys.impact_km - owc.impact_km) / astdys.sigma_km, 1.0, "sigma")


def test_d_events(session):
    """Test D: occultations vs the OWC Besselian elements."""
    print("Test D: occultations of 2026-12-25 vs the OWC Besselian elements"
          " (same JPL orbit, same Gaia star)")
    for event in EVENTS:
        check_event(session, event)
