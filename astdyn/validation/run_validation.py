#!/usr/bin/env python3
"""Repeatable validation of AstDyn on frozen real data (see README.md).

Usage:
  python3 run_validation.py <path to the astdyn_validation program>

Needs ASTDYN_EPHEMERIS_PATH (de440_full.bsp) and ASTDYN_ASTEROID_SPK
(sb441-n16.bsp). Prints every comparison with its tolerance; the exit code
is 0 only if all pass.
"""
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

from horizons_checks import (
    test_a_propagation, test_b_astrometric_place, test_c_astdys_orbit)
from owc_checks import test_d_events
from validation_constants import COMMAND_WORDS_IN_ERRORS, DATA

TESTS = (test_a_propagation, test_b_astrometric_place, test_c_astdys_orbit,
         test_d_events)
REQUIRED_EPHEMERIDES = ("ASTDYN_EPHEMERIS_PATH", "ASTDYN_ASTEROID_SPK")
MISSING_EPHEMERIS = ("{} is not set: the validation needs DE440 and"
                     " sb441-n16 (see README.md)")
ROW_FORMAT = "  {:<34} {:>12.4f} {:<5} tolerance {:g} {:<5} {}"


class Report:
    """Prints each comparison and counts those out of tolerance."""

    def __init__(self):
        self.failures = 0

    def check(self, label, value, tolerance, unit):
        """Prints one comparison and records whether it passed."""
        passed = abs(value) <= tolerance
        self.failures += 0 if passed else 1
        print(ROW_FORMAT.format(label, value, unit, tolerance, unit,
                                "PASS" if passed else "FAIL"))


class Session:
    """The validation program, its environment and the report."""

    def __init__(self, program, environment, report):
        self.program = program
        self.environment = environment
        self.report = report

    def rows(self, arguments):
        """Runs the program and returns its output split in rows."""
        result = subprocess.run([str(self.program), *arguments],
                                capture_output=True, text=True,
                                env=self.environment)
        if result.returncode != 0:
            command = " ".join(arguments[:COMMAND_WORDS_IN_ERRORS])
            raise RuntimeError(f"{command}: {result.stderr.strip()}")
        return [line.split() for line in result.stdout.strip().splitlines()]


def isolated_environment(home):
    """HOME with the frozen Gaia error cache (no network), the frozen IERS
    file, one thread."""
    (home / ".ioccultcalc").mkdir(parents=True)
    shutil.copy(DATA / "gaia" / "event_stars.db",
                home / ".ioccultcalc" / "star_errors_cache.db")
    environment = dict(os.environ, HOME=str(home), OMP_NUM_THREADS="1")
    environment["ASTDYN_EOP_FILE"] = str(
        DATA / "iers" / "finals2000A_2025-2027.all")
    for name in REQUIRED_EPHEMERIDES:
        if not environment.get(name):
            sys.exit(MISSING_EPHEMERIS.format(name))
    return environment


def main():
    """Runs tests A-D and returns 0 only if every comparison passes."""
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    program, report = pathlib.Path(sys.argv[1]).resolve(), Report()
    with tempfile.TemporaryDirectory() as home:
        session = Session(program, isolated_environment(pathlib.Path(home)),
                          report)
        for test in TESTS:
            test(session)
    if report.failures:
        print(f"\n{report.failures} comparison(s) out of tolerance")
    else:
        print("\nAll comparisons within tolerance")
    return 1 if report.failures else 0


if __name__ == "__main__":
    sys.exit(main())
