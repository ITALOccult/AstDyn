#!/usr/bin/env python3
"""Download, once, the JPL Horizons tables that the validation compares against.

The answers are stored verbatim in validation/data/horizons/ and committed: the
validation then runs offline on the same frozen data. Running this script again
replaces them with Horizons' current solution, which may differ (the solution
number, JPL#nn, is written in each file).

Tables, for each asteroid:
  <n>_vectors.txt   heliocentric state, ecliptic J2000 (ICRF), AU and AU/day, TDB
  <n>_observer.txt  geocentric astrometric RA/Dec (QUANTITIES=1,20), TT
"""
import pathlib
import sys
import urllib.parse
import urllib.request

ASTEROIDS = ["9091", "1", "2", "433", "101955", "420248"]
EPOCHS_MJD = [61020, 61110, 61140, 61170, 61200, 61230, 61260, 61290, 61380]
API_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"
MJD_TO_JD = 2400000.5


def epoch_list():
    return " ".join(f"{mjd + MJD_TO_JD:.1f}" for mjd in EPOCHS_MJD)


def vectors_query(number):
    return {"COMMAND": f"'{number};'", "EPHEM_TYPE": "'VECTORS'", "CENTER": "'500@10'",
            "REF_PLANE": "'ECLIPTIC'", "REF_SYSTEM": "'ICRF'", "OUT_UNITS": "'AU-D'",
            "VEC_TABLE": "'2'", "VEC_CORR": "'NONE'", "CSV_FORMAT": "'NO'"}


def observer_query(number):
    return {"COMMAND": f"'{number};'", "EPHEM_TYPE": "'OBSERVER'", "CENTER": "'500@399'",
            "QUANTITIES": "'1,20'", "EXTRA_PREC": "'YES'", "TIME_TYPE": "'TT'"}


def download(query):
    query.update({"format": "text", "OBJ_DATA": "'NO'", "MAKE_EPHEM": "'YES'", "TLIST": f"'{epoch_list()}'"})
    url = API_URL + "?" + urllib.parse.urlencode(query)
    with urllib.request.urlopen(url, timeout=120) as response:
        text = response.read().decode()
    if "$$SOE" not in text:
        raise RuntimeError(f"Horizons answer without ephemeris:\n{text[:400]}")
    return text


def main(output_directory):
    output_directory.mkdir(parents=True, exist_ok=True)
    for number in ASTEROIDS:
        (output_directory / f"{number}_vectors.txt").write_text(download(vectors_query(number)))
        (output_directory / f"{number}_observer.txt").write_text(download(observer_query(number)))
        print(f"{number}: done")


if __name__ == "__main__":
    default_directory = pathlib.Path(__file__).resolve().parent.parent / "data" / "horizons"
    main(pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else default_directory)
