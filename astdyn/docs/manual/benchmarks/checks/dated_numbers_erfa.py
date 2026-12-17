"""Compares dated_numbers tdb / tai output with ERFA (pyerfa).
usage: python dated_numbers_erfa.py tdb.txt tai.txt"""
import sys
import erfa

def tdb_diff(path):
    worst = 0.0
    for line in open(path):
        mjd, astdyn_s = line.split()
        # geocentre: ut fraction 0, observer at the geocentre
        erfa_s = erfa.dtdb(2400000.5, float(mjd), 0.0, 0.0, 0.0, 0.0)
        worst = max(worst, abs(float(astdyn_s) - erfa_s))
    print(f"TDB-TT: max |AstDyn - eraDtdb| over MJD 40000-70000 = {worst:.3e} s")

def tai_diff(path):
    worst = 0.0
    for line in open(path):
        mjd, astdyn_s = map(float, line.split())
        y, m, d, f = erfa.jd2cal(2400000.5, mjd)
        worst = max(worst, abs(astdyn_s - erfa.dat(y, m, d, f)))
    print(f"TAI-UTC: max |AstDyn - eraDat| over MJD 37300-41317 = {worst:.3e} s")

tdb_diff(sys.argv[1])
tai_diff(sys.argv[2])
