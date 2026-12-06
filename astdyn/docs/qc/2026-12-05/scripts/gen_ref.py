"""Riferimenti ERFA per il confronto prima/dopo: c2i06a (senza moto polare)
e c2t06a con x_p, y_p dal file IERS finals2000A.all del 2026-12-03."""
import erfa, sys
finals = {}
for line in open(sys.argv[1]):
    try:
        mjd = float(line[7:15]); xp = float(line[18:27]); yp = float(line[37:46]); dut1 = float(line[58:68])
    except ValueError:
        continue
    finals[mjd] = (xp, yp, dut1)
leap = 37.0
for mjd in list(range(60676, 61400, 30)) + [61399]:
    xp, yp, dut1 = finals[mjd]
    jd_utc = 2400000.5 + mjd
    jd_tt = jd_utc + (leap + 32.184) / 86400.0
    jd_ut1 = jd_utc + dut1 / 86400.0
    c2i = erfa.c2i06a(jd_tt, 0.0)
    c2t = erfa.c2t06a(jd_tt, 0.0, jd_ut1, 0.0, xp * erfa.DAS2R, yp * erfa.DAS2R)
    vals = [jd_tt, jd_ut1, xp, yp] + list(c2i.flatten()) + list(c2t.flatten())
    print("{" + ", ".join(repr(float(v)) for v in vals) + "},")
