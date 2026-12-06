"""Valori di riferimento ERFA per tests/test_celestial_to_terrestrial_erfa.cpp.

Calcola con pyerfa (ERFA, derivato da SOFA) nutazione IAU 2006/2000A
(eraNut06a), origine CIO s (eraS06 con X, Y da eraXy06) e matrice
GCRS -> ITRS completa (eraC2t06a) con il moto polare (x_p, y_p, s').
Le epoche coprono 1990-2080; per il 2026-12-25 x_p e y_p sono le previsioni
IERS di finals2000A.all del 2026-12-03, per le altre valori di prova.

Uso: python3 -I erfa_reference_values.py > valori.inc
"""
import erfa

EPOCHS = [  # (JD TT, JD UT1, x_p arcsec, y_p arcsec)
    (2447892.5, 2447892.4993, 0.1, 0.2),
    (2451545.0, 2451544.9993, 0.043, 0.377),
    (2458849.5, 2458849.4995, -0.2, 0.5),
    (2461399.5098, 2461399.5090, 0.084361, 0.353692),
    (2465000.25, 2464999.7500, 0.3, -0.1),
    (2480000.75, 2480000.7490, 0.0, 0.0),
]

print(f"// Generato da astdyn/tools/erfa_reference_values.py con pyerfa {erfa.__version__}")
print("// { jd_tt, jd_ut1, xp_arcsec, yp_arcsec, dpsi_rad, deps_rad, s_rad, c2t[9] }")
for jd_tt, jd_ut1, xp, yp in EPOCHS:
    dpsi, deps = erfa.nut06a(jd_tt, 0.0)
    x, y = erfa.xy06(jd_tt, 0.0)
    s = erfa.s06(jd_tt, 0.0, x, y)
    c2t = erfa.c2t06a(jd_tt, 0.0, jd_ut1, 0.0, xp * erfa.DAS2R, yp * erfa.DAS2R)
    values = [jd_tt, jd_ut1, xp, yp, dpsi, deps, s] + list(c2t.flatten())
    print("{" + ", ".join(repr(float(v)) for v in values) + "},")
