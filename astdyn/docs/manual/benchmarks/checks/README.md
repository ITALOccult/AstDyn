# Checks of the manual's older statements (2026-12-17)

Statements of the manual that were measured or verified on 2026-12-03/06
were checked again on the library of branch `claude/correzioni-libreria`
(Linux x86_64, GCC 13.3). Programs compile with `../build_bench.sh`.

| Program | What it checks | Result |
|---|---|---|
| `dated_numbers.cpp tdb` + `dated_numbers_erfa.py` | TDB-TT vs `eraDtdb`, MJD 40000-70000 | max 3.62e-5 s |
| `dated_numbers.cpp tai` + `dated_numbers_erfa.py` | TAI-UTC vs `eraDat`, 1961-1971 | max 8.9e-16 s |
| `dated_numbers.cpp kepler` | Newton steps of the Kepler solver | 3, 4, 4, 5, 7 (e = .01 .1 .3 .6 .9) after the fix of 768d5e2; 45-48 before |
| `dated_numbers.cpp roundtrip` | Chapter 5 example | Delta a = -4.07995e-16 AU |
| `sun_barycentre.py de440s.bsp` | Sun-SSB distance 2000-2050 | 0.00062-0.00921 AU |
| `default30_vs_spk.cpp` | 30-asteroid table vs sb441-n16 | `results/default30_vs_spk.txt` |
| `api_listings.py` | constants and names of the C++ listings vs headers | no unknown name in Ch. 20 and 24 |
| `extract_examples.py` | sources of Examples 1-5 (Ch. 21) | all compile; outputs `examples/ex*.out` identical to the manual |
| ctest -V (integrator tests) | orders, AAS precision sweep, SABA4, AAS energy | `results/integrator_tests.txt` |

pyerfa 2.0.1.5, astropy 8.0.3 and jplephem were used for the Python checks.
