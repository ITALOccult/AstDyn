# Manual audit brief (shared by all audit agents)

Goal: check each section of a LaTeX manual against the CURRENT implementation, so that the
(English) manual can become the in-app help of IOccultCalc. Read-only: do NOT edit any repo
file, do not commit. Write your report to the file named in your task.

Current code (authoritative):
- AstDyn library: /Users/michelebigi/Development/ASTDYN/IOccultLibrary/astdyn (include/astdyn, src),
  git HEAD 0ca1a7d on branch fix/light-deflection-units. Built with C++23 (CMakeLists.txt:31).
- App bridge (C API used by the app): /Users/michelebigi/Development/ASTDYN/IOccultCalc-app/bridge/src/ioccultcalc_bridge.cpp
  and bridge/include/ioccultcalc_bridge.h. App Swift sources: IOccultCalc-app/Sources/IOccultCalc.
- The old IOccultCalc library (/Users/michelebigi/Development/ASTDYN/IOccultCalc) is ARCHIVED; the
  app no longer uses its C++ code. When the IOccultCalc manual describes that old code, check whether
  the same thing exists in AstDyn/bridge/app today; if it does not exist anymore, say so.

Facts already established in this work session (verify against code before relying on them):
- Ecliptic->equatorial: obliquity 84381.448" (Constants.hpp:141), no ICRF frame bias, as JPL.
- Light time: 5 fixed iterations, Sun motion during light time used (Astrometry.cpp ~204-222).
- Light deflection: ERFA eraLd form for a source at infinity, away from the Sun, ~cot(psi/2)
  (src/astrometry/AstrometricCorrections.cpp). It was wrong before (units and form) until 2026-12-05.
- Asteroid perturbers: default set = Pluto + 16 most massive (src/ephemeris/AsteroidPerturbations.cpp,
  loadAstDynDefaultSet), elements from AstDyS-2 .eq1 at MJD 61200, GM from JPL IOM 392R-21-005 (DE441).
  Selection of N most massive or explicit list from the 373 DE441 perturbers
  (include/astdyn/ephemeris/De441Perturbers.hpp); SPK sb441-n16.bsp / sb441-n373s.bsp for positions.
- Integrators: RKF78 default (step 0.1 d, tol 1e-12), Gauss, Radau, AAS, SABA4 (rejected in some paths), GRKN.
- GM_sun = k^2 (Gaussian constant), Kepler solver tol 1e-12.
- Measured validation (real, 2026-12-05, see VALIDAZIONE_ASTDYN_VS_HORIZONS.md in IOccultLibrary):
  with JPL starting elements AstDyn reproduces Horizons astrometric positions to 0.00-0.26 mas
  (Bennu up to 1.9 mas) over +-180 d on six asteroids; occultation (9091) 2026-12-25: 1563.9 km vs
  1563.6 km from an independent Python computation.

Rules (strict, from the project owner): every statement in your report must come from code you read
(file:line) or from a real measurement you ran yourself (say how). No invented numbers, no values from
memory. If the manual quotes a numeric result (accuracy, timing, residuals) that you cannot reproduce or
trace to a real source, mark it "non verificabile" and say why. If the CODE is wrong and the manual right,
report it as a code error (do not propose changing the manual to match wrong code).

Report format (Markdown, English or Italian, concise):
For each chapter, then each \section:
- `<file>:<line> \section{...}` — verdict: CORRECT / TO FIX / NOT VERIFIABLE / OBSOLETE (describes code that no longer exists)
- evidence: code file:line (and the formula/constant/default you saw) or measurement
- for TO FIX: the exact LaTeX text to replace (quote it) and the proposed replacement text, only when
  you verified the correct content in code.
Then a final list "Code errors found" (file:line, what, impact) and "Numbers in the manual that are not
reproducible". Keep the report under ~2500 words. Your final message to me: 10-line summary + the path of
the report file.
