# (203) Pompeja case study

Programs and outputs of the chapter "Case Studies" of the manual
(run 2026-12-17, commit a602831, Linux Xeon 2.10 GHz, de440s + sb441-n16).

- `pompeja_fit.cpp`: the fits of Table "Fits of (203) Pompeja" (`results/fit_*.txt`).
- `resid.cpp`: O-C of the AstDyS orbit and of the fitted orbit.
- `enc.cpp`: closest approaches of Pompeja to a perturber (`results/encounters.txt`).
- `resid.cpp` takes `ASTLIST=1,4` or `ASTCOUNT=N` to change the asteroid perturbers
  (`results/residuals_by_perturber_set.txt`); `pompeja_fit.cpp` takes `ASTLIST` too
  (`results/fit_*_ceres_vesta*.txt`, run with the library of 2026-12-17 a602831).
- `cmp2.py`, `cmp3.py`: comparison with the residuals written by AstDyS in the
  `.rwo`, by decade and by station (`results/residuals_*`, `results/postfit_*`).

Inputs: `astdyn/tools/203_astdys_latest.eq1`, `astdyn/tools/203.rwo`, MPC `ObsCodes.txt`.
