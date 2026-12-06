"""Orbite per la sigma lineare a differenze finite: nominale e nominale
+/- k*sqrt(lambda_j)*v_j lungo i sei autovettori della covarianza del .eq1
(stessa lettura e conversione di mc_sample_eq1.py).
Uso: python3 -I fd_sigma_samples.py <file.eq1> <k> > orbite.txt"""
import sys
import pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from mc_sample_eq1 import keplerian, read_eq1

elements, cov = read_eq1(sys.argv[1])
k = float(sys.argv[2])
values, vectors = np.linalg.eigh(cov)
rows = [elements]
for j in range(6):
    step = k * np.sqrt(values[j]) * vectors[:, j]
    rows += [elements + step, elements - step]
for eq in rows:
    print(" ".join(f"{v:.17g}" for v in keplerian(eq)))
