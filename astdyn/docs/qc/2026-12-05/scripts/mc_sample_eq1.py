"""Campioni Monte Carlo di un'orbita dalla covarianza del file .eq1 di AstDyS.

Legge EQU (a [AU], h, k, p, q, lambda [deg], ECLM J2000) e i 21 valori COV
(triangolo superiore, stesse unita'), estrae N orbite da una normale
multivariata e le scrive come elementi kepleriani (a [AU], e, i, Omega,
omega, M in radianti). La prima riga e' l'orbita nominale.
Uso: python3 -I mc_sample_eq1.py <file.eq1> <N> <seme> > campioni.txt
"""
import math
import sys

import numpy as np


def read_eq1(path):
    elements, cov_values = None, []
    for line in open(path):
        fields = line.split()
        if fields and fields[0] == "EQU":
            elements = np.array([float(v) for v in fields[1:7]])
        elif fields and fields[0] == "COV":
            cov_values += [float(v) for v in fields[1:]]
    cov = np.zeros((6, 6))
    cov[np.triu_indices(6)] = cov_values
    return elements, cov + np.triu(cov, 1).T


def keplerian(eq):
    a, h, k, p, q, lam = eq
    e = math.hypot(h, k)
    lon_perihelion = math.atan2(h, k)
    inclination = 2.0 * math.atan(math.hypot(p, q))
    node = math.atan2(p, q)
    mean_anomaly = math.radians(lam) - lon_perihelion
    wrap = lambda x: x % (2.0 * math.pi)
    return a, e, inclination, wrap(node), wrap(lon_perihelion - node), wrap(mean_anomaly)


def main():
    elements, cov = read_eq1(sys.argv[1])
    rng = np.random.default_rng(int(sys.argv[3]))
    samples = rng.multivariate_normal(elements, cov, size=int(sys.argv[2]))
    for eq in [elements, *samples]:
        print(" ".join(f"{v:.17g}" for v in keplerian(eq)))


if __name__ == "__main__":
    main()
