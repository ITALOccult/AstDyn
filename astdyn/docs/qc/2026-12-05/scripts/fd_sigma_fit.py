"""Orbite per la sigma lineare a differenze finite dalla covarianza del nostro
fit (stato cartesiano eclittico J2000, AU e AU/giorno): nominale e nominale
+/- sqrt(lambda_j) v_j lungo i sei autovettori, convertite in elementi
kepleriani con GM = k^2 (come la libreria). Il file d'ingresso e' quello
scritto da fit_covariance_event.cpp.
Uso: python3 -I fd_sigma_fit.py <prefisso>_fit.txt > orbite.txt"""
import math
import sys

import numpy as np

GM = 0.01720209895 ** 2


def cartesian(a, e, i, node, peri, m):
    big_e = m
    for _ in range(100):
        big_e -= (big_e - e * math.sin(big_e) - m) / (1 - e * math.cos(big_e))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(big_e / 2), math.sqrt(1 - e) * math.cos(big_e / 2))
    r = a * (1 - e * math.cos(big_e))
    p = a * (1 - e * e)
    pos_orb = np.array([r * math.cos(nu), r * math.sin(nu), 0.0])
    vel_orb = math.sqrt(GM / p) * np.array([-math.sin(nu), e + math.cos(nu), 0.0])
    rot = rotation(i, node, peri)
    return np.concatenate([rot @ pos_orb, rot @ vel_orb])


def rotation(i, node, peri):
    cn, sn, cp, sp, ci, si = (
        math.cos(node), math.sin(node), math.cos(peri), math.sin(peri), math.cos(i), math.sin(i))
    return np.array([[cn * cp - sn * sp * ci, -cn * sp - sn * cp * ci, sn * si],
                     [sn * cp + cn * sp * ci, -sn * sp + cn * cp * ci, -cn * si],
                     [sp * si, cp * si, ci]])


def keplerian(state):
    r, v = state[:3], state[3:]
    h = np.cross(r, v)
    rn = np.linalg.norm(r)
    e_vec = np.cross(v, h) / GM - r / rn
    e = np.linalg.norm(e_vec)
    a = 1.0 / (2.0 / rn - v @ v / GM)
    i = math.acos(h[2] / np.linalg.norm(h))
    node = math.atan2(h[0], -h[1])
    n_vec = np.array([-h[1], h[0], 0.0])
    peri = math.atan2(np.cross(n_vec, e_vec) @ h / np.linalg.norm(h), n_vec @ e_vec)
    nu = math.atan2(np.cross(e_vec, r) @ h / np.linalg.norm(h), e_vec @ r)
    big_e = 2 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2))
    m = big_e - e * math.sin(big_e)
    wrap = lambda x: x % (2 * math.pi)
    return a, e, i, wrap(node), wrap(peri), wrap(m)


def main():
    lines = open(sys.argv[1]).read().split("\n")
    elements = [float(x) for x in lines[0].split()][1:]
    cov = np.array([[float(x) for x in line.split()] for line in lines[1:7]])
    nominal = cartesian(*elements)
    back = np.array(keplerian(nominal))
    difference = back - np.array(elements)
    difference[3:] = (difference[3:] + math.pi) % (2 * math.pi) - math.pi
    assert np.all(np.abs(difference) < 1e-11), f"conversione non reversibile: {difference}"
    values, vectors = np.linalg.eigh(cov)
    rows = [nominal]
    for j in range(6):
        step = math.sqrt(values[j]) * vectors[:, j]
        rows += [nominal + step, nominal - step]
    for state in rows:
        print(" ".join(f"{v:.17g}" for v in keplerian(state)))


if __name__ == "__main__":
    main()
