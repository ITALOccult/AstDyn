"""Figure del report di validazione: solo dati misurati, letti dai file del
controllo qualita' (astdyn/docs/qc/2026-12-05/data).

Uso (dalla cartella figure/): python3 -I genera_figure.py
"""
import math
import pathlib
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
QC = HERE.parents[2] / "astdyn" / "docs" / "qc" / "2026-12-05" / "data"
NAMES = {"1": "(1) Ceres", "2": "(2) Pallas", "433": "(433) Eros", "101955": "(101955) Bennu",
         "9091": "(9091) Ishidatakaki", "420248": "(420248) 2011 JW2"}
plt.rcParams.update({"font.size": 9, "figure.dpi": 150, "savefig.bbox": "tight"})


def test_a(folder):
    fig, ax = plt.subplots(figsize=(6.0, 3.4))
    for number, name in NAMES.items():
        dt, mas = [], []
        for line in open(QC / folder / f"{number}_prop.txt"):
            m = re.match(r"dt\s+([+-]?\d+) d .*\|\s+([\d.]+) mas", line)
            if m:
                dt.append(int(m.group(1))); mas.append(float(m.group(2)))
        ax.plot(dt, mas, marker="o", ms=3, lw=1, label=name)
    ax.set_xlabel("intervallo di propagazione dall'epoca degli elementi JPL [giorni]")
    ax.set_ylabel("scarto da Horizons [mas]")
    ax.grid(alpha=0.3); ax.legend(fontsize=7, ncol=2)
    fig.savefig(HERE / "test_a.pdf")


def monte_carlo(number, label):
    lines = open(QC / "covarianza" / f"mc_{number}.txt").read().splitlines()
    sigma_lin = float(re.search(r"sigma_trasversale=([\d.]+)", lines[0]).group(1))
    impacts = [float(re.search(r"imp=([\d.]+)", l).group(1)) for l in lines if l.startswith("campione") and "imp=" in l]
    nominal, samples = impacts[0], impacts[1:]
    offsets = [x - nominal for x in samples]
    mean = sum(offsets) / len(offsets)
    sigma_mc = math.sqrt(sum((x - mean) ** 2 for x in offsets) / (len(offsets) - 1))
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    ax.hist(offsets, bins=30, density=True, alpha=0.6, label=f"Monte Carlo, N={len(offsets)}")
    xs = [mean + sigma_mc * (k / 50.0 - 1) * 4 for k in range(101)]
    gauss = lambda x, s: math.exp(-0.5 * (x / s) ** 2) / (s * math.sqrt(2 * math.pi))
    ax.plot(xs, [gauss(x, sigma_lin) for x in xs], "k-", lw=1, label=f"lineare, sigma {sigma_lin:.1f} km")
    ax.set_xlabel("impatto - impatto nominale [km]"); ax.set_ylabel("densita'")
    ax.set_title(label, fontsize=9); ax.legend(fontsize=7)
    fig.savefig(HERE / f"mc_{number}.pdf")
    return sigma_lin, sigma_mc, mean, len(offsets)


def nutation():
    rows = [l.split() for l in open(QC / "nutazione_moto_polare" / "nut_compare.txt") if l[0].isdigit()]
    years = [2000 + (float(r[0]) - 2451545.0) / 365.25 for r in rows]
    fig, ax1 = plt.subplots(figsize=(6.0, 3.0))
    ax1.plot(years, [float(r[1]) for r in rows], "o-", ms=3, label="solo Q(t): nutazione 2000B a 20 termini")
    ax1.set_ylabel("scarto da ERFA c2i06a [mas]"); ax1.set_xlabel("anno")
    ax2 = ax1.twinx()
    ax2.plot(years, [float(r[4]) for r in rows], "s-", ms=3, color="C1", label="catena completa, senza moto polare")
    ax2.set_ylabel("scarto da ERFA c2t06a, a terra [m]")
    fig.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0.1, 0.98))
    ax1.grid(alpha=0.3)
    fig.savefig(HERE / "nutazione.pdf")


if __name__ == "__main__":
    test_a("campagna_giro7")
    for number, label in (("9091", "(9091) Ishidatakaki"), ("420248", "(420248) 2011 JW2")):
        if not (QC / "covarianza" / f"mc_{number}.txt").exists():
            print(number, "Monte Carlo non disponibile"); continue
        print(number, "sigma lineare %.2f km, Monte Carlo %.2f km, media %.2f km, N %d" % monte_carlo(number, label))
    nutation()
