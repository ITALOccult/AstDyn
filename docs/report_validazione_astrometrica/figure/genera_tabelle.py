"""Tabelle LaTeX del report, generate dai file dati del controllo qualita'
(astdyn/docs/qc/2026-12-05/data). Nessun numero e' scritto a mano.

Uso (dalla cartella figure/): python3 -I genera_tabelle.py
Scrive ../tabelle/*.tex
"""
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
QC = HERE.parents[2] / "astdyn" / "docs" / "qc" / "2026-12-05" / "data"
OUT = HERE.parent / "tabelle"
ORDER = [("1", "(1) Ceres"), ("2", "(2) Pallas"), ("433", "(433) Eros"), ("101955", "(101955) Bennu"),
         ("9091", "(9091) Ishidatakaki"), ("420248", "(420248) 2011 JW2")]
comma = lambda x, d=2: f"{x:.{d}f}".replace(".", "{,}")


def test_a_rows(folder):
    rows = []
    for number, name in ORDER:
        values = [float(m.group(1)) for line in open(QC / folder / f"{number}_prop.txt")
                  if (m := re.search(r"\|\s+([\d.]+) mas", line))]
        rows.append(name + " & " + " & ".join(comma(v) for v in values) + r" \\")
    return rows


def positions(folder, number):
    epochs, engine, orbit = [], [], []
    for line in open(QC / folder / f"{number}_pos.txt"):
        if line.startswith("MJD"):
            epochs.append(float(line.split()[1]))
        elif line.startswith("motore"):
            engine.append(float(re.search(r"tot=\s+([\d.]+)", line).group(1)))
        elif line.startswith("orbita"):
            orbit.append(float(re.search(r"tot=\s+([\d.]+)", line).group(1)))
    return epochs, engine, orbit


def test_bc_rows(folder, which):
    rows = []
    for number, name in ORDER:
        epochs, engine, orbit = positions(folder, number)
        values = engine if which == "B" else orbit
        digits = 2 if which == "B" else 1
        rows.append(name + " & " + " & ".join(comma(v, digits) for v in values) + r" \\")
    return rows


def km(value):
    """Errore in km: due cifre significative, potenza di dieci sotto 0,001."""
    if value >= 1e-3:
        return comma(value, max(0, 1 - int(f"{value:e}".split("e")[1])))
    mantissa, exponent = f"{value:.1e}".split("e")
    return f"${mantissa.replace('.', '{,}')}" + r"\times10^{" + str(int(exponent)) + "}$"


def integrator_rows():
    rows = {}
    for line in open(QC / "integratori" / "aas_final.txt"):
        case, name, span, err, cpu = [f.strip() for f in line.split("|")[:5]]
        rows.setdefault((case, name), []).append((float(err.split()[0]), float(cpu.split()[0])))
    out = []
    for (case, name), values in rows.items():
        cells = " & ".join(f"{km(e)} ({comma(c)})" for e, c in values)
        out.append(f"{case} & {name} & {cells} " + r"\\")
    return out


def write(name, rows):
    OUT.mkdir(exist_ok=True)
    (OUT / name).write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    write("test_a.tex", test_a_rows("campagna_giro7"))
    write("test_b.tex", test_bc_rows("campagna_giro7", "B"))
    write("test_c.tex", test_bc_rows("campagna_giro7", "C"))
    write("integratori.tex", integrator_rows())
    for f in sorted(OUT.glob("*.tex")):
        print(f.name); print(f.read_text())
