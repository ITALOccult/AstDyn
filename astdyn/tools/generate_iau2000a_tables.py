"""Genera src/coordinates/iau2000a_tables.inc dai sorgenti ERFA.

Copia, senza modificare i numeri, le tabelle della nutazione IAU 2000A
(eraNut00a: 678 termini luni-solari, 687 planetari) e della serie s+XY/2
dell'origine CIO (eraS06), con la licenza di ERFA (BSD a 3 clausole).

Sorgenti: https://github.com/liberfa/erfa, tag v2.0.1, file src/nut00a.c,
src/s06.c e LICENSE, scaricati in una cartella a parte.

Uso: python3 -I generate_iau2000a_tables.py <cartella erfa> <file .inc>
"""
import re
import sys


def initializer(source, name):
    """Testo fra le graffe dell'array statico `name[] = { ... };`."""
    start = source.index(f"{name}[] = {{") + len(f"{name}[] = {{")
    end = source.index("};", start)
    return source[start:end].rstrip()


def main():
    erfa_dir, output = sys.argv[1], sys.argv[2]
    nut00a = open(f"{erfa_dir}/nut00a.c").read()
    s06 = open(f"{erfa_dir}/s06.c").read()
    license_text = open(f"{erfa_dir}/LICENSE").read()
    parts = [
        "// Generato da astdyn/tools/generate_iau2000a_tables.py: non modificare a mano.",
        "// Tabelle copiate da ERFA v2.0.1 (src/nut00a.c, src/s06.c), derivate da SOFA.",
        "// Licenza di ERFA:",
        *("// " + line if line else "//" for line in license_text.splitlines()),
        "",
        "// Nutazione luni-solare IAU 2000A (MHB2000), unita' 0.1 microarcsec.",
        "constexpr LuniSolarTerm LUNI_SOLAR_TERMS[] = {" + initializer(nut00a, "xls") + "\n};",
        "",
        "// Nutazione planetaria IAU 2000A, unita' 0.1 microarcsec.",
        "constexpr PlanetaryTerm PLANETARY_TERMS[] = {" + initializer(nut00a, "xpl") + "\n};",
        "",
        "// Polinomio di s+XY/2 (IAU 2006/2000A), arcsec.",
        "constexpr double CIO_POLYNOMIAL_ARCSEC[] = {" + initializer(s06, "sp") + "\n};",
    ]
    for order in range(5):
        parts += ["", f"// Termini di s+XY/2 di ordine t^{order}, arcsec.",
                  f"constexpr CioTerm CIO_TERMS_ORDER_{order}[] = {{" + initializer(s06, f"s{order}") + "\n};"]
    open(output, "w").write("\n".join(parts) + "\n")


if __name__ == "__main__":
    main()
