#!/usr/bin/env python3
"""
scarica_debias_jpl.py — installa la tabella di debiasing di JPL (Eggl 2020).

Il profilo di fit italoccult corregge i cataloghi stellari con bias.dat di
Eggl et al. (2020, Icarus 339), come JPL. ioccultcalc la cerca in
~/.ioccultcalc/debias/bias.dat (chiave diffcorr.catalog_debiasing); senza,
il fit resta con FCCT14 e lo dice.

Uso:
    scarica_debias_jpl.py [CARTELLA]     (predefinita ~/.ioccultcalc/debias)
"""

import argparse
import pathlib
import sys
import tarfile
import tempfile
import urllib.request

from ioccultcalc_setup_costanti import TIMEOUT_DEBIAS_S

URL = "https://ssd.jpl.nasa.gov/ftp/ssd/debias/debias_2018.tgz"
FILES = ("bias.dat", "tiles.dat", "README.txt")
CARTELLA_PREDEFINITA = "~/.ioccultcalc/debias"


def scarica_archivio(destinazione):
    """Scarica debias_2018.tgz di JPL in destinazione."""
    with urllib.request.urlopen(URL, timeout=TIMEOUT_DEBIAS_S) as risposta:
        destinazione.write_bytes(risposta.read())


def estrai(archivio, cartella):
    """Copia in cartella i file di FILES contenuti nell'archivio."""
    with tarfile.open(archivio) as tar:
        for membro in tar.getmembers():
            nome = pathlib.PurePosixPath(membro.name).name
            if membro.isfile() and nome in FILES:
                (cartella / nome).write_bytes(tar.extractfile(membro).read())


def installa(cartella):
    """Scarica e installa bias.dat in cartella; vero se c'e' alla fine."""
    cartella = pathlib.Path(cartella).expanduser()
    cartella.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        archivio = pathlib.Path(tmp) / "debias_2018.tgz"
        scarica_archivio(archivio)
        estrai(archivio, cartella)
    bias = cartella / "bias.dat"
    if not bias.exists():
        print(f"bias.dat non trovato in {URL}", file=sys.stderr)
        return False
    print(f"tabella Eggl 2020 in {bias} ({bias.stat().st_size} byte)")
    return True


def main():
    """Installa la tabella nella cartella data, o in quella predefinita."""
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cartella", nargs="?", default=CARTELLA_PREDEFINITA)
    return 0 if installa(ap.parse_args().cartella) else 1


if __name__ == "__main__":
    sys.exit(main())
