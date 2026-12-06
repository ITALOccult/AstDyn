#!/usr/bin/env python3
"""
scarica_gaia_satelliti.py — scarica da Gaia DR4 il modello fisico dei
candidati asteroidi binari (tabella gaiadr4.astrometric_satellite_phys_model)
e il raggio del primario usato da Gaia (gaiadr4.astrometric_satellite_detections).

satellite_band legge il CSV prodotto per costruire la fascia del satellite.

Uso:
    scarica_gaia_satelliti.py NUMERO [NUMERO ...] --cartella DIR
    scarica_gaia_satelliti.py --tutti --cartella DIR      # tutti i 718 candidati

Il servizio TAP dell'archivio Gaia rifiuta le richieste sincrone quando e'
sovraccarico (HTTP 503): lo script riprova alcune volte prima di arrendersi.
"""

import argparse
import pathlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
TENTATIVI = 5
ATTESA_S = 20


def interroga(adql):
    dati = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql})
    for tentativo in range(1, TENTATIVI + 1):
        try:
            with urllib.request.urlopen(TAP_SYNC, data=dati.encode(), timeout=300) as risposta:
                return risposta.read().decode()
        except urllib.error.HTTPError as errore:
            if errore.code != 503 or tentativo == TENTATIVI:
                raise
            print(f"archivio Gaia sovraccarico, riprovo tra {ATTESA_S} s", file=sys.stderr)
            time.sleep(ATTESA_S)
    raise RuntimeError("archivio Gaia non raggiungibile")


def filtro(numeri):
    return "" if not numeri else f" WHERE number_mp IN ({','.join(str(int(n)) for n in numeri)})"


def scarica(numeri, cartella):
    cartella = pathlib.Path(cartella).expanduser()
    cartella.mkdir(parents=True, exist_ok=True)
    nome = "tutti" if not numeri else "_".join(str(n) for n in numeri)
    modelli = interroga("SELECT * FROM gaiadr4.astrometric_satellite_phys_model"
                        + filtro(numeri) + " ORDER BY number_mp, model_number")
    rilevamenti = interroga("SELECT * FROM gaiadr4.astrometric_satellite_detections"
                            + filtro(numeri) + " ORDER BY number_mp")
    file_modelli = cartella / f"{nome}_gaia_dr4_satellite.csv"
    file_rilevamenti = cartella / f"{nome}_gaia_dr4_satellite_detections.csv"
    file_modelli.write_text(modelli)
    file_rilevamenti.write_text(rilevamenti)
    print(f"{modelli.count(chr(10)) - 1} modelli in {file_modelli}")
    print(f"{rilevamenti.count(chr(10)) - 1} finestre di rilevamento in {file_rilevamenti}")
    print("Il raggio del primario usato da Gaia e' la colonna 'radius' del secondo file:"
          " passalo a satellite_band con --radius-km.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("numeri", type=int, nargs="*")
    ap.add_argument("--tutti", action="store_true", help="scarica tutti i candidati")
    ap.add_argument("--cartella", default=".")
    args = ap.parse_args()
    if not args.numeri and not args.tutti:
        ap.error("indica almeno un numero oppure --tutti")
    scarica(args.numeri, args.cartella)


if __name__ == "__main__":
    main()
