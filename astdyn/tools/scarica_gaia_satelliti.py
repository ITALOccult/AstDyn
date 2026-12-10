#!/usr/bin/env python3
"""
scarica_gaia_satelliti.py — scarica da Gaia DR4 il modello fisico dei
candidati asteroidi binari (tabella gaiadr4.astrometric_satellite_phys_model)
e il raggio del primario usato da Gaia
(gaiadr4.astrometric_satellite_detections).

satellite_band legge il CSV prodotto per costruire la fascia del satellite.

Uso:
    scarica_gaia_satelliti.py NUMERO [NUMERO ...] --cartella DIR
    scarica_gaia_satelliti.py --tutti --cartella DIR     # tutti i 718 candidati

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

from gaia_satelliti_costanti import (
    ATTESA_S,
    HTTP_SERVIZIO_NON_DISPONIBILE,
    TAP_SYNC,
    TENTATIVI,
    TIMEOUT_RICHIESTA_S,
)

TABELLA_MODELLI = "gaiadr4.astrometric_satellite_phys_model"
TABELLA_RILEVAMENTI = "gaiadr4.astrometric_satellite_detections"


def interroga(adql):
    """Esegue una query ADQL sincrona e restituisce il CSV ottenuto."""
    dati = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
         "QUERY": adql})
    for tentativo in range(1, TENTATIVI + 1):
        try:
            with urllib.request.urlopen(
                    TAP_SYNC, data=dati.encode(),
                    timeout=TIMEOUT_RICHIESTA_S) as risposta:
                return risposta.read().decode()
        except urllib.error.HTTPError as errore:
            attendi_o_rilancia(errore, tentativo)
    raise RuntimeError("archivio Gaia non raggiungibile")


def attendi_o_rilancia(errore, tentativo):
    """Attende prima di riprovare se l'archivio e' solo sovraccarico."""
    is_sovraccarico = errore.code == HTTP_SERVIZIO_NON_DISPONIBILE
    if not is_sovraccarico or tentativo == TENTATIVI:
        raise errore
    print(f"archivio Gaia sovraccarico, riprovo tra {ATTESA_S} s",
          file=sys.stderr)
    time.sleep(ATTESA_S)


def filtro(numeri):
    """Clausola WHERE sui numeri MPC richiesti (vuota per tutti)."""
    if not numeri:
        return ""
    elenco = ",".join(str(int(n)) for n in numeri)
    return f" WHERE number_mp IN ({elenco})"


def righe_dati(csv):
    """Numero di righe di dati di un CSV con intestazione."""
    return csv.count("\n") - 1


def scarica(numeri, cartella):
    """Scarica modelli e finestre di rilevamento nella cartella data."""
    cartella = pathlib.Path(cartella).expanduser()
    cartella.mkdir(parents=True, exist_ok=True)
    nome = "tutti" if not numeri else "_".join(str(n) for n in numeri)
    modelli = interroga(f"SELECT * FROM {TABELLA_MODELLI}"
                        + filtro(numeri) + " ORDER BY number_mp, model_number")
    rilevamenti = interroga(f"SELECT * FROM {TABELLA_RILEVAMENTI}"
                            + filtro(numeri) + " ORDER BY number_mp")
    file_modelli = cartella / f"{nome}_gaia_dr4_satellite.csv"
    file_rilevamenti = cartella / f"{nome}_gaia_dr4_satellite_detections.csv"
    file_modelli.write_text(modelli)
    file_rilevamenti.write_text(rilevamenti)
    print(f"{righe_dati(modelli)} modelli in {file_modelli}")
    print(f"{righe_dati(rilevamenti)} finestre di rilevamento"
          f" in {file_rilevamenti}")
    print("Il raggio del primario usato da Gaia e' la colonna 'radius' del"
          " secondo file: passalo a satellite_band con --radius-km.")


def main():
    """Legge la riga di comando e scarica i candidati richiesti."""
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("numeri", type=int, nargs="*")
    ap.add_argument("--tutti", action="store_true",
                    help="scarica tutti i candidati")
    ap.add_argument("--cartella", default=".")
    args = ap.parse_args()
    if not args.numeri and not args.tutti:
        ap.error("indica almeno un numero oppure --tutti")
    scarica(args.numeri, args.cartella)


if __name__ == "__main__":
    main()
