"""Manifesto, download, avanzamento e installazione di ioccultcalc_setup.py."""

import dataclasses
import hashlib
import json
import os
import pathlib
import shutil
import time
import urllib.request

from ioccultcalc_setup_costanti import (
    BLOCCO_LETTURA_B,
    BYTE_PER_KB,
    INTERVALLO_AVANZAMENTO_S,
    PERCENTO,
    TIMEOUT_DOWNLOAD_S,
    TIMEOUT_MANIFESTO_S,
    UA,
    UNITA_DIMENSIONE,
    URL_MANIFESTO_PREDEFINITO,
    VARIABILE_MANIFESTO,
)

URL_MANIFESTO = os.environ.get(VARIABILE_MANIFESTO, URL_MANIFESTO_PREDEFINITO)


def dice(msg):
    """Stampa un messaggio subito, senza attendere il buffer."""
    print(msg, flush=True)


def umano(n):
    """Dimensione in byte resa leggibile (B, KB, MB, GB, TB)."""
    for unita in UNITA_DIMENSIONE[:-1]:
        if n < BYTE_PER_KB:
            return f"{n:.1f} {unita}"
        n /= BYTE_PER_KB
    return f"{n:.1f} {UNITA_DIMENSIONE[-1]}"


class Avanzamento:
    """Cadenza delle righe di avanzamento: al piu' una per intervallo."""

    def __init__(self):
        self.ultimo = 0.0

    def stampa(self, riga):
        """Stampa la riga, senza andare a capo, se l'intervallo dall'ultima
        e' trascorso."""
        ora = time.time()
        if ora - self.ultimo > INTERVALLO_AVANZAMENTO_S:
            print(riga, end="", flush=True)
            self.ultimo = ora


class Manifesto:
    """Il manifesto dei dati esterni, letto alla prima richiesta: da file
    locale se indicato, altrimenti dalla rete. Se non e' raggiungibile si
    prosegue con gli indirizzi incorporati."""

    def __init__(self, percorso_locale=None):
        self.percorso_locale = percorso_locale
        self.dati = None

    def carica(self):
        """Legge il manifesto, se non e' gia' stato letto (vuoto se non
        disponibile)."""
        if self.dati is None:
            self.dati = (self._da_file() if self.percorso_locale
                         else self._da_rete())

    def valore(self, dataset, chiave, default):
        """Valore dal manifesto caricato, con ricaduta sull'indirizzo
        incorporato."""
        try:
            return self.dati["datasets"][dataset][chiave]
        except (KeyError, TypeError):
            return default

    def _da_file(self):
        percorso = self.percorso_locale
        try:
            dati = json.loads(pathlib.Path(percorso).read_text())
        except FileNotFoundError:
            dice(f"manifesto locale non trovato: {percorso}")
            return {}
        except Exception as e:
            # Un errore qui non e' un dato mancante ma un difetto del programma:
            # mascherarlo con la ricaduta farebbe credere che il manifesto sia
            # incompleto, quando invece non e' stato letto affatto.
            raise RuntimeError(
                f"errore leggendo il manifesto {percorso}: {e}") from e
        dice(f"manifesto: {percorso}")
        return dati

    def _da_rete(self):
        try:
            req = urllib.request.Request(URL_MANIFESTO,
                                         headers={"User-Agent": UA})
            with urllib.request.urlopen(req,
                                        timeout=TIMEOUT_MANIFESTO_S) as r:
                return json.loads(r.read().decode())
        except Exception as e:
            dice(f"manifesto non raggiungibile ({e}), "
                 "uso gli indirizzi incorporati")
            return {}


@dataclasses.dataclass
class Contesto:
    """Cio' che le operazioni condividono: manifesto e opzioni."""

    manifesto: Manifesto
    forza: bool = False
    pacchetto: str = None


def riga_scaricato(fatto, totale):
    """Riga di avanzamento di un download (totale 0: ignoto)."""
    if totale:
        return (f"\r    {umano(fatto)} / {umano(totale)} "
                f"({PERCENTO*fatto/totale:.0f}%)")
    return f"\r    {umano(fatto)}"


def _copia_risposta(url, dest_tmp):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=TIMEOUT_DOWNLOAD_S) as r:
        with open(dest_tmp, "wb") as f:
            _copia_blocchi(r, f)
    print()


def _copia_blocchi(r, f):
    totale = int(r.headers.get("Content-Length", 0))
    fatto = 0
    avanzamento = Avanzamento()
    for blocco in iter(lambda: r.read(BLOCCO_LETTURA_B), b""):
        f.write(blocco)
        fatto += len(blocco)
        avanzamento.stampa(riga_scaricato(fatto, totale))


def _dimensione_plausibile(dest_tmp, atteso_min):
    dim = os.path.getsize(dest_tmp)
    if dim < atteso_min:
        dice(f"    ERRORE: file troppo piccolo ({umano(dim)}), "
             f"atteso almeno {umano(atteso_min)}")
        dice("    Probabilmente e' una pagina di errore, "
             "non il dato richiesto.")
        return False
    return True


def scarica(url, dest_tmp, atteso_min=0):
    """Scarica in dest_tmp mostrando l'avanzamento. Ritorna True se
    plausibile."""
    dice(f"    da {url}")
    # Su un sistema nuovo la cartella di destinazione non esiste ancora.
    os.makedirs(os.path.dirname(dest_tmp), exist_ok=True)
    try:
        _copia_risposta(url, dest_tmp)
    except Exception as e:
        dice(f"    ERRORE: {e}")
        return False
    return _dimensione_plausibile(dest_tmp, atteso_min)


def installa(tmp, dest):
    """Sostituzione atomica con backup."""
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest):
        shutil.move(dest, dest + ".bak")
    shutil.move(tmp, dest)
    dice(f"    installato: {dest}  ({umano(os.path.getsize(dest))})")


def sha256_di(path):
    """Checksum del file, con avanzamento: su oltre un gigabyte serve."""
    h = hashlib.sha256()
    dim = os.path.getsize(path)
    fatto = 0
    avanzamento = Avanzamento()
    with open(path, "rb") as f:
        for blocco in iter(lambda: f.read(BLOCCO_LETTURA_B), b""):
            h.update(blocco)
            fatto += len(blocco)
            avanzamento.stampa(f"\r    verifica {PERCENTO*fatto/dim:.0f}%")
    print("\r                    \r", end="")
    return h.hexdigest()
