"""Stato e installazione dei singoli dati esterni di ioccultcalc."""

import os
import re
import sqlite3
import subprocess
import sys
import time

from ioccultcalc_setup_costanti import (
    CONTA_DIAMETRI,
    DE440S_MIN_B,
    DIAMETRI_MIN_B,
    FIRMA_SPK_B,
    FIRME_SPK,
    LETTURA_FIRMA_B,
    OBSCODES_MIN_B,
    OBSCODES_MIN_RIGHE,
    OBSCODES_NOTI,
    SB441_MIN_B,
    SECONDI_PER_GIORNO,
    URL_DE440S,
    URL_DIAMETRI,
    URL_OBSCODES,
    URL_SB441,
)
from ioccultcalc_setup_rete import dice, installa, scarica, umano

BASE = os.path.expanduser("~/.ioccultcalc")
DEST_OBSCODES = os.path.join(BASE, "observatories", "ObsCodes.txt")
DEST_DE440S = os.path.join(BASE, "ephemerides", "de440s.bsp")
DEST_SB441 = os.path.join(BASE, "ephemerides", "sb441-n16.bsp")
DEST_DB = os.path.join(BASE, "database", "allnum.db")
DEST_DEBIAS = os.path.join(BASE, "debias")
CATALOGO_STELLE = os.path.expanduser(
    "~/.catalog/crossreference/gaia_dr3_occult_pro.db")


def eta_file_al(path, istante):
    """Eta' del file in giorni all'istante dato (secondi Unix); None se il
    file non esiste."""
    if not os.path.exists(path):
        return None
    return (istante - os.path.getmtime(path)) / SECONDI_PER_GIORNO


def eta_file(path):
    """Eta' del file in giorni, adesso; None se non esiste."""
    return eta_file_al(path, time.time())


# ---------------------------------------------------------------- osservatori

def stato_obscodes():
    """(presente, descrizione) dei codici osservatorio."""
    if not os.path.exists(DEST_OBSCODES):
        return False, ("ASSENTE — le osservazioni saranno ridotte dal "
                       "GEOCENTRO, perdendo la parallasse topocentrica "
                       "(~4\" a 2.2 AU). "
                       "Misurato: RMS del fit 1.59\" invece di 0.26\".")
    n = sum(1 for _ in open(DEST_OBSCODES, errors="ignore"))
    g = eta_file(DEST_OBSCODES)
    return True, f"{n} righe, aggiornato {g:.0f} giorni fa"


def righe_pulite(tmp_html):
    """Righe non vuote della pagina MPC senza i tag HTML; cancella la
    pagina."""
    # La pagina e' HTML con il contenuto a colonne fisse dentro <pre>.
    testo = open(tmp_html, errors="ignore").read()
    righe = [re.sub(r"<[^>]*>", "", r) for r in testo.splitlines()]
    righe = [r for r in righe if r.strip()]
    os.remove(tmp_html)
    return righe


def obscodes_validi(righe):
    """Vero se le righe hanno l'aspetto del catalogo MPC atteso."""
    if len(righe) < OBSCODES_MIN_RIGHE:
        dice(f"    ERRORE: solo {len(righe)} righe dopo la ripulitura, "
             "attese ~2700")
        return False
    mancanti = [c for c in OBSCODES_NOTI
                if not any(r.startswith(c) for r in righe)]
    if mancanti:
        dice(f"    ERRORE: codici noti assenti ({', '.join(mancanti)}): "
             "formato inatteso")
        return False
    return True


def installa_obscodes(righe):
    """Installa le righe verificate come catalogo degli osservatori."""
    tmp = DEST_OBSCODES + ".tmp"
    with open(tmp, "w") as f:
        f.write("\n".join(righe) + "\n")
    dice(f"    verificato: {len(righe)} righe, codici noti presenti")
    installa(tmp, DEST_OBSCODES)


def fai_obscodes(contesto):
    """Scarica, verifica e installa i codici osservatorio MPC."""
    presente, info = stato_obscodes()
    if presente and not contesto.forza:
        dice(f"  codici osservatorio: gia' presenti ({info}) — "
             "usare --force per riscaricare")
        return True
    dice("  codici osservatorio (MPC)")
    contesto.manifesto.carica()
    url = contesto.manifesto.valore("obscodes", "url", URL_OBSCODES)
    tmp_html = DEST_OBSCODES + ".html.tmp"
    if not scarica(url, tmp_html, atteso_min=OBSCODES_MIN_B):
        return False
    righe = righe_pulite(tmp_html)
    if not obscodes_validi(righe):
        return False
    installa_obscodes(righe)
    return True


# ---------------------------------------------------------------- effemeridi

def stato_ephem():
    """(presente, descrizione) delle effemeridi planetarie."""
    if not os.path.exists(DEST_DE440S):
        return False, ("ASSENTE — senza effemeridi planetarie non si "
                       "propaga nulla.")
    dimensione = umano(os.path.getsize(DEST_DE440S))
    return True, f"{dimensione} (de440s, copre 1849-2150)"


def stato_perturbers():
    """(presente, descrizione) dei perturbatori asteroidali."""
    if not os.path.exists(DEST_SB441):
        return False, ("assente — i perturbatori asteroidali non verranno "
                       "applicati. AstDyS li include: su archi lunghi "
                       "l'effetto e' dell'ordine dell'arcsec.")
    return True, umano(os.path.getsize(DEST_SB441))


def fai_ephemerides(contesto):
    """Scarica, verifica e installa le effemeridi planetarie DE440s."""
    if os.path.exists(DEST_DE440S) and not contesto.forza:
        dice("  effemeridi planetarie: gia' presenti — "
             "usare --force per riscaricare")
        return True
    dice("  effemeridi planetarie (JPL NAIF, ~31 MB)")
    tmp = DEST_DE440S + ".tmp"
    contesto.manifesto.carica()
    url = contesto.manifesto.valore("ephemerides_planets", "url", URL_DE440S)
    if not scarica(url, tmp, atteso_min=DE440S_MIN_B):
        return False
    if open(tmp, "rb").read(LETTURA_FIRMA_B)[:FIRMA_SPK_B] not in FIRME_SPK:
        dice("    ERRORE: non sembra un kernel SPK")
        return False
    installa(tmp, DEST_DE440S)
    dice("    NOTA: de441.bsp (3 GB) copre un intervallo molto piu' ampio "
         "ma e' sconsigliato su macchine con poca memoria.")
    return True


def fai_perturbers(contesto):
    """Scarica e installa i perturbatori asteroidali sb441-n16."""
    if os.path.exists(DEST_SB441) and not contesto.forza:
        dice("  perturbatori asteroidali: gia' presenti — "
             "usare --force per riscaricare")
        return True
    dice("  perturbatori asteroidali (JPL, 645 MB — richiede tempo)")
    tmp = DEST_SB441 + ".tmp"
    contesto.manifesto.carica()
    url = contesto.manifesto.valore("perturbers", "url", URL_SB441)
    if not scarica(url, tmp, atteso_min=SB441_MIN_B):
        return False
    installa(tmp, DEST_SB441)
    return True


def stato_debias():
    """(presente, descrizione) della tabella di debiasing Eggl 2020."""
    bias = os.path.join(DEST_DEBIAS, "bias.dat")
    if not os.path.exists(bias):
        return False, ("assente — il fit (profilo italoccult) resta con il "
                       "debiasing FCCT14 di AstDyS invece di quello di JPL.")
    return True, umano(os.path.getsize(bias))


def fai_debias(contesto):
    """Scarica e installa bias.dat di Eggl et al. (2020)."""
    from scarica_debias_jpl import installa as installa_debias
    if os.path.exists(os.path.join(DEST_DEBIAS, "bias.dat")) \
            and not contesto.forza:
        dice("  debiasing Eggl 2020: gia' presente — "
             "usare --force per riscaricare")
        return True
    dice("  debiasing dei cataloghi (JPL, Eggl 2020, ~10 MB compressi)")
    return installa_debias(DEST_DEBIAS)


# ------------------------------------------------------------------ cataloghi

def stato_catalogo():
    """(presente, descrizione) del catalogo asteroidi."""
    if not os.path.exists(DEST_DB):
        return False, "ASSENTE — nessun catalogo di asteroidi su cui lavorare."
    g = eta_file(DEST_DB)
    return True, (f"{umano(os.path.getsize(DEST_DB))}, "
                  f"aggiornato {g:.0f} giorni fa")


def fai_catalogo(contesto):
    """Aggiorna il catalogo asteroidi delegando a update_asteroids.py."""
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "update_asteroids.py")
    if not os.path.exists(script):
        dice(f"  catalogo asteroidi: script non trovato ({script})")
        return False
    dice("  catalogo asteroidi (delega a update_asteroids.py)")
    return subprocess.call([sys.executable, script]) == 0


# ------------------------------------------------------------------- diametri

def stato_diametri():
    """(presente, descrizione) dei diametri misurati nel catalogo."""
    try:
        with sqlite3.connect(f"file:{DEST_DB}?mode=ro", uri=True) as catalogo:
            n = catalogo.execute(CONTA_DIAMETRI).fetchone()[0]
    except sqlite3.Error:
        n = 0
    if n == 0:
        return False, ("ASSENTI — il fit non riporta al fotocentro le "
                       "posizioni Gaia e la durata va data con "
                       "--asteroid-info.")
    return True, f"{n} diametri misurati (JPL SBDB)"


def fai_diametri(contesto):
    """Scarica i diametri misurati di JPL SBDB e li porta nel catalogo."""
    presente, info = stato_diametri()
    if presente and not contesto.forza:
        dice(f"  diametri misurati: gia' presenti ({info}) — "
             "usare --force per riscaricare")
        return True
    if not os.path.exists(DEST_DB):
        dice("  diametri misurati: manca il catalogo asteroidi (--catalog)")
        return False
    dice("  diametri misurati (JPL SBDB)")
    tmp = DEST_DB + ".diametri.json"
    if not scarica(URL_DIAMETRI, tmp, atteso_min=DIAMETRI_MIN_B):
        return False
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "importa_diametri.py")
    esito = subprocess.call([sys.executable, script, "--jpl", tmp,
                             "--db", DEST_DB])
    os.remove(tmp)
    return esito == 0


def stato_stelle():
    """(presente, descrizione) del catalogo stellare."""
    if not os.path.exists(CATALOGO_STELLE):
        return False, ("ASSENTE — senza catalogo stellare non si trovano "
                       "occultazioni. Non e' scaricabile da sorgenti "
                       "pubbliche: va richiesto il pacchetto "
                       "(vedi --packages).")
    return True, umano(os.path.getsize(CATALOGO_STELLE))
