#!/usr/bin/env python3
"""
ioccultcalc_setup.py — installa e aggiorna i dati esterni di ioccultcalc.

Il sistema dipende da dati che non stanno nel repository: codici osservatorio,
effemeridi planetarie, catalogo asteroidi, catalogo stellare. Senza di essi
funziona lo stesso, ma peggio — e non sempre lo dice. L'esempio misurato: senza
il catalogo degli osservatori le osservazioni vengono ridotte dal geocentro e
il fit orbitale peggiora di un fattore sei (RMS 1.59" invece di 0.26").

Politica, ripresa da update_asteroids.py:
  - si scarica in un file temporaneo, si verifica, e solo allora si installa;
  - un download interrotto non tocca i dati in uso;
  - nulla viene cancellato: gli aggiornamenti sostituiscono, con backup .bak;
  - se un dato manca, lo si dice chiaramente. Mai degradare in silenzio.

Uso:
    ioccultcalc_setup.py                  # --check: cosa c'e' e cosa manca
    ioccultcalc_setup.py --obscodes       # codici osservatorio MPC
    ioccultcalc_setup.py --ephemerides    # effemeridi planetarie (31 MB)
    ioccultcalc_setup.py --perturbers     # perturbatori asteroidali (645 MB)
    ioccultcalc_setup.py --catalog        # catalogo asteroidi (delega)
    ioccultcalc_setup.py --diameters      # diametri misurati (JPL SBDB)
    ioccultcalc_setup.py --debias         # debiasing Eggl 2020 del fit
    ioccultcalc_setup.py --essential      # il minimo per un sistema funzionante
    ioccultcalc_setup.py --force ...      # riscarica anche se presente
"""

import argparse
import sys

from ioccultcalc_setup_costanti import DESCRIZIONE, OPZIONI_AZIONE
from ioccultcalc_setup_dati import (
    BASE,
    fai_catalogo,
    fai_diametri,
    fai_debias,
    fai_ephemerides,
    fai_obscodes,
    fai_perturbers,
    stato_catalogo,
    stato_debias,
    stato_diametri,
    stato_ephem,
    stato_obscodes,
    stato_perturbers,
    stato_stelle,
)
from ioccultcalc_setup_pacchetti import fai_packages
from ioccultcalc_setup_rete import Contesto, Manifesto, dice

# (nome, stato, opzione che lo installa, essenziale)
VOCI = (
    ("codici osservatorio", stato_obscodes, "--obscodes", True),
    ("effemeridi planetarie", stato_ephem, "--ephemerides", True),
    ("catalogo asteroidi", stato_catalogo, "--catalog", True),
    ("diametri misurati", stato_diametri, "--diameters", True),
    ("catalogo stellare", stato_stelle, "--packages", True),
    ("perturbatori asteroidali", stato_perturbers, "--perturbers", False),
    ("debiasing Eggl 2020", stato_debias, "--debias", False),
)


def segno_di(ok, essenziale):
    """Il segno della voce nel riepilogo."""
    if ok:
        return "  ok  "
    return "MANCA" if essenziale else " --  "


def manca_essenziale(voce):
    """Riporta lo stato di una voce; vero se e' essenziale e manca."""
    nome, stato, opzione, essenziale = voce
    ok, info = stato()
    dice(f"[{segno_di(ok, essenziale)}] {nome}")
    dice(f"         {info}")
    if not ok:
        dice(f"         installare con: {opzione}")
    dice("")
    return not ok and essenziale


def controlla():
    """Riporta cosa c'e' e cosa manca fra i dati esterni."""
    dice(f"Dati in {BASE}\n")
    mancano_essenziali = [voce[0] for voce in VOCI if manca_essenziale(voce)]
    if mancano_essenziali:
        dice(f"Mancano dati essenziali: {', '.join(mancano_essenziali)}")
        dice("Per installare il minimo necessario:  "
             "ioccultcalc_setup.py --essential")
    else:
        dice("Tutti i dati essenziali sono presenti.")


def opzioni():
    """Il parser della riga di comando."""
    ap = argparse.ArgumentParser(description=DESCRIZIONE)
    for opzione, aiuto in OPZIONI_AZIONE:
        ap.add_argument(opzione, action="store_true", help=aiuto)
    ap.add_argument("--package", default=None,
                    help="quale pacchetto del catalogo stellare")
    ap.add_argument("--manifest", default=None,
                    help="manifesto da file locale invece che dalla rete")
    ap.add_argument("--force", action="store_true",
                    help="riscarica anche se presente")
    return ap


def operazioni(args):
    """Le installazioni richieste, nell'ordine in cui si eseguono."""
    if args.essential:
        return [fai_obscodes, fai_ephemerides, fai_catalogo, fai_diametri]
    richieste = ((args.obscodes, fai_obscodes),
                 (args.ephemerides, fai_ephemerides),
                 (args.perturbers, fai_perturbers),
                 (args.debias, fai_debias),
                 (args.catalog, fai_catalogo),
                 (args.diameters, fai_diametri),
                 (args.packages, fai_packages))
    return [operazione for scelta, operazione in richieste if scelta]


def installa_richiesti(args, contesto):
    """Esegue le installazioni richieste; esce con 1 se una fallisce."""
    if args.essential:
        dice("Installazione del minimo necessario:\n")
    esiti = [operazione(contesto) for operazione in operazioni(args)]
    dice("")
    if all(esiti):
        dice("Fatto.")
    else:
        dice("Alcune operazioni non sono riuscite: rivedere i messaggi sopra.")
        sys.exit(1)


def main():
    """Verifica (predefinito) o installa i dati esterni richiesti."""
    args = opzioni().parse_args()
    contesto = Contesto(Manifesto(args.manifest), args.force, args.package)
    if args.manifest:
        contesto.manifesto.carica()
    if args.check or not operazioni(args):
        controlla()
        return
    installa_richiesti(args, contesto)


if __name__ == "__main__":
    main()
