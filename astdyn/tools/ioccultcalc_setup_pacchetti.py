"""Catalogo stellare di ioccultcalc: non ha una sorgente pubblica, viene
distribuito come pacchetto compresso elencato nel manifesto."""

import lzma
import os

from ioccultcalc_setup_costanti import BLOCCO_DECOMPRESSIONE_B, PERCENTO
from ioccultcalc_setup_rete import (
    Avanzamento,
    dice,
    installa,
    scarica,
    sha256_di,
    umano,
)


def pacchetti_disponibili(manifesto):
    """I pacchetti con un indirizzo; None (gia' spiegato) se nessuno."""
    try:
        pacchetti = manifesto["datasets"]["catalog_stars"]["packages"]
    except (KeyError, TypeError):
        dice("  pacchetti: il manifesto non elenca alcun catalogo stellare.")
        return None
    disponibili = [p for p in pacchetti if p.get("url")]
    if not disponibili:
        dice("  pacchetti: nessun catalogo disponibile al momento.")
        for p in pacchetti:
            dice(f"    {p['id']}: {p.get('note', 'in preparazione')}")
        return None
    return disponibili


def pacchetto_richiesto(disponibili, quale):
    """Il pacchetto con id quale; None (gia' spiegato) se non c'e'."""
    scelto = next((p for p in disponibili if p["id"] == quale), None)
    if not scelto:
        dice(f"  pacchetto '{quale}' non disponibile. Disponibili: "
             + ", ".join(p["id"] for p in disponibili))
    return scelto


def pacchetto_predefinito(disponibili):
    """Il pacchetto marcato default, altrimenti il primo."""
    scelto = next((p for p in disponibili if p.get("default")),
                  disponibili[0])
    if len(disponibili) > 1:
        dice("  pacchetti disponibili: "
             + ", ".join(p["id"] for p in disponibili))
        dice(f"  scelgo '{scelto['id']}' (predefinito); "
             "usare --package ID per un altro")
    return scelto


def spazio_sufficiente(scelto, dest):
    """Vero se c'e' posto per l'archivio E per il file espanso."""
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    st = os.statvfs(os.path.dirname(dest))
    libero = st.f_bavail * st.f_frsize
    servono = scelto["compressed_size"] + scelto["uncompressed_size_approx"]
    dice(f"    spazio: {umano(libero)} disponibili, "
         f"~{umano(servono)} necessari")
    if libero < servono:
        dice("    ERRORE: spazio insufficiente")
        return False
    return True


def checksum_corretto(tmp_xz, atteso):
    """Vero se l'archivio ha il checksum atteso (o il manifesto non ne
    da' uno); altrimenti lo cancella."""
    if not atteso:
        return True
    dice("    verifico il checksum...")
    ottenuto = sha256_di(tmp_xz)
    if ottenuto != atteso:
        dice("    ERRORE: checksum non corrispondente.")
        dice(f"      atteso  {atteso}")
        dice(f"      trovato {ottenuto}")
        dice("    Il file e' incompleto o corrotto: non viene installato.")
        os.remove(tmp_xz)
        return False
    dice("    checksum corretto")
    return True


def _copia_espansa(sorgente, destinazione, attesi):
    fatto = 0
    avanzamento = Avanzamento()
    for blocco in iter(lambda: sorgente.read(BLOCCO_DECOMPRESSIONE_B), b""):
        destinazione.write(blocco)
        fatto += len(blocco)
        avanzamento.stampa(f"\r    {umano(fatto)} / ~{umano(attesi)}"
                           f"  ({PERCENTO*fatto/attesi:.0f}%)")


def _espandi(tmp_xz, tmp_db, attesi):
    with lzma.open(tmp_xz, "rb") as sorgente:
        with open(tmp_db, "wb") as destinazione:
            _copia_espansa(sorgente, destinazione, attesi)
    print()


def decompresso(tmp_xz, tmp_db, attesi):
    """Vero se l'archivio e' stato espanso in tmp_db; in caso di errore
    cancella entrambi i file."""
    dice("    decomprimo (richiede alcuni minuti)...")
    try:
        _espandi(tmp_xz, tmp_db, attesi)
    except Exception as e:
        dice(f"    ERRORE nella decompressione: {e}")
        for f in (tmp_xz, tmp_db):
            if os.path.exists(f):
                os.remove(f)
        return False
    return True


def spiega_configurazione():
    """Dice dove ioccultcalc cerca il catalogo e come cambiarlo."""
    dice("    Il percorso predefinito di ioccultcalc e' proprio questo: "
         "nessuna")
    dice("    configurazione necessaria. Per usarne un altro, la chiave e'")
    dice("    catalog_config, che vuole un JSON in linea:")
    dice('      catalog_config: \'{"catalog_type":"sqlite_dr3",'
         '"sqlite_file_path":"..."}\'')


def installa_pacchetto(scelto, dest):
    """Scarica, verifica, espande e installa il pacchetto in dest."""
    dice(f"  catalogo stellare: {scelto['title']} — "
         f"{scelto['stars']:,} stelle")
    dice(f"    compresso {umano(scelto['compressed_size'])}, "
         f"espanso ~{umano(scelto['uncompressed_size_approx'])}")
    if not spazio_sufficiente(scelto, dest):
        return False
    tmp_xz = dest + ".xz.tmp"
    atteso_min = scelto["compressed_size"] // 2
    if not (scarica(scelto["url"], tmp_xz, atteso_min=atteso_min)
            and checksum_corretto(tmp_xz, scelto.get("sha256"))):
        return False
    tmp_db = dest + ".tmp"
    if not decompresso(tmp_xz, tmp_db, scelto["uncompressed_size_approx"]):
        return False
    os.remove(tmp_xz)
    installa(tmp_db, dest)
    spiega_configurazione()
    return True


def fai_packages(contesto):
    """Scarica il catalogo stellare: non ha una sorgente pubblica, viene
    distribuito come pacchetto compresso."""
    contesto.manifesto.carica()
    m = contesto.manifesto.dati
    disponibili = pacchetti_disponibili(m)
    if disponibili is None:
        return False
    scelto = (pacchetto_richiesto(disponibili, contesto.pacchetto)
              if contesto.pacchetto else pacchetto_predefinito(disponibili))
    if not scelto:
        return False
    dest = os.path.expanduser(m["datasets"]["catalog_stars"]["dest_external"])
    if os.path.exists(dest) and not contesto.forza:
        dimensione = umano(os.path.getsize(dest))
        dice(f"  catalogo stellare: gia' presente ({dimensione})"
             " — usare --force per riscaricare")
        return True
    return installa_pacchetto(scelto, dest)
