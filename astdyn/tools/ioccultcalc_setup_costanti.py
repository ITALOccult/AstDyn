"""Costanti di ioccultcalc_setup.py: sorgenti, soglie di verifica, formati."""

UA = "ioccultcalc-setup/1.0 (+https://github.com/ITALOccult/AstDyn)"

# Sorgenti pubbliche stabili
URL_OBSCODES = "https://www.minorplanetcenter.net/iau/lists/ObsCodes.html"
URL_DE440S = (
    "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/"
    "de440s.bsp")
URL_SB441 = (
    "https://ssd.jpl.nasa.gov/ftp/eph/small_bodies/asteroids_de441/"
    "sb441-n16.bsp")

URL_DIAMETRI = (
    "https://ssd-api.jpl.nasa.gov/sbdb_query.api?fields=spkid,full_name,"
    "diameter,albedo,diameter_sigma,class&sb-kind=a"
    "&sb-cdata=%7B%22AND%22%3A%5B%22diameter%7CDF%22%5D%7D")

# Manifesto dei dati esterni. Gli indirizzi stanno li', non nel codice: una
# sorgente puo' cambiare senza richiedere un aggiornamento del programma.
VARIABILE_MANIFESTO = "IOCCULTCALC_MANIFEST"
URL_MANIFESTO_PREDEFINITO = (
    "https://raw.githubusercontent.com/ITALOccult/AstDyn/main/astdyn/data/"
    "manifest.json")

TIMEOUT_MANIFESTO_S = 20
TIMEOUT_DOWNLOAD_S = 60
BLOCCO_LETTURA_B = 1 << 20
BLOCCO_DECOMPRESSIONE_B = 1 << 22
INTERVALLO_AVANZAMENTO_S = 1.0
PERCENTO = 100
BYTE_PER_KB = 1024
UNITA_DIMENSIONE = ("B", "KB", "MB", "GB", "TB")
SECONDI_PER_GIORNO = 86400

# Verifiche sul contenuto scaricato: sotto queste soglie e' una pagina di
# errore, non il dato richiesto.
OBSCODES_MIN_B = 50_000
OBSCODES_MIN_RIGHE = 2000
OBSCODES_NOTI = ("500", "691", "F51", "G96")
DE440S_MIN_B = 20_000_000
SB441_MIN_B = 500_000_000
DIAMETRI_MIN_B = 1_000_000
CONTA_DIAMETRI = (
    "SELECT COUNT(*) FROM allnum_asteroids WHERE diameter_km IS NOT NULL "
    "AND diameter_source != 'H+albedo 0.10'")
LETTURA_FIRMA_B = 8
FIRMA_SPK_B = 4
FIRME_SPK = (b"DAF/", b"NAIF")

DESCRIZIONE = "Installa e aggiorna i dati esterni di ioccultcalc"
# Opzioni si'/no nell'ordine dell'aiuto; --force viene dopo --manifest.
OPZIONI_AZIONE = (
    ("--check", "verifica cosa c'e' e cosa manca (default)"),
    ("--obscodes", "codici osservatorio MPC"),
    ("--ephemerides", "effemeridi planetarie (31 MB)"),
    ("--perturbers", "perturbatori asteroidali (645 MB)"),
    ("--debias", "debiasing dei cataloghi di JPL, Eggl 2020 (37 MB)"),
    ("--catalog", "catalogo asteroidi"),
    ("--diameters", "diametri misurati di JPL SBDB, nel catalogo asteroidi"),
    ("--packages", "pacchetti distribuiti (catalogo stellare)"),
    ("--essential", "il minimo per un sistema funzionante"),
)

# debias_2018.tgz di JPL e' di 10 MB: su linee lente servono minuti.
TIMEOUT_DEBIAS_S = 600
