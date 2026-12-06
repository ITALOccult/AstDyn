# Gaia DR3 local catalog for ITALOccultCalc

Pipeline per costruire un catalogo stellare locale da **Gaia DR3** (ESA CDN),
fino a una magnitudine limite `G`, in formato binario compatto interrogabile
localmente (senza rete) da ITALOccultCalc.

## File

| File | Ruolo |
|------|-------|
| `build_gaia_catalog.py` | Download + filtro + merge (Python 3, stdlib) |
| `gaia_plan.tsv` | Piano dei 3386 file ESA ordinati per latitudine eclittica (fascia eclittica prima) |
| `tile_centers.tsv` | Centro RA/Dec dei 768 tile HEALPix (nside=8, NESTED) |
| `gaia_local_catalog.h` | Reader C++ header-only per il catalogo binario |
| `gaia_query.cpp` | CLI di prova (cone query / query per source_id) |

## Fasi

```bash
# 1. Download + filtro (lunga, RIPRENDIBILE). Gira con 2 worker di default.
python3 build_gaia_catalog.py --data-dir /home/michele/gaia download

# 2. Merge dei chunk nei 768 tile binari (pochi minuti, idempotente)
python3 build_gaia_catalog.py --data-dir /home/michele/gaia merge

# Stato / avanzamento
python3 build_gaia_catalog.py --data-dir /home/michele/gaia status
```

### Ripresa dopo interruzione

Il file `manifest.tsv` registra ogni file ESA completato. Rilanciare lo stesso
comando `download` riparte da dove si era interrotto (i file già fatti vengono
saltati, nessun record duplicato). Eventuali file `.tmp` rimasti da un arresto
brusco vengono rimossi all'avvio.

### Avanzamento

- `progress.json` — aggiornato dopo ogni file (done/total, sorgenti, ETA).
- `download.log` — una riga per file completato.
- `catalog.json` / `catalog.index` — indice del catalogo finale.

## Formato del catalogo

- **Record**: 64 byte little-endian, layout `struct.pack("<qddfffffffffi")`:
  `source_id`, `ra_deg`, `dec_deg`, `parallax_mas`, `pmra_mas/yr`,
  `pmdec_mas/yr`, `radial_velocity_km/s`, `G`, `BP`, `RP`, `ruwe`,
  `astrometric_excess_noise`, `astrometric_n_good_obs_al`.
- **Tile**: HEALPix NESTED level 3 (nside=8, 768 tile), `tile = source_id >> 53`.
- **Indice**: `catalog.index` (TSV) — tile, file, n_records, g_min/g_max,
  centro RA/Dec e raggio angolare del tile.

## Uso dal C++ (integrazione ITALOccultCalc)

```cpp
#include "gaia_local_catalog.h"
using namespace gaia_local_catalog;

GaiaLocalCatalog cat;
cat.open("/home/michele/gaia");
auto stars = cat.queryCone(ra_deg, dec_deg, radius_deg, /*max_mag=*/16.0);
for (auto& s : stars) {
    // s.record.ra_deg, s.record.dec_deg, s.record.parallax_mas,
    // s.record.pmra_mas_yr, s.record.pmdec_mas_yr,
    // s.record.phot_g_mean_mag, ... ; s.separation_arcsec
}
```

Compilare la CLI di prova:

```bash
g++ -O2 -std=c++17 gaia_query.cpp -o gaia_query
./gaia_query /home/michele/gaia cone 150.0 -20.0 0.1 16.0
./gaia_query /home/michele/gaia star 3411546266140512128
```

## Note

- Il download è **streaming**: ogni file ESA viene decompresso e filtrato al
  volo, senza mai salvare i CSV compressi su disco (~753 GB in totale).
- Il piano è ordinato per `|latitudine eclittica|` crescente: i file della
  fascia eclittica vengono processati per primi, così le prime porzioni di
  catalogo utili per le occultazioni sono disponibili già a inizio run.
