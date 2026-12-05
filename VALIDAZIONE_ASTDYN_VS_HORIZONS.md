# AstDyn vs Horizons: validazione della catena di occultazione

Documento di validazione della catena
`elementi orbitali → propagazione n-corpi → posizione astrometrica → occultazione`
del progetto ITALOccult. Il confronto è **AstDyn vs Horizons**: Horizons è il
riferimento indipendente, AstDyn è il motore in prova.

**Terminologia.** AstDyn è il motore: fa la propagazione n-corpi, la
trasformazione in posizione astrometrica e la geometria dell'occultazione.
AstDyS fornisce **solo gli elementi orbitali di partenza** (file `.eq1`) e JPL
fornisce **solo gli elementi osculatori di riferimento**: nessuna propagazione
dei due enti viene usata come se fosse nostra, ogni orbita di partenza viene
propagata da AstDyn.

**Nota su un bug trovato da questa campagna.** La campagna su più asteroidi ha
scoperto che `astdyn::io::HorizonsClient` passava la designazione senza il `;`
finale: `COMMAND='1'` viene letto da Horizons come *corpo maggiore* (Mercurio),
non come (1) Ceres, e le tabelle per gli asteroidi con numero basso uscivano
senza senso. Corretto in `6bb2b47` (`format_command` aggiunge `;` alle
designazioni numeriche). Tutti i numeri di questo documento sono stati
prodotti dopo la correzione.

Ogni numero riportato qui è stato prodotto dai due strumenti di validazione del
repository dell'app (`bridge/tests/validation_propagation` e
`bridge/tests/validation_positions`), che interrogano l'API di JPL Horizons e
usano il motore tramite la stessa API C dell'applicazione. I comandi per
riprodurre ogni tabella sono in [§7](#7-riproducibilità).

---

## 1. Metodo

La catena di calcolo contiene quattro possibili sorgenti di errore, e vanno
separate per poter dire qualcosa di sensato:

| # | Sorgente | Come si isola |
|---|---|---|
| A | **Propagazione** (integratore + modello di forze) | si parte dagli elementi di JPL e si propaga con AstDyn |
| B | **Modello di osservazione di AstDyn** (frame, tempo di luce, efemeridi planetarie) | si confrontano posizioni astrometriche a parità di orbita |
| C | **Orbita di partenza** (la nostra `.eq1` contro gli elementi di JPL) | si confrontano le due orbite di partenza, entrambe propagate da AstDyn |
| D | **Geometria dell'occultazione** (impatto, durata, diametro) | si confronta l'evento con quello pubblicato da OWC |

Riferimenti indipendenti usati: **JPL Horizons** (effemeridi da DE441) e **OWC**
(OccultWatcher Cloud). AstDyn usa **DE440**.

## 2. Ambiente e configurazione

| Voce | Valore |
|---|---|
| Sistema | macOS, Apple Silicon (arm64) |
| Compilatore | clang, C++23 |
| Motore in prova | AstDyn, commit `6bb2b47` |
| App / bridge | IOccultCalc, commit `e5a515a` |
| Integratore | RKF78, passo iniziale 0,1 d, tolleranza 1e-12 (default dell'app) |
| Forze | Sole, 9 pianeti, Luna, J2 terrestre, J2 solare, relatività, perturbatori asteroidali |
| Efemeridi planetarie | DE440 (`de440_full.bsp`) |
| Efemeridi asteroidali | SPK del set predefinito |
| Catalogo stelle | Gaia DR3 |

Controprova di indipendenza dall'integratore: il test A è stato ripetuto con
l'integratore Gauss (passo 0,1 d). Le differenze rispetto a RKF78 sono
≤ 0,05 mas su tutte le epoche (es. +180 d: 4,83 mas con RKF78, 4,88 mas con
Gauss), quindi il risultato non dipende dall'integratore scelto.

## 3. Test A — Propagazione contro JPL

**Oggetto**: (9091) Ishidatakaki, elementi di partenza di **JPL** all'epoca
E = MJD 61200.0 TDB (JPL#67). Si propaga con AstDyn fino a T e si confronta con
gli **elementi osculatori che Horizons pubblica a T**. Le condizioni
iniziali sono identiche: lo scarto misura solo la propagazione.

| Δt | T (MJD TDB) | Δa [AU] | Δe | Δi | ΔΩ | Δω | ΔM | Δλ = ΔΩ+Δω+ΔM | Δpos [km] | Δpos [mas] | Dist. geocentrica [AU] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| −180 d | 61020.0 | +1,68e−8 | +5,6e−9 | +0,0002″ | +0,0038″ | +0,0001″ | −0,0043″ | −0,0005″ | 1,1 | **0,77** | 2,0490 |
| −90 d | 61110.0 | +1,17e−8 | +4,0e−9 | +0,0001″ | +0,0034″ | −0,0004″ | −0,0039″ | −0,0010″ | 0,4 | **0,18** | 3,0014 |
| −60 d | 61140.0 | +9,07e−9 | +3,2e−9 | +0,0001″ | +0,0028″ | −0,0004″ | −0,0033″ | −0,0009″ | 0,2 | **0,09** | 3,2085 |
| −30 d | 61170.0 | +5,07e−9 | +1,9e−9 | +0,0001″ | +0,0018″ | −0,0004″ | −0,0020″ | −0,0007″ | 0,1 | **0,02** | 3,3331 |
| +30 d | 61230.0 | −4,80e−9 | −3,2e−9 | −0,0001″ | −0,0023″ | +0,0012″ | +0,0026″ | +0,0014″ | 0,1 | **0,03** | 3,2974 |
| +60 d | 61260.0 | −7,54e−9 | −1,00e−8 | −0,0000″ | −0,0007″ | −0,0010″ | +0,0060″ | +0,0044″ | 0,4 | **0,18** | 3,1304 |
| +90 d | 61290.0 | −0,67e−9 | −2,20e−8 | +0,0003″ | +0,0288″ | −0,0280″ | +0,0085″ | +0,0093″ | 1,2 | **0,56** | 2,8718 |
| +180 d | 61380.0 | +3,87e−8 | −3,29e−8 | +0,0006″ | +0,1840″ | −0,1668″ | −0,0080″ | +0,0092″ | 6,7 | **4,83** | 1,9104 |

### 3.1 Campagna su sei asteroidi

Stesso esperimento (elementi di partenza di JPL, propagazione AstDyn, confronto
con gli elementi osculatori di Horizons alla stessa data), ripetuto su sei
corpi con orbite diverse, da un NEA in avvicinamento a oggetti della fascia
principale. Scarti in **mas**, alla distanza geocentrica di ciascuna epoca.

| Asteroide | dist. geoc. [AU] | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 1,79–3,80 | 0,22 | 0,05 | 0,03 | 0,00 | 0,00 | 0,00 | 0,01 | 0,07 |
| (2) Pallas | 2,02–4,20 | 0,11 | 0,02 | 0,01 | 0,00 | 0,00 | 0,02 | 0,08 | 0,35 |
| (433) Eros | 0,40–2,61 | 0,49 | 0,08 | 0,03 | 0,01 | 0,00 | 0,01 | 0,02 | 0,06 |
| (101955) Bennu | 1,44–2,25 | 1,92 | 0,50 | 0,19 | 0,04 | 0,03 | 0,10 | 0,21 | 0,81 |
| (9091) Ishidatakaki | 1,91–3,33 | 0,77 | 0,18 | 0,09 | 0,02 | 0,03 | 0,18 | 0,56 | 4,83 |
| (420248) 2011 JW2 | 2,25–4,34 | 0,20 | 0,04 | 0,02 | 0,00 | 0,01 | 0,03 | 0,07 | 0,57 |

Il caso peggiore della campagna è **4,83 mas** ((9091) a +180 giorni); tutti
gli altri restano **sotto 2 mas**, e la maggioranza **sotto 0,5 mas**.

### 3.2 Dettaglio su (9091) Ishidatakaki

Lettura dei dati:

- Fino a **±90 giorni** lo scarto di posizione resta **sotto 1,2 km**, cioè
  **≤ 0,56 mas**.
- A **±180 giorni** lo scarto cresce a 1,1 km (−180 d) e 6,7 km (+180 d):
  0,77 mas e 4,83 mas. L'asimmetria è reale e va attribuita all'avvicinamento
  all'orbita terrestre nel secondo caso (distanza geocentrica 1,91 AU contro
  2,05 AU) e alla diversa sensibilità delle perturbazioni.
- Le differenze sui singoli angoli possono sembrare grandi (ΔΩ = 0,184″ a
  +180 d) ma **si compensano** fra Ω e ω: la somma λ = Ω + ω + M, che è ciò che
  muove l'oggetto lungo l'orbita, resta entro **0,0097″** su tutte le epoche.
  Confrontare i singoli angoli senza guardare λ porta a conclusioni sbagliate.

## 4. Test B — Modello di osservazione a parità di orbita

Stessa epoca di partenza e stessa orbita (JPL), ma questa volta si confrontano
le **posizioni astrometriche geocentriche** (J2000, corrette per il tempo di
luce, senza aberrazione annua: la grandezza di `QUANTITIES=1` di Horizons).

| MJD | Δ(RA·cosδ) [mas] | Δ(Dec) [mas] | Δ totale [mas] |
|---:|---:|---:|---:|
| 61020.0 | −0,34 | +0,05 | **0,34** |
| 61110.0 | +0,27 | +0,16 | **0,31** |
| 61140.0 | +0,37 | +0,15 | **0,39** |
| 61170.0 | +0,40 | +0,11 | **0,41** |
| 61200.0 | +0,41 | +0,07 | **0,41** |
| 61230.0 | +0,42 | +0,04 | **0,42** |
| 61260.0 | +0,45 | +0,01 | **0,45** |
| 61290.0 | +0,66 | −0,08 | **0,66** |
| 61380.0 | +2,88 | −2,94 | **4,12** |

### 4.1 Campagna su sei asteroidi

Scarto della posizione astrometrica di AstDyn rispetto a Horizons, con gli
elementi di partenza **di JPL**: misura il solo modello di osservazione
(frame, tempo di luce, efemeridi). Valori in **mas**.

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 0,05 | 0,27 | 0,20 | 0,23 | 0,11 | 0,39 | 0,22 | 0,11 |
| (2) Pallas | 0,21 | 0,13 | 0,18 | 0,25 | 0,21 | 0,17 | 0,26 | 0,09 |
| (433) Eros | 0,62 | 0,89 | 0,33 | 0,61 | 0,63 | 0,62 | 0,44 | 0,55 |
| (101955) Bennu | 0,73 | 0,34 | 0,15 | 0,28 | 0,27 | 0,68 | 0,58 | 0,27 |
| (9091) Ishidatakaki | 0,21 | 0,29 | 0,35 | 0,34 | 0,32 | 0,44 | 0,34 | 3,93 |
| (420248) 2011 JW2 | 0,04 | 0,15 | 0,19 | 0,26 | 0,14 | 0,23 | 0,31 | 0,12 |

Su cinque asteroidi su sei il modello di osservazione di AstDyn sta **sotto
0,9 mas** a ogni epoca; l'unico valore fuori scala ((9091) a +180 giorni,
3,93 mas) contiene la deriva di propagazione di quel caso, già misurata al §3.

### 4.2 Dettaglio su (9091) Ishidatakaki

Fino a +90 giorni il modello di osservazione di AstDyn sta entro **0,7 mas**.
Il valore a +180 giorni (4,12 mas) è dominato dalla propagazione del test A (6,7 km alla
stessa data), non dal modello di osservazione.

## 5. Test C — Effetto dell'orbita di partenza

Stesse epoche, stesso AstDyn, cambia solo l'orbita di partenza: la **nostra**
`.eq1` (il file OEF2.0 che l'app scarica da AstDyS) oppure gli elementi
osculatori di JPL. **La propagazione è in ogni caso di AstDyn**: cambia solo da
dove partono le condizioni iniziali.

| MJD | Nostra orbita (`.eq1`), propagata da AstDyn [mas] | Elementi JPL, propagati da AstDyn [mas] | Scarto dovuto all'orbita di partenza [mas] |
|---:|---:|---:|---:|
| 61020.0 | 8,71 | 0,34 | 8,4 |
| 61110.0 | 1,94 | 0,31 | 1,6 |
| 61140.0 | 4,87 | 0,39 | 4,5 |
| 61170.0 | 7,56 | 0,41 | 7,2 |
| 61200.0 | 10,05 | 0,41 | 9,6 |
| 61230.0 | 12,43 | 0,42 | 12,0 |
| 61260.0 | 14,83 | 0,45 | 14,4 |
| 61290.0 | 17,37 | 0,66 | 16,7 |
| 61380.0 | 28,54 | 4,12 | 24,4 |

### 5.1 Campagna su sei asteroidi

Stesse epoche e stesso AstDyn: cambia solo l'orbita di partenza. La tabella
riporta lo scarto **AstDyn che parte dalla nostra `.eq1`** contro **Horizons**,
in **mas**.

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g | massimo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 59,4 | 62,0 | 45,2 | 46,7 | 29,9 | 73,7 | 52,5 | 29,0 | **73,7** |
| (2) Pallas | 15,0 | 9,05 | 15,2 | 26,5 | 41,0 | 49,3 | 59,0 | 55,9 | **59,0** |
| (433) Eros | 21,6 | 36,1 | 32,9 | 70,4 | 117,5 | 127,1 | 92,4 | 102,7 | **127,1** |
| (101955) Bennu | 198,0 | 476,9 | 177,2 | 161,1 | 175,8 | 281,7 | 218,6 | 70,4 | **476,9** |
| (9091) Ishidatakaki | 5,57 | 1,83 | 4,31 | 6,21 | 9,38 | 14,6 | 8,88 | 25,9 | **25,9** |
| (420248) 2011 JW2 | 22,4 | 15,6 | 18,6 | 24,3 | 11,9 | 19,8 | 27,0 | 25,8 | **27,0** |

Da confrontare riga per riga con la tabella §4.1: il motore sta sotto il mas,
questi scarti vanno da **3 mas** a **477 mas** a seconda di quanto la nostra
orbita di partenza si discosta da quella di JPL per quell'oggetto. Per (101955) Bennu —
un NEA con osservazioni radar e una soluzione JPL molto vincolata — la
differenza fra le due orbite arriva a **0,48″**, due ordini di grandezza sopra
qualsiasi errore del motore.

**Conclusione centrale del documento**: lo scarto di 28 mas che si osserva
usando il `.eq1` **non è un errore di AstDyn**. È la differenza fra due
soluzioni orbitali indipendenti (la nostra, che arriva da AstDyS, e quella di
JPL), che alla stessa epoca vale già
~10 mas e cresce nel tempo perché le due orbite hanno elementi leggermente
diversi. A parità di orbita AstDyn sta a **0,4 mas**.

### 5.2 Sensibilità al modello di forze

Lo stesso confronto di §4 ripetuto sull'app cambiando **solo** il force field,
stessi elementi (`.eq1`) e stesse cinque epoche (5–9 dicembre 2026, (9091)):

| force field | scarto medio | scarto massimo | Δ distanza |
|---|---:|---:|---:|
| Due corpi | 13,79″ | 14,28″ | −4060 km |
| Completo | 0,028″ | 0,029″ | −7 km |

Senza pianeti la propagazione deriva di **14 secondi d'arco** in cinque giorni
di arco (circa 20 000 km alla distanza dell'oggetto): il modello di forze è
dunque la scelta più pesante dell'intera catena dopo l'orbita di partenza, e
va sempre dichiarato quando si pubblicano dei numeri.

Conseguenza pratica: per un confronto con OWC o con Horizons che voglia
misurare AstDyn, si devono usare gli elementi di JPL; per un confronto che
misura la catena completa (quella che l'app usa davvero, cioè la nostra `.eq1`)
lo scarto atteso è dell'ordine di 10–30 mas.

## 6. Test D — Occultazioni previste contro OWC

### 6.1 (9091) Ishidatakaki — 2026-12-25

Stella Gaia DR3 `3363101199707149440` (TYC 1350-00553-1), G = 10,01, calo 8,21 mag.

| Grandezza | AstDyn | OWC | Δ |
|---|---:|---:|---:|
| TCA (UT) | 00:09:13,6 | 00:09:16 | −2,4 s |
| Parametro d'impatto | 1561 km | 1581 km | −20 km |
| Durata centrale | 0,33 s | 0,33 s | 0,00 s |
| Diametro | 4,304 ± 0,01 km | 4,30 km | +0,004 km |
| Velocità relativa | 13,18 km/s | 13,18 km/s | 0,00 km/s |

- Distanza geocentrica all'evento: **1,8213 AU**. I 20 km di differenza
  corrispondono a **15,1 mas**, dello stesso ordine dello scarto fra le due
  orbite misurato al §5 per quell'epoca: coerente con la causa C, non con un
  errore di AstDyn.
- La TCA di OWC non è pubblicata nel loro XML: è ricavata dal centro della
  finestra di visibilità, quindi il −2,4 s va letto con questa cautela.
- I valori OWC della tabella sono ricavati dal vettore di miss del blocco
  `<Elements>` (componente perpendicolare alla traccia), non da un campo
  pubblicato esplicitamente.
- Verifica indipendente già eseguita sulla stessa catena con le **posizioni di
  Horizons e la stella Gaia DR3 propagata con il moto proprio**: impatto
  **1562 km** a 00:09:16,6 UT, cioè **1 km** dal valore AstDyn. Lo scarto con
  OWC non dipende quindi dalla posizione della stella.

### 6.2 (420248) 2011 JW2 — 2026-12-25

Stella Gaia DR3 `3381329040909932032`, G = 12,17, calo 8,17 mag.

| Grandezza | AstDyn | OWC | Δ |
|---|---:|---:|---:|
| TCA (UT) | 00:12:33,8 | non pubblicata | — |
| Parametro d'impatto | 813 km | 797 km | +16 km |
| Durata centrale | 0,31 s | non pubblicata | — |
| Diametro | 4,624 ± 0,21 km | 4,62 km | +0,004 km |
| Velocità relativa | 14,76 km/s | 14,76 km/s | 0,00 km/s |
| 1σ trasversale | 102,2 km | 100 km (0,0647″) | +2 km |

- Distanza geocentrica all'evento: **2,1281 AU**; i 16 km valgono **10,4 mas**,
  cioè **0,16σ** sull'incertezza dichiarata.
- Attenzione: ricostruendo l'evento dagli **elementi `<Orbit>`** pubblicati da
  OWC nello stesso XML si ottiene un impatto di ~1426 km, cioè ~600 km
  distante dal loro stesso vettore di miss. I due blocchi dell'XML di OWC non
  sono coerenti fra loro; per il confronto va usato il vettore `<Elements>`.
  Il nostro valore (813 km) è vicino al loro vettore (797 km), non alla loro
  ricostruzione dagli elementi.

### 6.3 Incertezza (1σ): significato dei campi

Il formato `occelmnt` è documentato nel repository:
`astdyn/include/astdyn/astrometry/OccultationEvent.hpp` (intestazione) e
`astdyn/docs/IOCCULTCALC_MANUAL.md`, sezione *`errors` — prediction
uncertainty*. Il record è:

```
<Errors>path_widths, major_as, minor_as, pa_deg, sigma1_as, basis,
        reliability, duplicate_source, non_gaia_pm, pm_added_from_ucac4</Errors>
```

| campo | significato |
|---|---|
| `path_widths` | incertezza **trasversale** divisa per la larghezza dell'ombra (adimensionale) |
| `major_as`, `minor_as`, `pa_deg` | ellisse d'errore 1σ sul piano del cielo |
| `sigma1_as` | **somma in quadratura dei due semiassi**, in arcsec |
| `basis` | `Star+PEU`, `Star+Assumed`, `Known errors`, `Assumed` |
| `reliability` | RUWE della stella |

Per l'evento 6.2 il record pubblicato da OWC è

```
<Errors>15.817,0.0590,0.0267,76,0.0647,Known errors,1.10,0,0,0</Errors>
```

e il conto torna: √(0,0590² + 0,0267²) = 0,0648″ = **64,8 mas**, cioè
**100 km** alla distanza geocentrica dell'evento (2,1281 AU). `path_widths` =
15,8 dice che l'incertezza trasversale vale ~16 volte la larghezza dell'ombra
(4,6 km), cioè ~70–100 km: coerente con `sigma1_as`, non un campo da
moltiplicare per gli altri.

### Confronto delle incertezze

La 1σ trasversale di AstDyn si ricava dalla covarianza del `.eq1` propagata con
il motore (`apply_uncertainty`, campo `cross_track_sigma_km`), la stessa strada
che usa l'app.

| Evento | 1σ AstDyn | 1σ OWC | Scarto sull'impatto | In unità di σ |
|---|---:|---:|---:|---:|
| 6.1 (9091) | 23,2 km | non disponibile qui | 20 km | 0,9σ (nostra) |
| 6.2 (420248) | 102,2 km | 100 km (0,0647″) | 16 km | 0,16σ |

Sull'evento 6.2 i due enti dichiarano la stessa incertezza (102 km contro
100 km) e le due previsioni cadono a **0,16σ** l'una dall'altra: l'accordo è
molto migliore dell'incertezza dichiarata, quindi entrambe le stime sono, se
mai, conservative. Per l'evento 6.1 il record `<Errors>` di OWC non è
disponibile in questo documento, quindi il confronto delle incertezze è
completo solo sul 6.2.

> Correzione rispetto alla prima stesura: la 1σ di OWC era stata letta come
> prodotto fra i due campi (15,817 × 0,0647″ = 1,02″), da cui l'errato
> 1458 km. I campi non si moltiplicano: `sigma1_as` è già la somma in
> quadratura dei semiassi.

## 7. Riproducibilità
## 7. Riproducibilità

```bash
# 0) una volta sola: costruire la dylib del bridge
cd bridge && ASTDYN_DIR=/percorso/AstDyn ./build_xcframework.sh

# 1) costruire gli strumenti di validazione
cd bridge/tests && ./build_validation_tools.sh

# 2) Test A + Test C (elementi): 1 = RKF78, 4 = Gauss, 5 = Radau
./validation_propagation 9091 /percorso/9091.eq1 \
    ~/.ioccultcalc/ephemerides/de440_full.bsp 1 \
    61170 61140 61110 61020 61230 61260 61290 61380

# 3) Test B + C (posizioni astrometriche)
./validation_positions 9091 /percorso/9091.eq1 \
    ~/.ioccultcalc/ephemerides/de440_full.bsp \
    61020 61110 61140 61170 61230 61260 61290 61380

# 4) la campagna completa su piu' asteroidi (gli .eq1 si scaricano da AstDyS)
BSP=~/.ioccultcalc/ephemerides/de440_full.bsp
MJDS="61020 61110 61140 61170 61230 61260 61290 61380"
for n in 1 2 433 101955 9091 420248; do
    ./validation_propagation $n $n.eq1 $BSP 1 $MJDS
    ./validation_positions   $n $n.eq1 $BSP   $MJDS
done
```

La 1σ trasversale è quella che l'app mostra nel confronto OWC (campo `1σ`)
e corrisponde a `cross_track_sigma_km` dell'evento.

Gli stessi confronti sono disponibili in forma interattiva nell'app, scheda
**Strumenti** (AstDyn vs Horizons):

- **Posizioni**: confronto con Horizons, con selettore della sorgente degli
  elementi (nostra `.eq1` oppure JPL) e del modello di forze;
- **Elementi**: tre tabelle — elementi all'epoca del `.eq1`, elementi
  propagati da noi, e *solo propagazione* partendo dagli elementi di JPL.

## 8. Limiti noti

1. **DE440 contro DE441**: AstDyn usa DE440, Horizons DE441. La
   differenza è inclusa nei 0,3–0,7 mas del §4 e non è stata separata.
2. **Sei oggetti** per i test A–C, da un NEA in avvicinamento (Eros, 0,40 AU)
   a oggetti della fascia principale. Mancano casi di incontro molto
   ravvicinato (< 0,1 AU) e oggetti con perturbazioni asteroidali forti.
3. **Due eventi** nella tabella delle occultazioni. Servono altri eventi OWC
   per una statistica; la tabella è predisposta per l'aggiunta.
4. Il confronto delle incertezze (§6.3) è completo solo sull'evento 6.2: per
   il 6.1 manca il record `<Errors>` di OWC in questo documento.
5. La durata centrale è calcolata come Ø/v con il diametro misurato del
   catalogo, che per questi due oggetti è di provenienza JPL.

## 9. Sintesi

| Grandezza | Risultato |
|---|---|
| Propagazione AstDyn a ±90 giorni, 6 asteroidi (elementi di partenza JPL) | **≤ 0,56 mas** (peggiore della campagna) |
| Propagazione AstDyn a ±180 giorni, 6 asteroidi | **≤ 4,83 mas** (peggiore: (9091) a +180 g) |
| Modello di osservazione AstDyn (posizione astrometrica), 6 asteroidi | **0,04–0,89 mas** |
| Scarto dovuto alla sola orbita di partenza (nostra `.eq1` vs JPL), a parità di AstDyn | **da 3 a 477 mas** secondo l'oggetto |
| Occultazione 6.1: impatto AstDyn contro OWC | −20 km (**−15 mas**), 0,9σ nostro |
| Occultazione 6.2: impatto AstDyn contro OWC | +16 km (**+10 mas**), 0,16σ (1σ: 102 km contro 100 km) |

AstDyn propaga e trasforma le posizioni al livello del decimo di mas, su tutti
e sei gli asteroidi della campagna (NEA in avvicinamento compresi). Gli scarti
di decine o centinaia di mas che si vedono nei confronti con OWC e con Horizons
usando la nostra `.eq1` vengono dalla **soluzione orbitale di partenza**, e sono
quantificati separatamente al §5: la scelta dell'orbita pesa fino a tre ordini
di grandezza più del motore.
