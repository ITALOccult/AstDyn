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

**Nota su un secondo bug: deflessione gravitazionale della luce.**
`deflessione_relativistica` usava il raggio di Schwarzschild del Sole in km
con il vettore osservatore→Sole in metri: la deflessione usciva 1000 volte
troppo piccola (~4 µas invece di ~4,07 mas a 90° dal Sole visto da 1 AU).
Corretto in `92660ff`, con il test `astdyn/tests/test_light_deflection.cpp`.
Il confronto astrometrico con Horizons (`QUANTITIES=1`) non include la
deflessione, quindi il bridge la disattiva in `ioc_astrometric_place`
(commit `ec9e86b` dell'app). Tutte le tabelle sono state rigenerate con
questi due commit.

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
| Compilatore | clang, C++23 (bridge), C++20 (AstDyn) |
| Motore in prova | AstDyn (ITALOccult/AstDyn), commit `92660ff` (correzione della deflessione) |
| App / bridge | IOccultCalc-app, commit `ec9e86b`; AstDyn come submodule `external/AstDyn` a `92660ff` |
| Integratore | RKF78, passo iniziale 0,1 d, tolleranza 1e-12 (default dell'app) |
| Forze | Sole, 9 pianeti, Luna, J2 terrestre, J2 solare, relatività, perturbatori asteroidali |
| Efemeridi planetarie | DE440 (`de440_full.bsp`) |
| Perturbatori asteroidali | set predefinito di AstDyn: 17 corpi (Plutone e 16 asteroidi maggiori, da Ceres a Vesta), posizioni da elementi kepleriani a J2000; nessun SPK asteroidale (`asteroid_ephemeris_file` vuoto) |
| Deflessione della luce | corretta in AstDyn (`92660ff`); **disattivata** nella posizione astrometrica confrontata con Horizons, che con `QUANTITIES=1` non la include |
| Orbite `.eq1` | AstDyS, epoca MJD 61200,0 TDT per tutti e sei gli oggetti |
| Catalogo stelle | Gaia DR3 |

Controprova di indipendenza dall'integratore: il test A su (9091) è stato
ripetuto con l'integratore Gauss (passo 0,1 d). Le differenze rispetto a RKF78
sono ≤ 0,06 mas su tutte le epoche (−180 d: 0,77 mas con RKF78, 0,71 mas con
Gauss; +180 d: 4,83 mas contro 4,88 mas), quindi il risultato non dipende
dall'integratore scelto.

## 3. Test A — Propagazione contro JPL

**Oggetto**: (9091) Ishidatakaki, elementi di partenza di **JPL** all'epoca
E = MJD 61200.0 TDB (JPL#67). Si propaga con AstDyn fino a T e si confronta con
gli **elementi osculatori che Horizons pubblica a T**. Le condizioni
iniziali sono identiche: lo scarto misura solo la propagazione.

**Come leggere Δpos.** Δpos [km] è la distanza **3D** fra la posizione
eliocentrica propagata da AstDyn e quella ricavata dagli elementi di Horizons
alla stessa data; Δpos [mas] è la stessa distanza divisa per la distanza
geocentrica. Contiene quindi anche la componente **radiale** (lungo la linea
di vista), che non sposta l'oggetto in cielo: è un limite superiore dello
scarto angolare, non lo scarto angolare stesso (quello è misurato al §4).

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
  0,77 mas e 4,83 mas. L'asimmetria è già presente **in km** (un fattore 6),
  quindi la diversa distanza geocentrica (1,91 AU contro 2,05 AU) spiega solo
  una piccola parte della differenza in mas e non la sua origine. La causa è
  nella propagazione in avanti e non è stata isolata: a +180 d crescono
  soprattutto ΔΩ e Δω (vedi sotto), il che indica una differenza nel modello
  di forze di lungo periodo (per esempio i perturbatori asteroidali, che in
  AstDyn vengono da elementi kepleriani, §2), da verificare.
- Le differenze sui singoli angoli possono sembrare grandi (ΔΩ = 0,184″ a
  +180 d) ma **si compensano** fra Ω e ω: la somma λ = Ω + ω + M, che è ciò che
  muove l'oggetto lungo l'orbita, resta entro **0,0093″** su tutte le epoche.
  Confrontare i singoli angoli senza guardare λ porta a conclusioni sbagliate.

## 4. Test B — Modello di osservazione a parità di orbita

Stessa epoca di partenza e stessa orbita (JPL), ma questa volta si confrontano
le **posizioni astrometriche geocentriche** (J2000, corrette per il tempo di
luce, senza aberrazione annua e senza deflessione della luce: la grandezza di
`QUANTITIES=1` di Horizons).

| MJD | Δ(RA·cosδ) [mas] | Δ(Dec) [mas] | Δ totale [mas] |
|---:|---:|---:|---:|
| 61020.0 | +0,20 | +0,05 | **0,21** |
| 61110.0 | +0,25 | +0,16 | **0,30** |
| 61140.0 | +0,32 | +0,15 | **0,35** |
| 61170.0 | −0,32 | +0,11 | **0,34** |
| 61200.0 | +0,35 | +0,07 | **0,35** |
| 61230.0 | −0,31 | +0,04 | **0,31** |
| 61260.0 | −0,44 | +0,01 | **0,44** |
| 61290.0 | −0,33 | −0,08 | **0,34** |
| 61380.0 | +2,61 | −2,94 | **3,93** |

A 61200,0 (l'epoca stessa degli elementi, nessuna propagazione) lo scarto è
0,35 mas: è la parte dovuta al solo modello di osservazione (frame, tempo di
luce, DE440 contro DE441).

### 4.1 Campagna su sei asteroidi

Scarto della posizione astrometrica di AstDyn rispetto a Horizons, con gli
elementi di partenza **di JPL**: misura il solo modello di osservazione
(frame, tempo di luce, efemeridi). Valori in **mas**.

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 0,05 | 0,27 | 0,20 | 0,23 | 0,11 | 0,39 | 0,22 | 0,11 |
| (2) Pallas | 0,21 | 0,13 | 0,18 | 0,25 | 0,20 | 0,17 | 0,26 | 0,09 |
| (433) Eros | 0,62 | 0,89 | 0,33 | 0,62 | 0,63 | 0,63 | 0,44 | 0,56 |
| (101955) Bennu | 0,73 | 0,34 | 0,16 | 0,28 | 0,27 | 0,68 | 0,58 | 0,27 |
| (9091) Ishidatakaki | 0,21 | 0,30 | 0,35 | 0,34 | 0,31 | 0,44 | 0,34 | 3,93 |
| (420248) 2011 JW2 | 0,04 | 0,15 | 0,19 | 0,26 | 0,14 | 0,23 | 0,30 | 0,12 |

All'epoca degli elementi (MJD 61200,0, nessuna propagazione) gli scarti sono
0,31 (Ceres), 0,20 (Pallas), 0,69 (Eros), 0,27 (Bennu), 0,35 (9091) e
0,22 mas (2011 JW2).

Su cinque asteroidi su sei lo scarto sta **sotto 0,9 mas** a ogni epoca;
l'unico valore fuori scala ((9091) a +180 giorni, 3,93 mas) contiene la deriva
di propagazione di quel caso, già misurata al §3.

### 4.2 Dettaglio su (9091) Ishidatakaki

Fino a +90 giorni lo scarto sta entro **0,44 mas**. Il valore a +180 giorni
(3,93 mas) è dominato dalla propagazione del test A (6,7 km alla stessa data,
4,83 mas come limite superiore che include la componente radiale), non dal
modello di osservazione.

## 5. Test C — Effetto dell'orbita di partenza

Stesse epoche, stesso AstDyn, cambia solo l'orbita di partenza: la **nostra**
`.eq1` (il file OEF2.0 che l'app scarica da AstDyS) oppure gli elementi
osculatori di JPL. **La propagazione è in ogni caso di AstDyn**: cambia solo da
dove partono le condizioni iniziali.

Le prime due colonne sono scarti da Horizons. La terza è la **differenza fra
i moduli** delle prime due (non una differenza vettoriale); la quarta è la
distanza angolare fra le due posizioni di AstDyn, cioè l'effetto vettoriale
dell'orbita di partenza.

| MJD | Nostra orbita (`.eq1`), propagata da AstDyn [mas] | Elementi JPL, propagati da AstDyn [mas] | Differenza dei moduli [mas] | Differenza vettoriale `.eq1`−JPL [mas] |
|---:|---:|---:|---:|---:|
| 61020.0 | 5,57 | 0,21 | 5,36 | 5,73 |
| 61110.0 | 1,82 | 0,30 | 1,52 | 2,11 |
| 61140.0 | 4,31 | 0,35 | 3,96 | 4,65 |
| 61170.0 | 6,21 | 0,34 | 5,87 | 6,54 |
| 61200.0 | 8,58 | 0,35 | 8,23 | 8,93 |
| 61230.0 | 9,39 | 0,31 | 9,08 | 9,70 |
| 61260.0 | 14,63 | 0,44 | 14,19 | 15,06 |
| 61290.0 | 8,89 | 0,34 | 8,55 | 9,23 |
| 61380.0 | 25,91 | 3,93 | 21,98 | 28,92 |

### 5.1 Campagna su sei asteroidi

Stesse epoche e stesso AstDyn: cambia solo l'orbita di partenza. La tabella
riporta lo scarto **AstDyn che parte dalla nostra `.eq1`** contro **Horizons**,
in **mas**.

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g | massimo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 59,4 | 62,0 | 45,2 | 46,7 | 29,9 | 73,7 | 52,5 | 29,0 | **73,7** |
| (2) Pallas | 15,0 | 9,05 | 15,2 | 26,5 | 41,0 | 49,3 | 59,0 | 55,9 | **59,0** |
| (433) Eros | 21,6 | 36,1 | 32,9 | 70,4 | 117,5 | 127,1 | 92,4 | 102,6 | **127,1** |
| (101955) Bennu | 198,0 | 476,9 | 177,2 | 161,1 | 175,8 | 281,7 | 218,6 | 70,4 | **476,9** |
| (9091) Ishidatakaki | 5,57 | 1,82 | 4,31 | 6,21 | 9,39 | 14,6 | 8,89 | 25,9 | **25,9** |
| (420248) 2011 JW2 | 22,4 | 15,6 | 18,6 | 24,3 | 11,9 | 19,8 | 27,0 | 25,8 | **27,0** |

Da confrontare riga per riga con la tabella §4.1: il motore sta sotto il mas
(tranne (9091) a +180 g), questi scarti hanno un massimo per oggetto che va da
**26 mas** ((9091)) a **477 mas** ((101955) Bennu) a seconda di quanto la nostra
orbita di partenza si discosta da quella di JPL. Per (101955) Bennu —
un NEA con osservazioni radar e una soluzione JPL molto vincolata — la
differenza fra le due orbite arriva a **0,48″**, due ordini di grandezza sopra
qualsiasi errore del motore.

**Conclusione centrale del documento**: lo scarto di 26 mas che si osserva
su (9091) a +180 giorni usando il `.eq1` **non è un errore di AstDyn**. È
dominato dalla differenza fra due soluzioni orbitali indipendenti (la nostra,
che arriva da AstDyS, e quella di JPL), che all'epoca degli elementi vale già
~9 mas e cresce nel tempo perché le due orbite hanno elementi leggermente
diversi. A parità di orbita AstDyn sta a **0,2–0,44 mas** fino a +90 giorni.

### 5.2 Sensibilità al modello di forze

Lo stesso confronto di §5 (orbita di partenza: la nostra `.eq1`, contro
Horizons) ripetuto cambiando **solo** il modello di forze, su (9091) e cinque
epoche (MJD 61379–61383, 5–9 dicembre 2026). "Due corpi" = solo Sole; "completo"
= le forze del §2. Δ distanza = distanza geocentrica di AstDyn meno quella di
Horizons (valore medio).

| modello di forze | scarto medio | scarto massimo | Δ distanza |
|---|---:|---:|---:|
| Due corpi | 13,68″ | 14,17″ | −4053 km |
| Completo | 0,0287″ | 0,0289″ | −7 km |

Senza pianeti, dopo ~180 giorni di propagazione dall'epoca del `.eq1`, la
posizione è sbagliata di **circa 14 secondi d'arco** (circa 19 000 km alla
distanza dell'oggetto, 1,91 AU) e lo scarto cresce di ~0,24″ al giorno nei
cinque giorni misurati: il modello di forze è dunque la scelta più pesante
dell'intera catena dopo l'orbita di partenza, e va sempre dichiarato quando si
pubblicano dei numeri.

Conseguenza pratica: per un confronto con OWC o con Horizons che voglia
misurare AstDyn, si devono usare gli elementi di JPL; per un confronto che
misura la catena completa (quella che l'app usa davvero, cioè la nostra `.eq1`)
lo scarto atteso dipende dall'oggetto: 2–26 mas per (9091), fino a centinaia
di mas per altri (§5.1).

## 6. Test D — Occultazioni previste contro OWC

### 6.1 (9091) Ishidatakaki — 2026-12-25

Stella Gaia DR3 `3363101199707149440` (TYC 1350-00553-1), G = 10,01, calo 8,21 mag.

La colonna AstDyn usa la **nostra orbita `.eq1`** (quella che l'app usa di
default); la colonna "AstDyn, elementi JPL" ripete la stessa ricerca partendo
dagli elementi osculatori di JPL all'epoca del `.eq1` (MJD 61200,0), con lo
stesso motore e la stessa stella. Le TCA di AstDyn sono calcolate in TDB e
qui convertite in UT con TDB − UTC = 69,18 s.

| Grandezza | AstDyn (`.eq1`) | AstDyn, elementi JPL | OWC | Δ (`.eq1` − OWC) |
|---|---:|---:|---:|---:|
| TCA (UT) | 00:09:13,6 | 00:09:17,1 | 00:09:16 | −2,4 s |
| Parametro d'impatto | 1561,2 km | 1559,3 km | 1581 km | −20 km |
| Durata centrale | 0,37 s | 0,37 s | 0,33 s | +0,04 s |
| Diametro | 4,304 ± 0,01 km | 4,304 km | 4,30 km | +0,004 km |
| Velocità relativa | 13,18 km/s | 13,18 km/s | 13,18 km/s | 0,00 km/s |
| 1σ trasversale | 23,2 km | — | non disponibile | — |

> La durata centrale di questa revisione (0,37 s) è il valore del campo
> `max_duration_s` del motore; la stesura precedente riportava 0,33 s, che
> coincide con Ø/v = 4,304/13,18 = 0,327 s. La differenza fra i due modi di
> calcolarla non è stata indagata qui.

- Distanza geocentrica all'evento: **1,8213 AU**; 1 km vale 0,757 mas.
- **Orbita di partenza.** Passare dalla `.eq1` agli elementi JPL sposta
  l'impatto di soli **1,9 km** e la TCA di **+3,4 s**, cioè ~45 km **lungo**
  la traccia (3,4 s × 13,18 km/s): la differenza fra le due orbite all'evento
  (~29 mas a 61380, §5) è quasi tutta lungo la traccia e si scarica sulla TCA,
  non sull'impatto. Con gli elementi JPL la TCA di AstDyn (00:09:17,1) cade
  a 1,1 s da quella di OWC.
- **I 20 km di impatto non vengono dalla nostra orbita.** Lo scarto con OWC
  resta di **21,7 km** anche con gli elementi JPL, e la verifica con le
  posizioni di Horizons (sotto) dà 1562 km. Tre calcoli indipendenti fra loro
  per l'orbita (`.eq1`, elementi JPL, posizioni Horizons) concordano entro
  3 km; OWC sta a ~20 km da tutti e tre. La causa va cercata nei dati o nel
  metodo di OWC (orbita usata, posizione della stella, convenzione del vettore
  di miss) e non è stata identificata in questo documento.
- La TCA di OWC non è pubblicata nel loro XML: è ricavata dal centro della
  finestra di visibilità, quindi il −2,4 s va letto con questa cautela.
- I valori OWC della tabella sono ricavati dal vettore di miss del blocco
  `<Elements>` (componente perpendicolare alla traccia), non da un campo
  pubblicato esplicitamente.
- Verifica indipendente già eseguita sulla stessa catena con le **posizioni di
  Horizons e la stella Gaia DR3 propagata con il moto proprio**: impatto
  **1562 km** a 00:09:16,6 UT, cioè **1 km** dal valore AstDyn con la `.eq1`
  e 3 km da quello con gli elementi JPL. Questa verifica usa la stessa stella
  Gaia, quindi non esclude un effetto della posizione della stella sullo
  scarto con OWC: esclude solo il motore e l'orbita di partenza.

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
compatibile con l'incertezza dichiarata. Un solo evento non basta per dire se
le stime siano conservative; serve una statistica su più eventi. Per l'evento
6.1 il record `<Errors>` di OWC non è
disponibile in questo documento, quindi il confronto delle incertezze è
completo solo sul 6.2.

> Correzione rispetto alla prima stesura: la 1σ di OWC era stata letta come
> prodotto fra i due campi (15,817 × 0,0647″ = 1,02″), da cui l'errato
> 1458 km. I campi non si moltiplicano: `sigma1_as` è già la somma in
> quadratura dei semiassi.

## 7. Riproducibilità

```bash
# 0) una volta sola: costruire la dylib del bridge dal submodule AstDyn
git submodule update --init --recursive
cd bridge && ./build_xcframework.sh     # ASTDYN_DIR di default: ../external/AstDyn

# 1) costruire gli strumenti di validazione
#    (se una dylib vecchia è già in bridge/tests, cancellarla prima: copiarci
#    sopra quella nuova fa uccidere i processi da macOS per firma non valida)
cd bridge/tests && rm -f libioccultcalc_bridge.dylib && ./build_validation_tools.sh

# 2) Test A + Test C (elementi): 1 = RKF78, 4 = Gauss, 5 = Radau
./validation_propagation 9091 /percorso/9091.eq1 \
    ~/.ioccultcalc/ephemerides/de440_full.bsp 1 \
    61170 61140 61110 61020 61230 61260 61290 61380

# 3) Test B + C (posizioni astrometriche)
./validation_positions 9091 /percorso/9091.eq1 \
    ~/.ioccultcalc/ephemerides/de440_full.bsp \
    61020 61110 61140 61170 61200 61230 61260 61290 61380

# 4) la campagna completa su piu' asteroidi (gli .eq1 si scaricano da AstDyS)
BSP=~/.ioccultcalc/ephemerides/de440_full.bsp
MJDS="61020 61110 61140 61170 61230 61260 61290 61380"
for n in 1 2 433 101955 9091 420248; do
    ./validation_propagation $n $n.eq1 $BSP 1 $MJDS
    ./validation_positions   $n $n.eq1 $BSP   61200 $MJDS
done
```

Le interrogazioni a Horizons possono fallire in modo intermittente: per questa
revisione ogni epoca è stata lanciata da sola, ripetendo fino a tre volte.

La tabella §5.2 (due corpi contro completo) e la riga "elementi JPL" del §6.1
sono state prodotte con due piccoli programmi sulla stessa API C, non ancora
nel repository: §5.2 chiama `ioc_astrometric_place` sulla `.eq1` con tutte le
forze disattivate tranne il Sole e con tutte attive; §6.1 chiama
`ioc_predict_occultation_v2` sugli elementi di `ioc_horizons_elements` a
MJD 61200,0, con il catalogo Gaia DR3 completo e la finestra MJD
61398,95–61399,05.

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
   differenza è inclusa nei 0,2–0,7 mas del §4 all'epoca degli elementi e
   non è stata separata.
2. **Perturbatori asteroidali analitici**: i 17 perturbatori del set
   predefinito sono propagati da elementi kepleriani a J2000, non da un SPK.
   Il loro contributo all'errore a ±180 giorni non è stato misurato.
3. **Sei oggetti** per i test A–C, da un NEA in avvicinamento (Eros, 0,40 AU)
   a oggetti della fascia principale. Mancano casi di incontro molto
   ravvicinato (< 0,1 AU) e oggetti con perturbazioni asteroidali forti.
4. **Due eventi** nella tabella delle occultazioni. Servono altri eventi OWC
   per una statistica; la tabella è predisposta per l'aggiunta.
5. Il confronto delle incertezze (§6.3) è completo solo sull'evento 6.2: per
   il 6.1 manca il record `<Errors>` di OWC in questo documento.
6. La durata centrale del motore (0,37 s per il 6.1) non coincide con Ø/v
   (0,33 s) calcolata con il diametro del catalogo, che per questi due
   oggetti è di provenienza JPL: la differenza è da chiarire.
7. La causa dei ~20 km di scarto con OWC sull'evento 6.1 non è stata
   identificata (§6.1).

## 9. Sintesi

| Grandezza | Risultato |
|---|---|
| Propagazione AstDyn a ±90 giorni, 6 asteroidi (elementi di partenza JPL; distanza 3D, limite superiore) | **≤ 0,56 mas** (peggiore della campagna) |
| Propagazione AstDyn a ±180 giorni, 6 asteroidi | **≤ 4,83 mas** (peggiore: (9091) a +180 g; gli altri ≤ 1,92 mas) |
| Posizione astrometrica AstDyn contro Horizons, elementi JPL, 6 asteroidi, −180…+90 g | **0,04–0,89 mas** |
| Idem, a +180 g | ≤ 0,56 mas, tranne (9091): **3,93 mas** |
| Scarto con la nostra `.eq1` contro Horizons, a parità di AstDyn | massimo per oggetto **da 26 a 477 mas** |
| Occultazione 6.1: impatto AstDyn (`.eq1`) contro OWC | −20 km (**−15 mas**), 0,9σ nostro; con elementi JPL −22 km |
| Occultazione 6.2: impatto AstDyn contro OWC | +16 km (**+10 mas**), 0,16σ (1σ: 102 km contro 100 km) |

A parità di orbita di partenza AstDyn riproduce Horizons a qualche decimo di
mas (0,04–0,89 mas) fino a ±90 giorni, su tutti e sei gli asteroidi della
campagna (NEA in avvicinamento compresi). A ±180 giorni lo scarto resta sotto
2 mas tranne (9091) a +180 giorni (3,9–4,8 mas), da indagare. Gli scarti di
decine o centinaia di mas che si vedono nei confronti con Horizons usando la
nostra `.eq1` vengono dalla **soluzione orbitale di partenza** (§5): la scelta
dell'orbita pesa uno o due ordini di grandezza più del motore. Lo scarto di
~20 km con OWC sull'evento 6.1, invece, non dipende dall'orbita di partenza e
resta da spiegare.
