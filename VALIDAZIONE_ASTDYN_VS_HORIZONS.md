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

Ogni numero riportato qui è stato prodotto dai due strumenti di validazione del
repository dell'app (`bridge/tests/validation_propagation` e
`bridge/tests/validation_positions`), che interrogano l'API di JPL Horizons e
usano il motore tramite la stessa API C dell'applicazione, oppure dai piccoli
programmi descritti in [§7](#7-riproducibilità), dove sono indicati anche i
comandi per riprodurre ogni tabella.

### Errori trovati e corretti da questa campagna

Tutti i numeri di questo documento sono stati prodotti **dopo** le correzioni
1–12 (AstDyn `0ca1a7d`, app `d4befba`). Dopo le correzioni 13–20 (AstDyn
`6660635`, app con submodule a `6660635`) la campagna completa (test A, B, C,
eventi, confronto AstDyS) è stata rifatta il 2026-12-05 alle 17:58 UTC: tutti i
valori sono **identici** a quelli pubblicati qui, salvo una cifra di `de` di
(433) Eros a −180 g (−1,979e-12 → −1,978e-12), senza effetto sui mas. Il rapporto del controllo qualità, con
script, dati grezzi e log di ogni numero, è in
[`astdyn/docs/qc/2026-12-05/`](astdyn/docs/qc/2026-12-05/RAPPORTO_CONTROLLO_QUALITA.md).

| # | Errore | Effetto prima della correzione | Commit |
|---|---|---|---|
| 1 | `HorizonsClient` passava la designazione senza `;`: `COMMAND='1'` è Mercurio, non (1) Ceres | tabelle senza senso per i numeri bassi | AstDyn `6bb2b47` |
| 2 | Deflessione della luce: raggio di Schwarzschild in km con distanze in m | deflessione 1000 volte troppo piccola | AstDyn `92660ff` |
| 3 | Deflessione della luce: verso e dipendenza dall'elongazione ψ sbagliati (verso il Sole, ∝ sinψ(1+cosψ) invece che via dal Sole, ∝ cot(ψ/2)) | a 10° dal Sole 1,4 mas invece di 46,5; uguale solo a 90° | AstDyn `3887a32` (test con valori ERFA) |
| 4 | Perturbatori asteroidali: `AstDynEngine` azzerava l'SPK indicato e la propagazione usava la tabella analitica di default, con elementi errati (Cerere a ~4,5 AU dal posto vero) | (9091) a +180 g: 6,7 km (4,83 mas) | AstDyn `ad08c02`, app `0fc1137` (SPK `sb441-n16.bsp` di default) |
| 5 | Istante chiesto a Horizons con 6 decimali sul JD (86 ms) | ~0,4 mas di scarto sistematico lungo la traccia | AstDyn `1662ef2` |
| 6 | Nome dell'oggetto non letto dai `.eq1` di AstDyS (manca `! Object`) | diametro da H invece di quello misurato: durata 0,37 s invece di 0,33 s per (9091) | AstDyn `f4934ae`, app `aad451c` |
| 7 | `validation_positions`: `cos(δ)` con δ in gradi | componente in RA sbagliata nelle tabelle di campagna B e C della stesura precedente | app `423c9cf` |
| 9 | Tabella analitica dei 17 perturbatori con elementi errati (Cerere a 4,5 AU dal posto vero) e GM sbagliati dall'1 al 68% (valgono anche con l'SPK, che dà solo le posizioni) | (9091) a +180 g: 6,7 km senza SPK | AstDyn `394e7f7` (elementi AstDyS-2, GM della JPL IOM 392R-21-005) |
| 10 | Liste dei perturbatori (`include_asteroids_list`, `exclude_asteroids_list`) lette ma ignorate; il bersaglio poteva attrarre se stesso | con una lista non si caricava nessun perturbatore | AstDyn `97d28e1`, app `8ed5185` |
| 11 | SPK dei perturbatori azzerato anche nella propagazione della covarianza (STT) | con 50 perturbatori, 34 scartati | AstDyn `51b34d3` |
| 12 | Espressioni Eigen su temporanei (`auto x = v.to_eigen_si() / k`): comportamento indefinito, trovato con AddressSanitizer | nessuno misurabile finora (numeri identici prima e dopo) | AstDyn `0ca1a7d` |
| 8 | Il confronto astrometrico con Horizons (`QUANTITIES=1`) non deve includere la deflessione | 2–3,5 mas dopo la correzione 2 | app `ec9e86b` |
| 13 | Interruttori dell'app senza effetto: durata minima (scartava tutto sopra 0,1 s), calo minimo di magnitudine (mai applicato), moto proprio e parallasse della stella (mai letti) | evento (9091) da 0,33 s scartato con limite 0,2 s; calo 8,21 mag accettato con limite 9 mag; impatto 1563,9 km anche senza moto proprio (corretto: 1451,8 km; calcolo indipendente 1451,0 km) | AstDyn `4f76aaa`, app `b4db776` |
| 14 | UT1−UTC fermo a −0,150 s per ogni data dopo il 2025 (nessun file IERS caricato) | evento (9091): con il file IERS UT1−UTC = −0,1146 s e longitudine dell'ombra al TCA −0,000148° (~14 m) | AstDyn `5a1f214`, app `4d88f33` |
| 15 | Integratori AAS e GRKN costruiti con parametri sbagliati nel bridge | AAS: 910 s di CPU e 49 milioni di km di errore a +30 g; corretto: 0,01 mas a +30 g, 0,45 mas a +180 g | app `1c8afd9` |
| 16 | Keplero: nessuna convergenza per alcuni M con e ≥ 0,98, e uso silenzioso di E = M | su 36 000 valori di M: 30/265/274/518 casi non convergenti a e = 0,98/0,99/0,995/0,999; corretto: 0, residuo massimo 8,9e-16 | AstDyn `02b6e3d` |
| 17 | IOD di Gauss: vettori dell'osservatore in metri divisi per l'AU in km | (203) Pompeja: a = −0,000001 AU, e = 1,8e9; corretto: a = 2,487 AU, e = 0,016, i = 3,215° (AstDyS 2,7385 AU, 0,0611, 3,1721°) | AstDyn `828acfa` |
| 18 | `OrbFitRWOParser::parse` lanciava sempre un'eccezione | file `.rwo` illeggibili da `ParserFactory` | AstDyn `db909ac` |
| 19 | J2 terrestre: segnaposto radiale, posizione della Terra sbagliata e frame equatoriale in integrazione eclittica | nessun effetto misurabile sui sei oggetti (vedi sopra); il test analitico a 7000 km passa a 1e-6 | AstDyn `115d6dc` |
| 20 | Yarkovsky: `include_yarkovsky` non letto da nessun modello di forze | (99942) Apophis, Horizons JPL#220, ±1 e ±2 anni: 8,90 km senza il termine, 0,063 km con il modello A1/A2 di JPL | AstDyn `6660635` |
| 21 | App: campo `<Elements>` di OWC letto come vettore 3D (ora, x, y) invece che come elementi besseliani; 1σ di OWC presa dal primo campo di `<Errors>` | (9091): impatto OWC 1581 km invece di 1563,79 km, cioè lo scarto di 15–17 km attribuito a OWC | app `ae96f6a`, `01bbe3b` |
| 22 | AAS: uscita silenziosa al limite di passi, con lo stato di un istante precedente etichettato con l'epoca richiesta | due corpi, 10 anni, precisione 1e-6: 110° di anomalia media | AstDyn `58e71e6` |
| 23 | AAS: tempo fermo all'inizio del passo per tutti i kick | (9091) un anno, precisione 1e-4: 4,87 km → 0,009 km | AstDyn `58e71e6` |
| 24 | GRKN64: forze valutate con velocità nulla | (9091) un anno 1,48 → 0,010 km; Icarus dopo il perielio 108 → 0,046 km | AstDyn `58e71e6` |
| 25 | Nutazione IAU 2000B ridotta a 20 termini, origine CIO approssimata (s = −XY/2), moto polare non applicato | matrice GCRS→ITRS 324–477 mas (10–15 m a terra) da ERFA nel 2025–2026; traccia d'ombra degli eventi del 2026-12-25 spostata di 6–8 m in media, al massimo 12 m; impatto e TCA invariati | AstDyn `8b414df` (IAU 2000A completa, s06, x_p e y_p IERS; ERFA entro 0,02 µas) |
| 26 | `j2000_to_icrs()` nel verso inverso (ICRS→J2000) | 46 mas, nessun chiamante | AstDyn `cf58310` |
| 27 | Due tabelle di GM: la dinamica usava Marte senza satelliti e Saturno, Urano, Nettuno di un'altra effemeride | fino a 1,3e−6 relativo; nessun effetto visibile sulla campagna (< 0,01 mas) | AstDyn `e5ed6fe` (DE440, NAIF `gm_de440.tpc`) |
| 28 | Terra o Luna sostituite in silenzio dal baricentro Terra-Luna se mancano nell'SPK | nessuno con `de440_full.bsp`, che li contiene | AstDyn `1354eb3` (eccezione) |

---

## 1. Metodo

La catena di calcolo contiene quattro possibili sorgenti di errore, e vanno
separate per poter dire qualcosa di sensato:

| # | Sorgente | Come si isola |
|---|---|---|
| A | **Propagazione** (integratore + modello di forze) | si parte dagli elementi di JPL e si propaga con AstDyn |
| B | **Modello di osservazione di AstDyn** (frame, tempo di luce, efemeridi planetarie) | si confrontano posizioni astrometriche a parità di orbita |
| C | **Orbita di partenza** (la nostra `.eq1` contro gli elementi di JPL) | si confrontano le due orbite di partenza, entrambe propagate da AstDyn |
| D | **Geometria dell'occultazione** (impatto, durata, diametro) | si confronta l'evento con un calcolo indipendente e con quello pubblicato da OWC |

Riferimenti indipendenti usati: **JPL Horizons** (effemeridi da DE441), un
calcolo in **Python con astropy/erfa** a partire dai vettori di Horizons e
dalla stella Gaia (§6), **AstDyS** (servizio di effemeridi, §5.3) e **OWC**
(OccultWatcher Cloud). AstDyn usa **DE440**.

## 2. Ambiente e configurazione

| Voce | Valore |
|---|---|
| Sistema | macOS, Apple Silicon (arm64) |
| Compilatore | clang, C++23 (bridge e AstDyn, `CMakeLists.txt:31`) |
| Motore in prova | AstDyn (ITALOccult/AstDyn), commit `0ca1a7d` |
| App / bridge | IOccultCalc-app, commit `d4befba`; AstDyn come submodule `external/AstDyn` a `0ca1a7d` |
| Integratore | RKF78, passo iniziale 0,1 d, tolleranza 1e-12 (default dell'app) |
| Forze | Sole, 9 pianeti, Luna, J2 terrestre, J2 solare, relatività, perturbatori asteroidali |
| Efemeridi planetarie | DE440 (`de440_full.bsp`) |
| Perturbatori asteroidali | Plutone e i 16 asteroidi più massivi di DE441; posizioni da `sb441-n16.bsp` (default del bridge se installato in `~/.ioccultcalc/ephemerides`), altrimenti dalla tabella analitica (elementi AstDyS-2 a MJD 61200, entro 7e-6 AU all'epoca e 6e-3 AU dopo un anno rispetto a sb441-n16); GM della JPL IOM 392R-21-005 (DE441). Nell'app si possono scegliere 50, 100 o tutti i 373 perturbatori di DE441 (`sb441-n373s.bsp`): effetto ≤ 0,25 mas sul test A, ≤ 0,1 km sull'evento 6.1 (rapporto QC §2) |
| Deflessione della luce | forma ERFA (`3887a32`); **disattivata** nella posizione astrometrica confrontata con Horizons, che con `QUANTITIES=1` non la include; attiva nelle occultazioni, su stella e asteroide |
| Orbite `.eq1` | AstDyS, epoca MJD 61200,0 TDT per tutti e sei gli oggetti; identiche a quelle che AstDyS pubblica il 5 dicembre 2026 |
| Catalogo stelle | Gaia DR3 |

Controprova di indipendenza dall'integratore: il test A su (9091) è stato
ripetuto con l'integratore Gauss (passo 0,1 d), che dà **0,00 mas** a tutte le
epoche (Δa ≤ 5e-11 AU). RKF78 con la tolleranza di default 1e-12 dà al
massimo 0,07 mas (§3); con tolleranza 1e-13 scende anch'esso a 0,00 mas
(−180 d e +180 d verificati). Il residuo di RKF78 è quindi errore di
integrazione, e la tolleranza di default è il primo parametro da stringere
se serve andare sotto 0,1 mas.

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
| −180 d | 61020.0 | +1,75e−9 | +4,90e−10 | +0,0000″ | −0,0002″ | +0,0006″ | −0,0005″ | +0,0000″ | 0,1 | **0,07** | 2,0490 |
| −90 d | 61110.0 | +1,45e−9 | +2,76e−10 | +0,0000″ | −0,0002″ | +0,0007″ | −0,0005″ | +0,0000″ | 0,0 | **0,02** | 3,0014 |
| −60 d | 61140.0 | +1,44e−9 | +2,74e−10 | +0,0000″ | −0,0002″ | +0,0007″ | −0,0005″ | +0,0000″ | 0,0 | **0,01** | 3,2085 |
| −30 d | 61170.0 | +8,33e−10 | +6,99e−11 | +0,0000″ | −0,0001″ | +0,0004″ | −0,0003″ | +0,0000″ | 0,0 | **0,00** | 3,3331 |
| +30 d | 61230.0 | −4,20e−12 | −1,50e−12 | +0,0000″ | +0,0000″ | +0,0000″ | +0,0000″ | +0,0000″ | 0,0 | **0,00** | 3,2974 |
| +60 d | 61260.0 | +6,41e−11 | −4,18e−12 | +0,0000″ | +0,0000″ | +0,0000″ | +0,0000″ | +0,0000″ | 0,0 | **0,00** | 3,1304 |
| +90 d | 61290.0 | −2,31e−9 | −3,91e−10 | +0,0000″ | +0,0005″ | −0,0015″ | +0,0013″ | +0,0003″ | 0,0 | **0,02** | 2,8718 |
| +180 d | 61380.0 | −4,04e−9 | +8,74e−10 | +0,0000″ | +0,0003″ | −0,0016″ | +0,0014″ | +0,0001″ | 0,1 | **0,07** | 1,9104 |

Prima della correzione dei perturbatori asteroidali (errore 4) lo stesso test
dava 1,1 km (0,77 mas) a −180 giorni e **6,7 km (4,83 mas)** a +180 giorni,
con ΔΩ = +0,184″ e Δω = −0,167″: (9091) passa a 0,15 AU da Cerere attorno a
MJD 61298, e la tabella analitica metteva Cerere nel posto sbagliato.

### 3.1 Campagna su sei asteroidi

Stesso esperimento (elementi di partenza di JPL, propagazione AstDyn, confronto
con gli elementi osculatori di Horizons alla stessa data), ripetuto su sei
corpi con orbite diverse, da un NEA in avvicinamento a oggetti della fascia
principale. Δpos in **mas** (fra parentesi in km), alla distanza geocentrica
di ciascuna epoca.

| Asteroide | dist. geoc. [AU] | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 1,79–3,80 | 0,08 | 0,01 | 0,01 | 0,00 | 0,00 | 0,00 | 0,01 | 0,05 |
| (2) Pallas | 2,02–4,20 | 0,10 | 0,01 | 0,01 | 0,00 | 0,00 | 0,00 | 0,08 | 0,34 |
| (433) Eros | 0,40–2,61 | 0,04 | 0,01 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (101955) Bennu | 1,44–2,25 | 1,85 | 0,50 | 0,20 | 0,04 | 0,03 | 0,11 | 0,24 | 0,90 |
| (9091) Ishidatakaki | 1,91–3,33 | 0,07 | 0,02 | 0,01 | 0,00 | 0,00 | 0,00 | 0,02 | 0,07 |
| (420248) 2011 JW2 | 2,25–4,34 | 0,14 | 0,01 | 0,01 | 0,00 | 0,00 | 0,00 | 0,07 | 0,55 |

Cinque asteroidi su sei stanno **sotto 0,6 mas** fino a ±180 giorni, e sotto
0,1 mas fino a ±90 giorni. Bennu è il caso peggiore (1,85 mas a −180 giorni) perché
qui le forze non gravitazionali sono spente: con la pressione di radiazione
(AMRAT di JPL SBDB) scende a 0,47 mas (§3.1-bis).

### 3.1-quater Tolleranza di default 1e-14 (2026-12-05, sesto giro QC)

Dal 2026-12-05 la tolleranza di default è 1e-14 (prima 1e-12 nell'app). Stesso test A con la
nuova tolleranza (`astdyn/docs/qc/2026-12-05/data/campagna_giro6/`):

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (2) Pallas | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (433) Eros | 0,04 | 0,01 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (101955) Bennu | 1,85 | 0,50 | 0,20 | 0,04 | 0,03 | 0,11 | 0,24 | 0,90 |
| (9091) Ishidatakaki | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (420248) 2011 JW2 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |

Rispetto alla tabella sopra (1e-12) cinque asteroidi scendono a 0,00 mas, salvo Eros (0,04 a
−180 g, invariato); Bennu non cambia. Eventi: (9091) invariato; (420248) con elementi JPL
847,4 km (0,4 km dal calcolo indipendente, prima 0,2 km).

### 3.1-bis Forze non gravitazionali (Bennu, Apophis)

Stesso test A, con le forze non gravitazionali attivate con i valori che JPL
SBDB pubblica (letti il 2026-12-05): (101955) Bennu, soluzione JPL#118, solo
pressione di radiazione con AMRAT = 2,635943157e-6 m²/kg; (99942) Apophis,
soluzione JPL#220, A1 = 4,999999873689e-13 e A2 = −2,901766720242e-14 AU/d²
(`.eq1` di Apophis da AstDyS, epoca MJD 61200). Δpos in mas. Comando:
`astdyn/docs/qc/2026-12-05/scripts/nongrav_test_a.sh`, dati in
`data/forze_non_gravitazionali/`.

| Oggetto | Modello | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (101955) Bennu | solo gravità | 1,85 | 0,50 | 0,20 | 0,04 | 0,03 | 0,11 | 0,24 | 0,90 |
| (101955) Bennu | + pressione di radiazione | **0,47** | 0,10 | 0,04 | 0,01 | 0,01 | 0,02 | 0,04 | **0,11** |
| (99942) Apophis | solo gravità | 1,50 | 0,32 | 0,12 | 0,02 | 0,02 | 0,10 | 0,27 | 1,87 |
| (99942) Apophis | + A1, A2 (Yarkovsky) | **0,01** | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | **0,02** |

Per Bennu, l'header di Horizons stampa AMRAT = .00000026 (dieci volte meno di
SBDB): con quel valore il test A a −180 g dà 1,71 mas, con quello di SBDB
0,47 mas. Il residuo di Bennu viene dal modello termofisico di Yarkovsky della
soluzione JPL#118 (Farnocchia et al. 2021), che JPL non pubblica come A1/A2 e
che AstDyn non riproduce. Nella campagna dei sei asteroidi (tabella sopra) le
forze non gravitazionali restano spente, come nei default dell'app.

### 3.1-ter Integratori verificati uno a uno (2026-12-05)

Ogni integratore è stato controllato nel codice, per ordine di convergenza a passo fisso su
Keplero esatto e contro Horizons su (9091) e (1566) Icarus a +30…+3000 giorni (rapporto QC §10).
Corretti: Radau (passo intero al posto dei mezzi passi: 4,15 → 0,00024 km su dieci anni a due
corpi), SABA4 (riscritto con deriva kepleriana: era di 2° ordine), AAS (forze dipendenti dalla
velocità nel kick: Icarus 54,1 → 0,91 km a 3000 g), GRKN (`integrate_at`), uscite silenziose di
Gauss, GRKN e OrbFit. Ordini misurati: RK4 4,0, RKF78 8,2, Gauss 6,0, Radau 5,7, GRKN64 5,9,
AAS 4,0. Con i parametri di default, a 3000 giorni su (9091): Gauss, GRKN, AAS, SABA4 0,14–0,15 km,
Radau 0,07 km, RKF78 a 1e-12 41 km (0,067 km a 1e-14). Le tabelle di questo documento usano RKF78
a 1e-12 e Gauss fino a ±180 giorni e non cambiano.

### 3.2 Dettaglio su (9091) Ishidatakaki

- Lo scarto di posizione resta **≤ 0,1 km** a tutte le epoche, cioè
  **≤ 0,07 mas**; a ±30–60 giorni è sotto il metro di risoluzione dello
  strumento (0,0 km).
- La somma λ = Ω + ω + M, che è ciò che muove l'oggetto lungo l'orbita, resta
  entro **0,0003″** su tutte le epoche; anche i singoli angoli stanno entro
  0,0016″.

## 4. Test B — Modello di osservazione a parità di orbita

Stessa epoca di partenza e stessa orbita (JPL), ma questa volta si confrontano
le **posizioni astrometriche geocentriche** (J2000, corrette per il tempo di
luce, senza aberrazione annua e senza deflessione della luce: la grandezza di
`QUANTITIES=1` di Horizons).

| MJD | Δ(RA·cosδ) [mas] | Δ(Dec) [mas] | Δ totale [mas] |
|---:|---:|---:|---:|
| 61020.0 | −0,06 | −0,03 | **0,07** |
| 61110.0 | −0,02 | −0,01 | **0,02** |
| 61140.0 | −0,01 | +0,00 | **0,01** |
| 61170.0 | +0,00 | +0,00 | **0,00** |
| 61200.0 | +0,00 | +0,00 | **0,00** |
| 61230.0 | +0,00 | +0,00 | **0,01** |
| 61260.0 | +0,00 | +0,00 | **0,00** |
| 61290.0 | −0,01 | +0,00 | **0,01** |
| 61380.0 | −0,02 | −0,01 | **0,02** |

A 61200,0 (l'epoca stessa degli elementi, nessuna propagazione) lo scarto è
**0,00 mas**: frame, tempo di luce e DE440 contro DE441 non lasciano un
residuo visibile al centesimo di mas. La stesura precedente riportava
0,3–0,7 mas: venivano quasi tutti dall'istante arrotondato chiesto a Horizons
(errore 5).

### 4.1 Campagna su sei asteroidi

Scarto della posizione astrometrica di AstDyn rispetto a Horizons, con gli
elementi di partenza **di JPL**. Valori in **mas**; nell'ultima colonna lo
scarto all'epoca degli elementi (MJD 61200,0).

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g | epoca |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 0,05 | 0,01 | 0,01 | 0,01 | 0,01 | 0,01 | 0,01 | 0,02 | 0,01 |
| (2) Pallas | 0,09 | 0,01 | 0,01 | 0,01 | 0,00 | 0,01 | 0,07 | 0,32 | 0,00 |
| (433) Eros | 0,03 | 0,00 | 0,00 | 0,01 | 0,01 | 0,01 | 0,00 | 0,00 | 0,01 |
| (101955) Bennu | 1,87 | 0,63 | 0,32 | 0,16 | 0,14 | 0,12 | 0,06 | 0,54 | 0,14 |
| (9091) Ishidatakaki | 0,07 | 0,02 | 0,01 | 0,00 | 0,01 | 0,00 | 0,01 | 0,02 | 0,00 |
| (420248) 2011 JW2 | 0,04 | 0,01 | 0,01 | 0,00 | 0,00 | 0,01 | 0,05 | 0,18 | 0,00 |

Su cinque asteroidi su sei lo scarto sta **sotto 0,35 mas** a ogni epoca, e
all'epoca degli elementi è ≤ 0,01 mas. Bennu sta sotto 1,9 mas e segue la
propagazione del §3.1 (1,85 mas a −180 giorni).

### 4.2 Dettaglio su (9091) Ishidatakaki

Lo scarto sta entro **0,07 mas** a tutte le epoche, con la stessa forma del
test A: il modello di osservazione non aggiunge niente di misurabile.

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
| 61020.0 | 8,93 | 0,07 | 8,86 | 9,00 |
| 61110.0 | 2,27 | 0,02 | 2,25 | 2,25 |
| 61140.0 | 5,27 | 0,01 | 5,26 | 5,27 |
| 61170.0 | 7,97 | 0,00 | 7,97 | 7,97 |
| 61200.0 | 10,47 | 0,00 | 10,47 | 10,47 |
| 61230.0 | 12,84 | 0,01 | 12,83 | 12,85 |
| 61260.0 | 15,28 | 0,00 | 15,28 | 15,28 |
| 61290.0 | 18,04 | 0,01 | 18,03 | 18,03 |
| 61380.0 | 31,84 | 0,02 | 31,82 | 31,82 |

### 5.1 Campagna su sei asteroidi

Stesse epoche e stesso AstDyn: cambia solo l'orbita di partenza. La tabella
riporta lo scarto **AstDyn che parte dalla nostra `.eq1`** contro **Horizons**,
in **mas**.

| Asteroide | −180 g | −90 g | −60 g | −30 g | epoca | +30 g | +60 g | +90 g | +180 g | massimo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 95,3 | 69,9 | 67,3 | 66,1 | 66,0 | 67,2 | 70,0 | 75,0 | 118,6 | **118,6** |
| (2) Pallas | 17,7 | 22,3 | 25,1 | 28,9 | 34,1 | 41,3 | 51,2 | 62,8 | 57,2 | **62,8** |
| (433) Eros | 19,8 | 34,9 | 34,2 | 76,8 | 107,2 | 122,9 | 127,8 | 126,1 | 104,7 | **127,8** |
| (101955) Bennu | 309,1 | 481,9 | 490,3 | 456,6 | 395,6 | 332,0 | 282,7 | 252,6 | 266,6 | **490,3** |
| (9091) Ishidatakaki | 8,9 | 2,3 | 5,3 | 8,0 | 10,5 | 12,8 | 15,3 | 18,0 | 31,8 | **31,8** |
| (420248) 2011 JW2 | 50,4 | 31,7 | 28,7 | 26,8 | 25,5 | 24,9 | 24,8 | 25,5 | 35,2 | **50,4** |

Da confrontare riga per riga con la tabella §4.1: il motore sta sotto 0,35 mas
(Bennu sotto 1,9 mas), questi scarti hanno un massimo per oggetto che va da
**31,8 mas** ((9091)) a **490 mas** ((101955) Bennu) a seconda di quanto la
nostra orbita di partenza si discosta da quella di JPL. All'epoca degli
elementi, dove non c'è propagazione, valgono già da 10,5 a 395,6 mas: è la
differenza fra le due soluzioni orbitali.

**Conclusione centrale del documento**: lo scarto di decine o centinaia di mas
che si osserva usando il `.eq1` **non è un errore di AstDyn**. È la differenza
fra due soluzioni orbitali indipendenti (la nostra, che arriva da AstDyS, e
quella di JPL). A parità di orbita AstDyn riproduce Horizons a **0,00–0,32 mas**
su cinque asteroidi su sei fino a ±180 giorni.

### 5.2 Sensibilità al modello di forze

Lo stesso confronto di §5 (orbita di partenza: la nostra `.eq1`, contro
Horizons) ripetuto cambiando **solo** il modello di forze, su (9091) e cinque
epoche (MJD 61379–61383, 5–9 dicembre 2026). "Due corpi" = solo Sole; "completo"
= le forze del §2. Δ distanza = distanza geocentrica di AstDyn meno quella di
Horizons (valore medio).

| modello di forze | scarto medio | scarto massimo | Δ distanza |
|---|---:|---:|---:|
| Due corpi | 13,68″ | 14,17″ | −4053 km |
| Completo | 0,0320″ | 0,0323″ | −4 km |

Il modello completo lascia lo scarto dovuto all'orbita di partenza (~32 mas,
§5). Senza pianeti, dopo ~180 giorni di propagazione dall'epoca del `.eq1`,
la posizione è sbagliata di **circa 14 secondi d'arco** (circa 19 000 km alla
distanza dell'oggetto, 1,91 AU) e lo scarto cresce di ~0,24″ al giorno nei
cinque giorni misurati: il modello di forze è la scelta più pesante
dell'intera catena dopo l'orbita di partenza, e va sempre dichiarato quando si
pubblicano dei numeri.

Conseguenza pratica: per un confronto con OWC o con Horizons che voglia
misurare AstDyn, si devono usare gli elementi di JPL (nell'app: opzione
*Orbita di partenza da JPL Horizons*); per un confronto che misura la catena
completa (quella che l'app usa per default, cioè la nostra `.eq1`) lo scarto
atteso dipende dall'oggetto: 2–32 mas per (9091), fino a centinaia di mas per
altri (§5.1).

### 5.3 Confronto con il servizio di effemeridi di AstDyS

AstDyS pubblica un generatore di effemeridi
(`https://newton.spacedys.com/astdys/index.php?pc=1.1.3.1&n=<numero>&oc=500&…`,
passo 30 giorni dall'11-12-2025 al 06-12-2026; il nome `newdyn.astro.unipi.it`
non si risolveva il 5-12-2026). Definizione delle posizioni:

- coordinate "J2000 equatoriali" (pagina di aiuto del servizio), ora in **UTC**;
- **senza aberrazione annua**: gli scarti da Horizons astrometrico sono sotto
  0,5″, mentre l'aberrazione varrebbe ~20″;
- **risoluzione**: 0,001 s in RA (~14 mas) e 0,01″ in Dec. La deflessione
  (pochi mas) e qualunque effetto sotto ~10 mas non sono misurabili.

Ogni riga di AstDyS (00:00 UTC) è stata confrontata con Horizons
(`QUANTITIES=1`) e con AstDyn allo stesso istante (TDB = UTC + 69,18 s).
Scarti in mas, minimo–massimo sulle nove epoche del documento:

| Asteroide | AstDyS − Horizons | AstDyS − AstDyn (`.eq1`) | AstDyS − AstDyn (JPL) | Horizons − AstDyn (`.eq1`) |
|---|---:|---:|---:|---:|
| (1) Ceres | 178–459 | 246–577 | 178–459 | 66–119 |
| (2) Pallas | 138–367 | 159–429 | 138–367 | 18–63 |
| (433) Eros | 16–131 | **0,6–7,6** | 16–131 | 20–128 |
| (101955) Bennu | 250–493 | **3,2–11,3** | 249–493 | 253–490 |
| (9091) Ishidatakaki | 1,9–104 | 17–95 | 1,9–104 | 2,3–31,8 |
| (420248) 2011 JW2 | 53–130 | 29–95 | 53–130 | 25–50 |

- **Eros e Bennu**: AstDyS e AstDyn con la stessa `.eq1` coincidono entro
  la risoluzione del servizio (0,6–11 mas). Il motore AstDyn riproduce le
  effemeridi di AstDyS/OrbFit, come riproduce Horizons a parità di orbita.
- **(9091), Ceres, Pallas, 2011 JW2**: AstDyS differisce da AstDyn con la
  stessa `.eq1` di 17–577 mas **già all'epoca degli elementi** (Ceres
  258 mas a MJD 61200, (9091) 33 mas), dove la propagazione non conta. Il file
  `.eq1` usato è identico a quello pubblicato da AstDyS lo stesso giorno: il
  servizio di effemeridi usa per questi oggetti un'orbita **diversa** dalla
  `.eq1`. Per questi quattro il confronto misura la differenza fra orbite e
  **non** il motore; non è stato forzato.

## 6. Test D — Occultazioni previste contro OWC

Per ogni evento la geometria è stata calcolata anche **in modo indipendente
da AstDyn**, in Python con astropy/erfa: vettori geocentrici astrometrici ICRF
dell'asteroide da Horizons (`VEC_CORR=LT`, passo 1 minuto), stella Gaia DR3
propagata con moto proprio e parallasse (`apply_space_motion`, Terra
baricentrica da erfa), proiezione sul piano fondamentale e minimo della
distanza dell'asse d'ombra dal geocentro. Le TCA di AstDyn sono calcolate in
TDB e qui convertite in UT con TDB − UTC = 69,18 s.

### 6.1 (9091) Ishidatakaki — 2026-12-25

Stella Gaia DR3 `3363101199707149440` (TYC 1350-00553-1), G = 10,01, calo 8,21 mag.

| Grandezza | AstDyn (`.eq1`) | AstDyn, elementi JPL | Indipendente (Horizons + Gaia) | OWC |
|---|---:|---:|---:|---:|
| TCA (UT) | 00:09:13,2 | 00:09:16,6 | 00:09:16,58 | 00:09:16,57 |
| Parametro d'impatto | 1565,7 km | 1563,9 km | 1563,6 km | 1563,79 km |
| Durata centrale | 0,33 s | 0,33 s | — | 0,33 s |
| Diametro | 4,304 km | 4,304 km | — | 4,30 km |
| Velocità relativa | 13,18 km/s | 13,18 km/s | 13,180 km/s | 13,18 km/s |
| 1σ trasversale | 23,2 km | — | — | 1,85 km (0,0014″) |

- Distanza geocentrica all'evento: **1,8212 AU**; 1 km vale 0,757 mas.
- **Motore.** Con gli elementi JPL AstDyn sta a **0,3 km** e **0,01 s** dal
  calcolo indipendente. Prima delle correzioni 4 e 6 dava 1559,3 km e durata
  0,37 s.
- **Orbita di partenza.** Passare dalla `.eq1` agli elementi JPL sposta
  l'impatto di **1,8 km** e la TCA di **+3,4 s**, cioè ~45 km **lungo** la
  traccia: la differenza fra le due orbite all'evento (~32 mas, §5) è quasi
  tutta lungo la traccia e si scarica sulla TCA, non sull'impatto.
- **OWC.** I valori OWC vengono dagli elementi besseliani del record
  `<Elements>` dell'XML (fornito da Michele il 2026-12-05, salvato in
  `astdyn/docs/qc/2026-12-05/data/eventi_indipendenti/owc_9091_20261225.xml`):
  ora UT del massimo avvicinamento 0,1546171 h, x = 0,0284723 e
  y = 0,2435211 raggi terrestri, derivate orarie dX = −7,3884727,
  dY = 0,8668129 e termini di ordine 2 e 3 (formato documentato in
  `astdyn/include/astdyn/astrometry/OccultationEvent.hpp`). Il minimo di
  √(x²+y²) dei polinomi è **1563,79 km** alle **00:09:16,57 UT**, la velocità
  13,180 km/s e la durata 4,300/13,180 = 0,326 s (OWC: 0,33 s). Script
  `scripts/owc_9091.py`, uscita in `data/eventi_indipendenti/owc_9091_analisi.txt`.
- **OWC e AstDyn concordano**: con gli elementi JPL (stessa soluzione JPL#67
  di OWC) lo scarto è **0,1 km** e 0,0 s; con il calcolo indipendente 0,2 km;
  con la `.eq1` di AstDyS 1,9 km.
- **Stella.** La stella di OWC (RA 7,25268918 h, Dec 18,6867227°) è Gaia DR3
  `3363101199707149440` propagata col moto proprio Gaia all'epoca
  dell'evento: differenza 0,06 mas, cioè 0,08 km. La seconda coppia di
  coordinate del record (7,27953866 h, 18,6385860°) è la posizione apparente
  alla data.
- **Lo scarto di 15–17 km pubblicato prima non esisteva**: l'app leggeva il
  campo `<Elements>` come un vettore di miss in 3D, prendendo (ora UT, x, y)
  come posizione e (dX, dY, d2X) come velocità; da qui i 1581 km. Corretto
  nell'app (`ae96f6a`) con un test sull'XML reale. Con la stessa lettura
  sbagliata la 1σ di OWC veniva presa dal primo campo di `<Errors>`
  (1,104, in larghezze d'ombra) invece che dal quinto (0,0014″ = 1,85 km):
  corretto in `01bbe3b`.
- La 1σ di OWC (1,85 km, orbita JPL#67) è molto più piccola della nostra
  (23,2 km, covarianza della `.eq1` di AstDyS): le due incertezze vengono da
  soluzioni orbitali diverse e non sono state confrontate oltre.

### 6.2 (420248) 2011 JW2 — 2026-12-25

Stella Gaia DR3 `3381329040909932032`, G = 12,17, calo 8,17 mag.

| Grandezza | AstDyn (`.eq1`) | AstDyn, elementi JPL | Indipendente (Horizons + Gaia) | OWC |
|---|---:|---:|---:|---:|
| TCA (UT) | 00:12:33,8 | 00:12:30,74 | 00:12:30,75 | 00:12:30,72 |
| Parametro d'impatto | 812,3 km | 847,4 km | 847,8 km | 847,22 km |
| Durata centrale | 0,31 s | 0,31 s | — | 0,31 s (4,600/14,763 = 0,312 s) |
| Diametro | 4,624 ± 0,21 km | 4,624 km | — | 4,600 km |
| Velocità relativa | 14,76 km/s | 14,76 km/s | 14,763 km/s | 14,763 km/s |
| 1σ trasversale | 102,2 km | — | — | 99,9 km (0,0647″) |

Colonne AstDyn dal sesto giro di controllo qualità (tolleranza 1e-14,
`astdyn/docs/qc/2026-12-05/data/campagna_giro6/event_420248.txt`, ore in TDB
convertite in UT con TT−UTC = 69,184 s).

- Distanza geocentrica all'evento: **2,1280 AU**; 1 km vale 0,648 mas.
- **Motore.** Con gli elementi JPL AstDyn sta a **0,4 km** e **0,01 s** dal
  calcolo indipendente (0,2 km e 0,04 s con la tolleranza 1e-13 dei giri
  precedenti).
- **Orbita di partenza.** Qui l'orbita pesa sull'impatto: la `.eq1` dà
  812,3 km, JPL 847,4 km (35,1 km, 23 mas).
- **OWC.** I valori OWC vengono dagli elementi besseliani del record
  (`<Elements>JPL#23+INTG:2026-Mar-14,0.31,2026,12,25,0.208535,-0.062318,-0.117307,...`),
  letti come per §6.1. L'XML del record, incollato da Michele il
  2026-12-06, è in
  `astdyn/docs/qc/2026-12-05/data/eventi_indipendenti/owc_420248_20261225.xml`,
  identico campo per campo alla trascrizione usata prima
  (`owc_420248_20261225.txt`). Script `scripts/owc_event.py`, uscita in
  `data/eventi_indipendenti/owc_420248_analisi.txt`; lo stesso script
  riproduce identica l'analisi di (9091).
- **OWC e AstDyn concordano**: con gli elementi JPL lo scarto è **0,2 km**
  (847,4 contro 847,22 km) e 0,02 s; il calcolo indipendente sta a 0,6 km
  da OWC. **Stessa soluzione orbitale**: OWC usa JPL#23 del 2026-03-14;
  l'API SBDB di JPL dà per (420248) `orbit_id` 23, `soln_date` 2026-03-14
  (interrogata il 2026-12-06), la stessa che AstDyn scarica da Horizons e
  che usano i vettori del calcolo indipendente (`{source: JPL#23}`).
- **Stella.** OWC usa UCAC4 575-034498 (RA 6,88600685 h, Dec 24,8000711°,
  G 12,17). È la stessa stella di Gaia DR3 3381329040909932032 del nostro
  calcolo: propagata col moto proprio all'evento, le coordinate Gaia
  distano da quelle di OWC **0,65 mas** (+0,24 mas in RA·cos δ, −0,61 mas
  in Dec), cioè 1,0 km alla distanza dell'asteroide.
- Il valore OWC di 797 km pubblicato nelle stesure precedenti veniva dalla
  lettura sbagliata del campo `<Elements>` (§6.1) ed è **sostituito** da
  847,22 km; anche l'osservazione sugli elementi `<Orbit>` "a ~600 km dal
  loro vettore di miss" dipendeva da quella lettura ed è ritirata.

### 6.3 Incertezza (1σ): significato dei campi

> Per la propagazione della covarianza e la sua verifica indipendente vedi §6.4.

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
| 6.1 (9091) | 23,2 km | 1,85 km (0,0014″) | 1,9 km con la `.eq1`, 0,1 km con gli elementi JPL | 0,08σ (nostra) |
| 6.2 (420248) | 102,2 km | 99,9 km (0,0647″) | 34,9 km con la `.eq1`, 0,2 km con gli elementi JPL | 0,34σ con la `.eq1` |

Sull'evento 6.2 i due enti dichiarano la stessa incertezza (102 km contro
100 km); con la `.eq1` l'impatto differisce da OWC di 34,9 km, un terzo di
sigma, e con gli elementi JPL di 0,2 km (§6.2). Sull'evento 6.1 la 1σ
di OWC (orbita JPL#67) è 1,85 km contro i nostri 23,2 km (`.eq1` di AstDyS).

> Correzione rispetto alla prima stesura: la 1σ di OWC era stata letta come
> prodotto fra i due campi (15,817 × 0,0647″ = 1,02″), da cui l'errato
> 1458 km. I campi non si moltiplicano: `sigma1_as` è già la somma in
> quadratura dei semiassi.


### 6.4 Covarianza e sigma trasversale: verifica indipendente

La 1σ trasversale di AstDyn viene **solo** dalla covarianza pubblicata da
AstDyS nel `.eq1` (elementi equinoziali, 21 valori del triangolo superiore).
Il percorso è: jacobiana verso il cartesiano, trasporto lineare e del secondo
ordine con la matrice e il tensore di transizione (stato nominale con tutte le
forze, gradienti con Sole, J2 solare e pianeti e asteroidi diretti),
proiezione sul piano del cielo all'evento, covarianza della stella Gaia DR3,
componente normale alla velocità dell'ombra. Il trasporto usa un nucleo
simplettico fisso (Yoshida, ordine 4, passo di AAS, precisione 1e−4),
indipendente dall'integratore scelto; la traiettoria nominale ha tutte le
forze, le equazioni variazionali solo Sole, J2 solare e termini diretti di
pianeti e asteroidi.

Verifica (rapporto QC §13.6), propagando le orbite con RKF78 a tolleranza
1e−14 e tutte le forze:

| Evento | σ lineare del motore | σ lineare a differenze finite (±1σ lungo i 6 autovettori) | Monte Carlo dalla covarianza `.eq1` |
|---|---:|---:|---|
| 6.1 (9091) | 23,22 km | 23,22 km | 500 orbite: ciascuna entro 1,2 m dalla previsione lineare |
| 6.2 (420248) | 102,18 km | 102,18 km | 500 orbite: ciascuna entro 6,4 m dalla previsione lineare |

A queste distanze di tempo la propagazione dell'incertezza è lineare entro il
metro. La σ di OWC è molto più piccola su (9091) (1,85 km) perché OWC usa la
soluzione JPL#67, la cui incertezza formale in a è dieci volte più piccola di
quella della `.eq1` AstDyS (API SBDB di JPL); su (420248) le due soluzioni hanno
incertezze simili e le due σ coincidono (99,9 contro 102,2 km).

**Covarianza dal nostro fit (opzione, dal 2026-12-06).** In alternativa alla
`.eq1` si può usare la covarianza del nostro fit alle osservazioni `.rwo` di
AstDyS (opzione dell'app, chiave YAML `occultation.covariance_source`, default
AstDyS; l'origine è scritta accanto alla sigma). Il fit usa i pesi a priori e
il debiasing del `.rwo`, ma aggiunge pesi per notte e per stazione e un proprio
rigetto degli outlier: non è equivalente a OrbFit. Sugli stessi eventi
(rapporto QC §14):

| Evento | 1σ dal fit (STT / differenze finite) | χ² ridotto | impatto del fit | distanza da JPL |
|---|---:|---:|---:|---:|
| 6.1 (9091) | 12,12 / 12,11 km | 0,46 | 1559,8 km | 4,1 km = 0,34σ |
| 6.2 (420248) | 57,65 / 57,65 km | 0,61 | 922,7 km | 75,3 km = 1,31σ |

La propagazione è verificata, la covarianza del fit in sé no (χ² ridotto
sotto 1, rigetto più severo di AstDyS, (420248) a 1,31σ da JPL): per questo
resta un'opzione dichiarata. Correzioni trovate nel farlo: con un codice
osservatorio sconosciuto il fit riduceva l'osservazione dal geocentro, in
silenzio (residui di (420248) 1,39″ invece di 0,37″); ora si ferma con un
errore.

Con il **"fit come AstDyS"**, predefinito nell'app dal 2026-12-06 (solo le osservazioni selezionate nel `.rwo`,
pesi a priori del `.rwo`, nessuna ripesatura né rigetto proprio; chiave
`diffcorr.use_rwo_selection`) il fit ritrova orbita e covarianza di AstDyS
(rapporto QC §15):

| Evento | impatto: fit come AstDyS / `.eq1` | 1σ: fit come AstDyS / `.eq1` | χ² ridotto |
|---|---:|---:|---:|
| 6.1 (9091) | 1565,39 / 1565,74 km | 23,18 / 23,22 km | 0,17 |
| 6.2 (420248) | 811,55 / 812,30 km | 96,67 / 102,18 km | 0,31 |

Si usa la covarianza non scalata, come AstDyS (scalata per χ² ridotto la 1σ
scenderebbe a 9,5 e 53,5 km). Correzione trovata nel farlo: il lettore `.rwo`
sostituiva l'RMS 999 di AstDyS (peso nullo) con 1″.

## 7. Riproducibilità

```bash
# 0) una volta sola: costruire la dylib del bridge dal submodule AstDyn
git submodule update --init --recursive
cd bridge && ./build_xcframework.sh     # ASTDYN_DIR di default: ../external/AstDyn

# 1) costruire gli strumenti di validazione
#    (se una dylib vecchia è già in bridge/tests, cancellarla prima: copiarci
#    sopra quella nuova fa uccidere i processi da macOS per firma non valida)
cd bridge/tests && rm -f libioccultcalc_bridge.dylib && ./build_validation_tools.sh

# 2) Test A (elementi): 1 = RKF78, 4 = Gauss, 5 = Radau
#    i perturbatori asteroidali vengono da ~/.ioccultcalc/ephemerides/sb441-n16.bsp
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

Alcune tabelle sono state prodotte con piccoli programmi sulla stessa API C,
non nel repository:

- §5.2: `ioc_astrometric_place` sulla `.eq1` con tutte le forze disattivate
  tranne il Sole, e con tutte attive;
- §5.3: `ioc_horizons_observation` e `ioc_astrometric_place` (elementi JPL e
  `.eq1`) a TDB = UTC + 69,18 s, confrontati con il file ASCII scaricato dal
  servizio di effemeridi di AstDyS;
- §6.1 e §6.2: `ioc_predict_occultation_v2` sulla `.eq1` e sugli elementi di
  `ioc_horizons_elements` a MJD 61200,0, catalogo Gaia DR3 completo, finestra
  MJD 61398,95–61399,05;
- §6, colonna "Indipendente": script Python (astropy 7.2, pyerfa) su
  vettori Horizons `EPHEM_TYPE=VECTORS`, `CENTER='500@399'`, `VEC_CORR=LT`,
  `REF_SYSTEM=ICRF`, passo 1 minuto, e sulla stella Gaia DR3 letta dal
  catalogo locale.

La 1σ trasversale è quella che l'app mostra nel confronto OWC (campo `1σ`)
e corrisponde a `cross_track_sigma_km` dell'evento.

Gli stessi confronti sono disponibili in forma interattiva nell'app, scheda
**Strumenti** (AstDyn vs Horizons):

- **Posizioni**: confronto con Horizons, con selettore della sorgente degli
  elementi (nostra `.eq1` oppure JPL) e del modello di forze;
- **Elementi**: tre tabelle — elementi all'epoca del `.eq1`, elementi
  propagati da noi, e *solo propagazione* partendo dagli elementi di JPL.

## 8. Limiti noti

1. **DE440 contro DE441**: AstDyn usa DE440, Horizons DE441. All'epoca degli
   elementi la differenza totale del §4.1 è ≤ 0,01 mas (Bennu 0,14 mas),
   quindi non è un limite a questo livello.
2. **Tabella analitica dei perturbatori (senza SPK)**: corretta in questa
   revisione, ma è un modello a due corpi dall'epoca MJD 61200: rispetto a
   sb441-n16 sbaglia di 6e-3 AU dopo un anno e fino a 0,06 AU nel 2030 (a
   J2000 fino a 1 AU). Per archi lunghi serve l'SPK.
3. **Bennu**: 1,85 mas a −180 giorni a forze non gravitazionali spente;
   0,47 mas con la pressione di radiazione (AMRAT di SBDB). Il resto è il
   modello termofisico di Yarkovsky di JPL#118, non riprodotto (§3.1-bis).
4. **Tolleranza di RKF78**: il default 1e-12 lascia su (9091) fino a 0,07 mas a
   ±180 giorni; con 1e-13 (o con l'integratore Gauss) il residuo scende a
   0,00 mas (§2). Non cambiata.
5. **Sei oggetti** per i test A–C, da un NEA in avvicinamento (Eros, 0,40 AU)
   a oggetti della fascia principale. Mancano casi di incontro molto
   ravvicinato (< 0,1 AU).
6. **Due eventi** nella tabella delle occultazioni. Servono altri eventi OWC
   per una statistica; la tabella è predisposta per l'aggiunta.
7. Il confronto delle incertezze (§6.3, §6.4) usa la 1σ dichiarata da OWC: il
   suo calcolo (soluzione JPL, "Known errors") non è stato riprodotto.
8. **AstDyS**: il servizio di effemeridi ha una risoluzione di ~10–15 mas e,
   per quattro oggetti su sei, usa un'orbita diversa dalla `.eq1` pubblicata
   (§5.3).
9. **OWC**: con gli elementi JPL AstDyn concorda con OWC entro 0,1 km
   sull'evento 6.1 e 0,2 km sul 6.2.
10. **Moto polare**: per eventi futuri x_p e y_p sono previsioni IERS
   (incertezza ~4 mas per tre settimane, ~0,1 m a terra); oltre la fine del
   file IERS si tiene l'ultimo valore, con un avviso. La nutazione è la IAU
   2000A senza le correzioni osservate dX, dY del polo celeste (fino a
   0,66 mas nel file IERS per il 2025–2026, ~2 cm a terra).
11. **Covarianza**: per default la sigma usa la covarianza AstDyS del `.eq1`;
   quella del nostro fit è un'opzione la cui covarianza non è verificata
   (§6.4). Il fit usa per le derivate parziali una jacobiana analitica di Sole
   e pianeti, senza asteroidi, relatività e forze non gravitazionali.

## 9. Sintesi

| Grandezza | Risultato |
|---|---|
| Propagazione AstDyn a ±90 giorni, 6 asteroidi (elementi di partenza JPL; distanza 3D, limite superiore) | **≤ 0,08 mas** a tolleranza 1e-12; **≤ 0,01 mas** a 1e-14 (default dal 2026-12-05); Bennu ≤ 0,50 mas |
| Propagazione AstDyn a ±180 giorni, 6 asteroidi | **≤ 0,55 mas** a 1e-12; **≤ 0,04 mas** a 1e-14; Bennu ≤ 1,85 mas ((9091) a +180 g: 0,00 mas, era 4,83) |
| Posizione astrometrica AstDyn contro Horizons, elementi JPL, 6 asteroidi, −180…+180 g | **0,00–0,32 mas**, Bennu ≤ 1,87 mas |
| Idem, all'epoca degli elementi (nessuna propagazione) | **≤ 0,01 mas**, Bennu 0,14 mas |
| Scarto con la nostra `.eq1` contro Horizons, a parità di AstDyn | massimo per oggetto **da 31,8 a 490 mas**; all'epoca degli elementi da 10,5 a 396 mas |
| AstDyS (servizio di effemeridi) contro AstDyn con la stessa `.eq1` | Eros e Bennu 0,6–11 mas (risoluzione del servizio); altri quattro oggetti: orbita del servizio diversa dalla `.eq1` |
| Yarkovsky, (99942) Apophis contro Horizons JPL#220, ±1 e ±2 anni | **0,063 km** (8,90 km senza il termine) |
| Test A con forze non gravitazionali da JPL SBDB, ±180 g | Bennu (pressione di radiazione) **≤ 0,47 mas** (1,85 senza); Apophis (A1, A2) **≤ 0,02 mas** (1,87 senza) |
| Occultazione 6.1: AstDyn (elementi JPL) contro calcolo indipendente | **0,3 km**, 0,01 s |
| Occultazione 6.2: AstDyn (elementi JPL) contro calcolo indipendente | **0,2 km**, 0,04 s |
| Occultazione 6.1: impatto AstDyn contro OWC (elementi besseliani di OWC) | elementi JPL **+0,1 km**, 0,0 s; `.eq1` +1,9 km |
| Occultazione 6.2: impatto AstDyn contro OWC (elementi besseliani di OWC) | elementi JPL **+0,2 km**, 0,02 s; `.eq1` −34,9 km; 1σ 102 km contro 100 km |
| 1σ trasversale: lineare contro propagazione completa delle orbite | (9091) 23,22 km, differenze finite e Monte Carlo entro 1,2 m per orbita; (420248) 102,18 km, differenze finite uguali |
| Catena celeste→terrestre contro ERFA (2025–2026) | entro 0,02 µas (prima 324–477 mas, 10–15 m a terra) |

Dopo le correzioni di questa campagna, a parità di orbita di partenza AstDyn
riproduce Horizons entro **0,32 mas** su cinque asteroidi su sei fino a
±180 giorni, e riproduce entro 0,3 km un calcolo indipendente dell'evento a
partire dai vettori di Horizons. Gli scarti di decine o centinaia di mas che
si vedono usando la nostra `.eq1` vengono dalla **soluzione orbitale di
partenza** (§5): la scelta dell'orbita pesa due o tre ordini di grandezza più
del motore. Con OWC AstDyn concorda entro 0,1 km sull'evento 6.1 e 0,2 km sul 6.2, a parità di soluzione JPL: lo scarto di 15–17 km pubblicato prima su 6.1 e il valore di 797 km su 6.2 erano errori di lettura dell'XML nell'app.