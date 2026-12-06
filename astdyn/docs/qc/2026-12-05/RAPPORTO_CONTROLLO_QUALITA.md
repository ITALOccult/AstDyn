# Rapporto di controllo qualità — AstDyn e IOccultCalc-app

Data delle misure: 5 dicembre 2026 (macOS, Apple Silicon arm64, clang di Xcode).
Codice controllato:

- AstDyn (ITALOccult/AstDyn, branch `claude/project-thread-kat0pg`, PR #1): commit `0ca1a7d`.
- IOccultCalc-app (ITALOccult/IOccultCalc-app, branch `feature/jpl-orbit-source`, PR #1): commit `d4befba`,
  submodule `external/AstDyn` a `0ca1a7d`.

**Sei giri.** La sezione 11 è il **sesto giro** (tolleranza di default 1e-14 e AAS; AstDyn `e70681d`). La sezione 10 è il **quinto giro** (verifica degli integratori uno a uno; AstDyn `9315e6f`). La sezione 9 è il **quarto giro** (integratori, OWC, chiave YAML; AstDyn
`a6e6eb3`, app `01bbe3b`). Le sezioni 1–6 sono il **primo giro** (codice `0ca1a7d` / `d4befba`), lasciate come
erano. La sezione 7 è il **secondo giro**, dopo le correzioni del codice (AstDyn `6660635`). La
sezione 8 è il **terzo giro**, dopo l'aggiunta di pressione di radiazione, modello JPL A1–A3 e
configurazione YAML (AstDyn `46f2f17`, app `51d46d8`).

Ogni numero di questo rapporto è stato misurato con i comandi e gli script in `scripts/`; i dati
grezzi sono in `data/`, i log in `log/`. Nessun valore è stato ricostruito o arrotondato a mano.

**Esito in sintesi.** Tutti i controlli eseguiti passano, dopo aver corretto gli errori che il
controllo stesso ha trovato (sezione 3). **Non è una certificazione**: due controlli non sono stati
eseguiti (clang-tidy non installato; un test della libreria escluso dalla build perché non compila)
e restano aperti i punti della sezione 5.

## 1. Tabella dei controlli

| # | Controllo | Esito reale | Comando | Durata |
|---|---|---|---|---|
| 1 | Suite gtest della libreria, con i dati reali (`ASTDYN_EPHEMERIS_PATH`, `ASTDYN_ASTEROID_SPK`, `ASTDYN_OBSCODES`, `ASTDYN_TEST_DATA`) | **227/227 passati, 0 saltati** | `astdyn_unit_tests` (log: `log/gtest_completo.log`) | 0,5 s |
| 2 | Stessa suite tramite ctest | **227/227** | `ctest --output-on-failure` (log: `log/ctest.log`) | 1,6 s |
| 3 | Suite senza le variabili d'ambiente | 222 passati, **5 saltati** (validazione esterna senza dati). I conteggi "202" e "213" dati prima in questa giornata escludevano questi 5 saltati | `astdyn_unit_tests` | — |
| 4 | AddressSanitizer + UndefinedBehaviorSanitizer sulla suite | **227/227, 0 errori** dopo le correzioni del §3 (la prima esecuzione si fermava su `stack-use-after-scope`) | build `-fsanitize=address,undefined`, `ASAN_OPTIONS=detect_leaks=0` (log: `log/asan_run.log`) | build 68 s, esecuzione 4 s |
| 5 | Warning del compilatore (`-Wall -Wextra`) sui 19 file toccati (36 unità ricompilate) | 17 warning, **nessuno in righe scritte in questa revisione**: 11 negli header di gtest (`char8_t`), 2 variabili inutilizzate in `test_propagation.cpp`, `find_tca` inutilizzata in `OccultationLogic.cpp`, `override` mancante in `GRKNIntegrator.hpp`, 1 `sign-compare` in `test_asteroid_perturbations.cpp:26` (riga preesistente, corretta), 1 avviso del linker | ricompilazione forzata (log: `log/warnings_file_toccati.txt`) | — |
| 6 | clang-tidy con il `.clang-tidy` del repository | **NON ESEGUITO**: clang-tidy non è installato sul Mac (né nel PATH né in Homebrew) | — | — |
| 7 | Test esclusi dalla build | `test_integrator_comparative.cpp` è commentato in `tests/CMakeLists.txt` (dal commit `1a5676f`, 15-07-2026) e **non compila** (`no matching function for call to '__construct_at'`) | compilazione isolata con i flag degli altri test | — |
| 8 | Test di fumo del bridge (`bridge/tests/bridge_smoke.cpp`) su (9091) con DE440 | **OK**: parse del `.eq1` (nome "9091" ora letto), propagazione a MJD 61201, r = 2,39533987 AU | `bridge_smoke 9091.eq1 de440_full.bsp` (log: `log/bridge_smoke.log`) | 0,3 s |
| 9 | `swift build` dell'app (dopo `bridge/build_xcframework.sh`) | **OK**, 1 warning preesistente (`AsteroidSheets.swift:123`) | `swift build` | incrementale 0,75 s |
| 10 | Test Swift | **Nessun target di test** nel `Package.swift` dell'app | — | — |
| 11 | Validazione: propagazione ≤ 0,5 mas a ±90 giorni con SPK (sei asteroidi, elementi JPL, test A) | **Passa**: massimo 0,08 mas su cinque asteroidi; (101955) Bennu **0,50 mas** a −90 g, al limite | `scripts/campaign5.sh` (dati: `data/campagna_finale/*_prop.txt`) | campagna completa 275 s |
| 12 | Validazione: modello di osservazione < 1 mas (posizione astrometrica contro Horizons, elementi JPL, all'epoca degli elementi) | **Passa**: ≤ 0,01 mas su cinque asteroidi, Bennu 0,14 mas. Sulle epoche propagate Bennu arriva a **1,87 mas a −180 g** (contiene la propagazione, vedi riga 11) | `data/campagna_finale/*_pos.txt` | (inclusa sopra) |
| 13 | Validazione: eventi entro 1 km da un calcolo indipendente | **Passa**: (9091) 1563,9 contro 1563,6 km (0,3 km; TCA 0,01 s); (420248) 847,6 contro 847,8 km (0,2 km; TCA 0,04 s) | `event_jpl` + `scripts/geom.py` su vettori Horizons e stella Gaia DR3 | — |
| 14 | Indipendenza dall'integratore | Gauss: 0,00 mas a tutte le epoche su (9091); RKF78 (tolleranza 1e-12): ≤ 0,07 mas | `validation_propagation ... 4` | — |
| 15 | Correzione `0ca1a7d` senza effetti numerici | (9091) test A e (101955) test B/C identici prima e dopo, evento (9091) identico | confronto diretto | — |

## 2. Numeri della validazione finale

Elementi di partenza JPL, contro Horizons; Δpos del test A in mas (distanza 3D divisa per la
distanza geocentrica, limite superiore dello scarto angolare).

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 0,08 | 0,01 | 0,01 | 0,00 | 0,00 | 0,00 | 0,01 | 0,05 |
| (2) Pallas | 0,10 | 0,01 | 0,01 | 0,00 | 0,00 | 0,00 | 0,08 | 0,34 |
| (433) Eros | 0,04 | 0,01 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (101955) Bennu | 1,85 | 0,50 | 0,20 | 0,04 | 0,03 | 0,11 | 0,24 | 0,90 |
| (9091) Ishidatakaki | 0,07 | 0,02 | 0,01 | 0,00 | 0,00 | 0,00 | 0,02 | 0,07 |
| (420248) 2011 JW2 | 0,14 | 0,01 | 0,01 | 0,00 | 0,00 | 0,00 | 0,07 | 0,55 |

Bennu: la soluzione JPL include effetti non gravitazionali che qui non sono attivi (non verificato
oltre). Le tabelle complete (B e C, confronto con AstDyS) sono nel documento
`VALIDAZIONE_ASTDYN_VS_HORIZONS.md` alla radice del repository.

Effetto del numero di perturbatori (test A, stesse epoche; dati in `data/perturbatori_N/`): con 16,
50, 100 o 373 corpi di DE441 i valori cambiano di meno di 0,25 mas, senza un andamento monotono;
sull'evento di (9091) l'impatto cambia di ≤ 0,1 km. Tempo CPU di un evento: 1,25 s (16),
1,47 s (50), 1,62 s (100), 3,04 s (373). Senza alcun SPK (tabella analitica nuova) il test A di
(9091) dà 0,07–0,08 mas a ±180 g.

## 3. Errori trovati dal controllo e corretti

1. **Espressioni Eigen su temporanei** (AddressSanitizer, `stack-use-after-scope`): `auto x =
   v.to_eigen_si() / k` conserva un riferimento a un temporaneo distrutto. Comportamento indefinito
   in 8 punti della libreria (`OrbitalElements.cpp:70-71`, `ForceField.cpp:65` e `81`,
   `GaussIOD.cpp:277-279`, `Residuals.cpp:135`) e 2 nei test (uno introdotto da questa revisione).
   Corretto in `0ca1a7d` con `Eigen::Vector3d`; i numeri non cambiano (riga 15).
2. **SPK dei perturbatori azzerato nella propagazione della covarianza** (`OccultationLogic.cpp`,
   `stt_settings`), trovato misurando l'evento con 50 perturbatori (34 scartati). Corretto in
   `51b34d3`.

## 4. Fonti dei dati esterni (in `data/fonti/` e `data/input_eq1/`)

- Elementi `.eq1` dei sei asteroidi e dei 17 perturbatori: AstDyS-2,
  `https://newton.spacedys.com/~astdys2/epoch/numbered/<n/1000>/<n>.eq1`, epoca MJD 61200 TDT,
  scaricati il 5-12-2026.
- GM dei 373 perturbatori: JPL IOM 392R-21-005 (Farnocchia 2021), Tabella 1, convertita in
  `iom_perturbers.csv`.
- Effemeridi: DE440 (`de440_full.bsp`), `sb441-n16.bsp`, `sb441-n373s.bsp` (982 106 112 byte,
  373 corpi, 1550–2650, scaricato il 5-12-2026).
- Riferimenti: API di JPL Horizons (OBSERVER `QUANTITIES=1`, ELEMENTS, VECTORS), effemeridi AstDyS
  (`data/astdys/*.eph`), stelle Gaia DR3 dal catalogo locale `gaia_dr3_occult_pro.db`.

## 5. Punti aperti (non risolti, riportati come sono)

1. **OWC, evento (9091) del 2026-12-25**: impatto OWC 1581 km contro 1563,6–1565,7 km dei nostri
   tre calcoli (−15,3 km con la `.eq1`, 11,6 mas). Causa non identificata.
2. **Possibile errore di unità in `GaussIOD.cpp:277-279`**: `to_eigen_si()` (metri) diviso per
   `constants::AU` (km): i vettori dell'osservatore risulterebbero 1000 volte troppo grandi. Letto
   nel codice, **non misurato**; la IOD di Gauss non è nella catena delle occultazioni.
3. **Bennu**: 1,85–1,87 mas a −180 giorni.
4. **clang-tidy** non eseguito; **`test_integrator_comparative.cpp`** non compila.
5. **XCFramework**: per scelta non è committato. Lo header dentro
   `Frameworks/ioccultcalc_bridge.xcframework` è tracciato in git: il branch dell'app compila solo
   dopo `bridge/build_xcframework.sh`.
6. **Servizio di effemeridi di AstDyS**: risoluzione ~14 mas in RA e 10 mas in Dec; per (9091),
   Ceres, Pallas e 2011 JW2 usa un'orbita diversa dalla `.eq1` pubblicata (17–577 mas già
   all'epoca), quindi per questi quattro il confronto non misura il motore. Per Eros e Bennu
   AstDyS coincide con AstDyn sulla stessa `.eq1` entro 0,6–11,3 mas.
7. **Strumenti → Elementi** nell'app usa `ioc_propagate`, con modello di forze fisso: con i default
   differisce dalla configurazione completa di 0,14 km a +180 g su (9091), ma ignora il modello
   scelto dall'utente. Non modificato.

## 6. Come rifare tutto

```bash
# libreria
cmake -S astdyn -B build -DASTDYN_BUILD_TESTS=ON && cmake --build build --target astdyn_unit_tests
ASTDYN_EPHEMERIS_PATH=~/.ioccultcalc/ephemerides/de440_full.bsp \
ASTDYN_ASTEROID_SPK=~/.ioccultcalc/ephemerides/sb441-n16.bsp \
ASTDYN_OBSCODES=~/.ioccultcalc/observatories/ObsCodes.txt \
ASTDYN_TEST_DATA=astdyn/tests/data  build/tests/astdyn_unit_tests
# sanitizer
cmake -S astdyn -B build-asan -DASTDYN_BUILD_TESTS=ON -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
# app (repository privato IOccultCalc-app)
git submodule update --init --recursive && (cd bridge && ./build_xcframework.sh) && swift build
(cd bridge/tests && rm -f libioccultcalc_bridge.dylib && ./build_validation_tools.sh)
# campagna (gli script contengono percorsi assoluti del Mac usato)
scripts/campaign5.sh <cartella di lavoro>
```

## 7. Secondo giro — dopo le correzioni del codice (5 dicembre 2026, 17:55–18:15 UTC)

Codice controllato: AstDyn `6660635` (branch `claude/project-thread-kat0pg`); IOccultCalc-app
`feature/jpl-orbit-source` con il submodule `external/AstDyn` a `6660635`, XCFramework ricostruito
(`bridge/build_xcframework.sh`, non committato). Log in `log/giro2/`, dati in
`data/campagna_giro2/` e `data/yarkovsky_apophis/`. Stessa macchina del primo giro.

### 7.1 Correzioni verificate in questo giro (un commit ciascuna, con test)

| Correzione | Prima | Dopo | Commit |
|---|---|---|---|
| Durata minima | evento (9091) da 0,33 s scartato con limite 0,2 s | tenuto con 0,2 s, scartato con 0,4 s | AstDyn `4f76aaa`, app `b4db776` |
| Calo minimo di magnitudine | calo 8,21 mag accettato con limite 9 mag | scartato con 9, accettato con 8 | app `b4db776` |
| Moto proprio della stella spento (elementi JPL) | 1563,9 km, nessun effetto | 1451,8 km (calcolo indipendente senza moto proprio: 1451,0 km) | AstDyn `4f76aaa` |
| Parallasse della stella spenta | nessun effetto | 1563,6 km invece di 1563,9 | AstDyn `4f76aaa` |
| UT1−UTC | −0,150 s fisso dopo il 2025 | file IERS `finals2000A.all` (3-12-2026): −0,1146 s a MJD 61399; longitudine dell'ombra di (9091) al TCA 15,286182° → 15,286035° (−0,000148°, ~14 m) | AstDyn `5a1f214`, app `4d88f33` |
| AAS nel bridge (30 g) | 910 s di CPU, 49 335 223 km di errore | 0,01 mas a +30 g, 0,45 mas a +180 g, 3,4 s | app `1c8afd9` |
| GRKN nel bridge | parametri scambiati | 0,01 mas a +30 g, 0,35 mas a +180 g | app `1c8afd9` |
| Keplero, M non convergenti su 36 000 (e = 0,98/0,99/0,995/0,999) | 30/265/274/518, poi E = M silenzioso | 0; residuo massimo 8,9e-16 | AstDyn `02b6e3d` |
| IOD di Gauss su (203) Pompeja | a = −0,000001 AU, e = 1,8e9 | a = 2,4873 AU, e = 0,0160, i = 3,2150° (AstDyS 2,7385; 0,0611; 3,1721°) | AstDyn `828acfa` |
| Parser `.rwo` di `ParserFactory` | eccezione sempre | 4745 osservazioni ottiche di (203) lette | AstDyn `db909ac` |
| J2 terrestre | segnaposto radiale, frame sbagliato | campo zonale completo; test analitico a 7000 km entro 1e-6 | AstDyn `115d6dc` |
| Yarkovsky (modello JPL A1/A2) | mai applicato | (99942) Apophis contro Horizons JPL#220, ±1 e ±2 anni: massimo **8,90 km → 0,063 km** | AstDyn `6660635` |

### 7.2 Tabella dei controlli, secondo giro accanto al primo

| # | Controllo | Primo giro | Secondo giro | Comando / log | Durata (2° giro) |
|---|---|---|---|---|---|
| 1 | Suite gtest con dati reali | 227/227 | **241/241 passati, 0 saltati** | `astdyn_unit_tests` (`log/giro2/gtest_completo.log`) | 1,1 s |
| 2 | ctest | 227/227 | **241/241** | `ctest --output-on-failure` (`log/giro2/ctest.log`) | 2,1 s |
| 3 | Suite senza variabili d'ambiente | 222 + 5 saltati | 233 passati, **8 saltati** (i 5 di prima più J2, IOD di Gauss e Yarkovsky, che chiedono effemeridi o dati) | `log/giro2/gtest_senza_env.log` | 0,1 s |
| 4 | ASan + UBSan | 227/227, 0 errori | **241/241, 0 errori** | `log/giro2/asan_run.log` | build 39 s, esecuzione 6 s |
| 5 | Warning `-Wall -Wextra` | 17, nessuno in righe nuove | build completa della suite in cartella separata: **11 warning distinti, nessuno in righe scritte oggi** (gli stessi tipi del primo giro: gtest, `find_tca` e `trim` inutilizzate, `override` mancante in `GRKNIntegrator.hpp`, `GaiaClient` deprecato, 3 variabili inutilizzate nei test, avviso del linker) | `log/giro2/warnings_unici.txt` | 35 s |
| 6 | clang-tidy con il `.clang-tidy` del repository | NON ESEGUITO | **Eseguito** (LLVM 23.1.7 da Homebrew) sugli 11 file `.cpp` toccati da questa revisione (esclusi i binding Python): 1484 avvisi distinti, quasi tutti in header e codice preesistenti; **45 su righe scritte oggi**, nessun errore. Dei 45: 19 di stile `modernize` (tipo di ritorno in coda, `nodiscard`), 11 inizializzatori designati, 9 di dimensione/complessità (soglie del file: 15 righe, complessità 5), 3 `throwing-static-initialization` (costanti statiche `std::string`/`Eigen`), 2 parametri dello stesso tipo adiacenti, 1 suggerimento `std::numbers::pi`. Nessuno indica un errore di calcolo; non corretti | `scripts/clang_tidy_file_toccati.sh` (`log/giro2/clang_tidy_righe_di_questa_revisione.txt`) | 21 s |
| 7 | Test esclusi dalla build | `test_integrator_comparative.cpp` non compila | **Invariato**: stesso errore `__construct_at` | `log/giro2/test_integrator_comparative.log` | — |
| 8 | `bridge_smoke` su (9091) | OK, r = 2,39533987 AU | **OK, output identico byte per byte** | `log/giro2/bridge_smoke.log` | — |
| 9 | `swift build` | OK, 1 warning | **OK** in cartella di build nuova, stesso warning (`AsteroidSheets.swift:123`) | `log/giro2/swift_build_pulita.log` | 9 s |
| 10 | Test Swift | nessun target | nessun target | — | — |
| 11 | Propagazione ≤ 0,5 mas a ±90 g (test A) | passa; Bennu 0,50 | **identico**: tutti i file `*_prop.txt` uguali; unica differenza una cifra di `de` di Eros a −180 g (−1,979e-12 → −1,978e-12) | `scripts/campaign6.sh` (`data/campagna_giro2/`) | 4 min 33 s |
| 12 | Modello di osservazione (test B/C) | passa; Bennu 1,87 a −180 g | **identico** (`*_pos.txt`, `three.txt` uguali) | idem | (incluso) |
| 13 | Eventi contro calcolo indipendente | 0,3 km / 0,2 km | **identico**: (9091) 1563,9 km, (420248) 847,6 km, stessi TCA | `event_jpl` (`data/campagna_giro2/event_*.txt`) | (incluso) |
| 14 | Indipendenza dall'integratore (Gauss su 9091) | 0,00 mas | **identico** | `9091_gauss.txt` | (incluso) |
| 15 | Confronto AstDyS | — | **identico** (`astdys_cmp.txt` uguale) | `scripts/cmp.py` | — |

**Perché la validazione non cambia.** I sei asteroidi sono lontani dalla Terra (J2 terrestre
trascurabile; Eros a 0,40 AU cambia di 1e-15 in `e`), nessuno ha parametri A1/A2 nelle
configurazioni usate (Yarkovsky spento), e `event_jpl` dà grandezze geocentriche che non
dipendono da UT1. L'effetto di UT1 sulla traccia (~14 m) è nella riga UT1−UTC di §7.1.

### 7.3 Effetti sul Mac dell'installazione di clang-tidy

`brew install llvm` (con `HOMEBREW_NO_AUTO_UPDATE`, `HOMEBREW_NO_INSTALL_UPGRADE`,
`HOMEBREW_NO_INSTALLED_DEPENDENTS_CHECK`, `HOMEBREW_NO_INSTALL_CLEANUP`) ha installato `llvm`
23.1.7 (keg-only, non nel PATH) e `z3` 5.4.1, ma ha anche **aggiornato due librerie già presenti**,
richieste da llvm: `lz4` 1.10.0 → 1.11.1 e `zstd` 1.5.7_1 → 1.6.0. Le versioni precedenti sono
ancora nel Cellar (pulizia disattivata). Log: `log/giro2/brew_install_llvm.log`.

### 7.4 Punti aperti dopo il secondo giro

1. **OWC, evento (9091)**: 15–17 km, causa non identificata (invariato).
2. **Bennu**: 1,85–1,87 mas a −180 g. Horizons usa la soluzione JPL#118 con A1 = A2 = A3 = 0 e un
   modello fisico (AMRAT 2,636e-6 m²/kg, RHO) di pressione di radiazione che AstDyn non ha; il modello
   A1/A2 aggiunto non si applica.
3. **App e Yarkovsky**: la libreria applica A1/A2, ma l'app non ha un campo per inserirli: il suo
   interruttore Yarkovsky resta senza effetto. La matrice di transizione (STT) non include il termine.
4. `test_integrator_comparative.cpp` non compila; 45 avvisi clang-tidy di stile su righe nuove.
5. Il punto 2 della §5 (unità in `GaussIOD`) è **risolto** (`828acfa`); restano i punti 5–7 della §5
   e le note "Known code issue" ancora presenti nei manuali (AAS senza avanzamento del tempo nel passo,
   GRKN con velocità nulla, SABA4 di ordine 2 ancora accettato dal bridge, `j2000_to_icrs` invertita,
   ripiego silenzioso sull'EMB, due tabelle di GM, flag dei singoli pianeti, tabella dei 30 asteroidi,
   residui senza tempo-luce in `ResidualAnalysis`, moto polare, nutazione a 20 termini).

**Esito del secondo giro.** Tutti i controlli eseguiti passano e nessun numero della validazione
peggiora. **Non è una certificazione**: restano i punti aperti di §7.4.

## 8. Terzo giro — forze non gravitazionali e configurazione YAML (5 dicembre 2026, 19:40–20:00 UTC)

Codice controllato: AstDyn `46f2f17` (libreria) e `c983b7b` (test del file YAML dell'app); app
`51d46d8` con submodule a `46f2f17`, XCFramework ricostruito e non committato. Log in `log/giro3/`,
dati in `data/campagna_giro3/` e `data/forze_non_gravitazionali/`.

### 8.1 Cosa è stato aggiunto

| Aggiunta | Verifica | Commit |
|---|---|---|
| Modello JPL completo: A1, A2, A3 con g(r) = ALN (r/R0)^−NM (1 + (r/R0)^NN)^−NK (default asteroidi SBDB) | test analitici RTN e legge cometaria del manuale di Horizons | AstDyn `1da286b` |
| Pressione di radiazione radiale Cr·(A/m)·P(1 AU)·(1 AU/r)², P = 1361 W/m² / c (IAU 2015 B3); AMRAT di JPL = assorbimento totale (manuale di Horizons) | valore a 1 AU, 1/r², Cr (entro 1e-7: limite di arrotondamento sul termine solare) | AstDyn `1da286b` |
| Bennu contro Horizons JPL#118 (stato a JD 2461200.5, ±90 e ±180 g) | scarto massimo **2,31 → 0,59 km** (343 perturbatori: 0,58 km) | AstDyn `1da286b` |
| Bridge (ABI cambiata: campi in fondo a `IOC_OccultationConfig`) e app: interruttori Yarkovsky e pressione di radiazione nella scheda "Propagatore e forza", valori JPL SBDB per oggetto o manuali, pulsante "Carica da JPL SBDB" | test A attraverso il bridge, tabella sotto | app `307cfab` |
| Configurazione completa in YAML: 52 chiavi in un'unica tabella, salva/carica dal menu File e dal pannello, errori e avvisi con il nome della chiave | 11 test Swift (nuovo target); la libreria legge lo stesso file (test `LibraryReadsTheAppConfigurationFile`) | app `6a06f36`, AstDyn `c983b7b` |
| Manuali e help: capitolo YAML con tabella delle chiavi generata dal codice ed esempio reale; formule delle forze non gravitazionali | entrambi i manuali compilano (300 e 160 pagine); help 53 pagine, 0 note | AstDyn `46f2f17`, app `51d46d8` |

Test A con elementi JPL contro Horizons (mas; `scripts/nongrav_test_a.sh`, valori JPL SBDB letti il
2026-12-05):

| Oggetto | Modello | −180 g | −90 g | +90 g | +180 g |
|---|---|---:|---:|---:|---:|
| (101955) Bennu | solo gravità | 1,85 | 0,50 | 0,24 | 0,90 |
| (101955) Bennu | + pressione di radiazione, AMRAT 2,635943157e-6 m²/kg (SBDB #118) | **0,47** | 0,10 | 0,04 | **0,11** |
| (101955) Bennu | + pressione di radiazione, AMRAT 2,6e-7 (valore stampato dall'header di Horizons) | 1,71 | — | — | 0,83 |
| (99942) Apophis | solo gravità | 1,50 | 0,32 | 0,27 | 1,87 |
| (99942) Apophis | + A1, A2 (SBDB #220) | **0,01** | 0,00 | 0,00 | **0,02** |

### 8.2 Tabella dei controlli, terzo giro

| # | Controllo | Secondo giro | Terzo giro | Log | Durata |
|---|---|---|---|---|---|
| 1 | Suite gtest con dati reali | 241/241 | **247/247, 0 saltati** | `log/giro3/gtest_completo.log` | 1,2 s |
| 2 | ctest | 241/241 | **247/247** | `log/giro3/ctest.log` | 2,4 s |
| 3 | Senza variabili d'ambiente | 233 + 8 saltati | 237 passati, **10 saltati** (validazioni esterne e lettura del file YAML) | `log/giro3/gtest_senza_env.log` | — |
| 4 | ASan + UBSan | 241/241 | **247/247, 0 errori** | `log/giro3/asan_run.log` | build 60 s, esecuzione 6 s |
| 5 | Warning `-Wall -Wextra` | nessuno su righe nuove | **nessuno** nei file toccati da questo giro (ricompilazione incrementale) | `log/giro3/warnings_unici.txt` | 32 s |
| 6 | clang-tidy | 45 avvisi di stile su righe nuove | file toccati da `c850b7d`: 1066 avvisi distinti, quasi tutti in codice preesistente; **32 su righe nuove**, tutti di stile o dimensione (14 tipo di ritorno in coda, 11 inizializzatori designati, 4 `nodiscard`, 3 dimensione/complessità), **0 bugprone, 0 errori** | `scripts/clang_tidy_giro3.sh`, `log/giro3/clang_tidy_righe_di_questa_revisione.txt` | 10 s |
| 7 | `test_integrator_comparative.cpp` | non compila | **non compila** (stesso errore) | `log/giro3/test_integrator_comparative.log` | — |
| 8 | `bridge_smoke` | identico | **identico byte per byte** | `log/giro3/bridge_smoke.log` | — |
| 9 | `swift build` da zero | OK | **OK**, stesso warning preesistente | `log/giro3/swift_build_pulita.log` | 10 s |
| 10 | Test Swift | nessun target | **11/11** (nuovo target `IOccultCalcTests`) | `log/giro3/swift_test.log` | 7 s |
| 11–15 | Campagna di validazione (test A, B, C, Gauss), eventi, confronto AstDyS | identici al primo giro | **identici al secondo giro**: nessuna riga diversa in nessun file (forze non gravitazionali spente per default) | `scripts/campaign7.sh`, `data/campagna_giro3/` | 4 min 42 s |

### 8.3 Punti aperti dopo il terzo giro

1. **OWC, evento (9091)**: 15–17 km, causa non identificata.
2. **Bennu**: resta 0,47 mas a −180 g con la pressione di radiazione: è il modello termofisico di
   Yarkovsky di JPL#118, non pubblicato come A1/A2 e non riprodotto.
3. Il parametro DT (ritardo cometario) non è implementato; le forze non gravitazionali non sono
   nella matrice di transizione (STT) né in `MultiBodyPropagator::Dynamics`.
4. Le chiavi YAML che la libreria e l'app scrivono in modo diverso: `diffcorr.window_days`
   (app, giorni) contro `diffcorr.obs_years` (libreria, anni; l'app lo legge e lo converte);
   `physics.asteroids.count`, `physics.force_preset`, `physics.yarkovsky.source`, `r0`…`nk`,
   `orbit.use_jpl_horizons`, `occultation.max_diameter`, `occultation.compute_uncertainty`,
   `occultation.covariance_eq1` esistono solo nell'app. I default della libreria sono diversi da
   quelli dell'app (es. `min_sun_alt` −12 contro −6): il file salvato dall'app li scrive tutti.
5. Restano i punti 4–7 della §5 e le note "Known code issue" ancora nei manuali; i comandi YAML e la
   scheda delle forze non sono stati provati dall'interfaccia grafica, solo con i test e il build.

**Esito del terzo giro.** Tutti i controlli eseguiti passano; nessun numero della validazione
cambia a forze non gravitazionali spente. **Non è una certificazione**: restano i punti di §8.3.

## 9. Quarto giro — integratori, confronto con OWC, chiave YAML (5 dicembre 2026, 21:50–22:30 UTC)

Codice controllato: AstDyn `a6e6eb3` (manuale `20da5db`); app `01bbe3b` con submodule a
`a6e6eb3`, XCFramework ricostruito e non committato. Log in `log/giro4/`, dati in
`data/campagna_giro4/`, `data/integratori/`, `data/eventi_indipendenti/`.

### 9.1 Cosa è cambiato

| Voce | Prima | Dopo | Commit |
|---|---|---|---|
| `test_integrator_comparative.cpp` | escluso dalla build dal 15-07-2026, non compilava, riferimento fittizio ("Approx dummy") | riscritto: (9091) a un anno e (1566) Icarus attraverso il perielio contro Horizons (JPL#67, JPL#196 con A2), orbita a due corpi contro Keplero esatto; 5 test, riabilitato | AstDyn `58e71e6` |
| AAS al limite di 20 milioni di passi | usciva in silenzio: 10 anni a precisione 1e-6 davano lo stato di ~3300 giorni con l'epoca richiesta (110° di anomalia media) | eccezione esplicita | AstDyn `58e71e6` |
| AAS, tempo dentro il passo | pianeti all'inizio del passo per tutti i kick: (9091) un anno a 1e-4, **4,87 km** da Horizons | tempo che avanza con i drift: **0,009 km**; test A di (9091) a +180 g 0,45 → **0,00 mas** | AstDyn `58e71e6` |
| GRKN64, termini dipendenti dalla velocità | velocità nulla: (9091) un anno **1,48 km**, Icarus +70 g **108 km** | velocità degli stadi: **0,010 km** e **0,046 km**; test A di (9091) a +180 g 0,35 → **0,00 mas** | AstDyn `58e71e6` |
| Chiave dell'arco del fit | app `diffcorr.window_days` (giorni), libreria `diffcorr.obs_years` (anni) | chiave canonica `diffcorr.window_days` letta da entrambi; `obs_years` ancora letto, `window_days` prevale | AstDyn `a6e6eb3`, app `176ee0b` |
| OWC, lettura dell'XML nell'app | `<Elements>` letto come vettore 3D (ora UT, x, y) e velocità (dX, dY, d2X): impatto OWC di (9091) **1581 km**; 1σ dal primo campo di `<Errors>` (1,104, in larghezze d'ombra) | elementi besseliani (formato in `OccultationEvent.hpp`): **1563,79 km**, TCA 00:09:16,57 UT, 13,180 km/s, durata 0,326 s; 1σ dal quinto campo (0,0014″ = 1,85 km) | app `ae96f6a`, `01bbe3b` |

**OWC (9091), conclusione.** AstDyn con gli elementi JPL (stessa soluzione JPL#67 di OWC) dà
1563,9 km e 00:09:16,6: **0,1 km** da OWC. La stella di OWC è Gaia DR3 3363101199707149440
propagata all'evento (0,06 mas, 0,08 km). Lo scarto di 15–17 km dei giri precedenti **era un errore
di lettura dell'XML nell'app**, non una differenza fra i calcoli. Il valore OWC di (420248) (797 km)
era stato letto con lo stesso codice ed è **ritirato**: manca il suo XML. La documentazione del
formato `occelmnt` usata è quella del repository (`astdyn/include/astdyn/astrometry/OccultationEvent.hpp`);
una documentazione ufficiale di Occult/OWC non è stata trovata in rete. L'interpretazione è
confermata dalla coerenza interna del record: velocità 13,180 km/s come il nostro calcolo, durata
4,300/13,180 = 0,326 s come le 0,33 s pubblicate, TCA a 0,047 s dall'ora di riferimento.
Script `scripts/owc_9091.py`, dati `data/eventi_indipendenti/owc_9091_*`.

Integratori contro Horizons e Keplero (dal test, `data/integratori/test_comparativo_giro4.txt`):

| Caso | RKF78 | Gauss | Radau | GRKN64 | AAS (1e-4) |
|---|---:|---:|---:|---:|---:|
| (9091) +365 g, km | 0,070 | 0,010 | 0,066 | 0,010 | 0,009 |
| Icarus perielio (+35 g), km | 0,005 | 0,005 | 0,013 | 0,004 | 0,007 |
| Icarus +70 g, km | 0,045 | 0,046 | 0,268 | 0,046 | 0,054 |
| Due corpi, 10 anni, km | 6,2e-4 | 1,5e-4 | **5,1** | 7,6e-5 | 1,2e-3 |

### 9.2 Tabella dei controlli, quarto giro

| # | Controllo | Terzo giro | Quarto giro | Log | Durata |
|---|---|---|---|---|---|
| 1 | Suite gtest con dati reali | 247/247 | **253/253, 0 saltati** | `log/giro4/gtest_completo.log` | 25,4 s (il test comparativo conta ~23 s) |
| 2 | ctest | 247/247 | **253/253** | `log/giro4/ctest.log` | 26,6 s |
| 3 | Senza variabili d'ambiente | 237 + 10 saltati | 241 passati, **12 saltati** | `log/giro4/gtest_senza_env.log` | — |
| 4 | ASan + UBSan | 247/247 | **253/253, 0 errori** | `log/giro4/asan_run.log` | build 19 s, esecuzione 116 s |
| 5 | Warning nei file toccati | nessuno | **nessuno** | `log/giro4/warnings_unici.txt` | 8 s |
| 6 | clang-tidy | 32 di stile su righe nuove | **19 su righe nuove**, tutti di stile o complessità, 0 bugprone, 0 errori | `scripts/clang_tidy_giro4.sh` | — |
| 7 | `test_integrator_comparative.cpp` | non compila | **compila, riabilitato, 5/5** | `log/giro4/gtest_completo.log` | — |
| 8 | `bridge_smoke` | identico | **identico** | `log/giro4/bridge_smoke.log` | — |
| 9 | `swift build` da zero | OK | **OK**, stesso warning preesistente | `log/giro4/swift_build_pulita.log` | 12 s |
| 10 | Test Swift | 11/11 | **13/13** (YAML: chiave canonica; OWC: XML reale) | `log/giro4/swift_test.log` | — |
| 11–15 | Campagna di validazione, eventi, AstDyS | identici | **identici al terzo giro** (RKF78 e Gauss non toccati) | `scripts/campaign8.sh`, `data/campagna_giro4/` | 4 min 45 s |
| 16 | AAS e GRKN nel test A di (9091) | AAS +30 g 0,01 / +180 g 0,45 mas; GRKN 0,01 / 0,35 mas | **0,00 / 0,00 mas** per entrambi | `data/campagna_giro4/aas_grkn.txt` | AAS 8,2 s a +180 g |

### 9.3 Punti aperti dopo il quarto giro

1. **OWC (420248)**: valore ritirato, va ricalcolato quando c'è l'XML dell'evento.
2. **Radau**: 5,1 km su dieci anni a due corpi con tolleranza 1e-13 (controllo del passo); in uso
   normale (±180 g) resta entro 0,3 km.
3. **AAS**: sotto la precisione 1e-4 l'errore non scende (arrotondamento su milioni di passi);
   1e-6 costa ~100 volte il tempo.
4. **Non implementati**: il parametro DT delle comete (serve la traiettoria a t − DT dentro
   l'integratore) e le forze non gravitazionali nella STT (gradiente ~2e-10 di quello solare per la
   pressione di radiazione di Bennu a 1 AU). `GRKNIntegrator::integrate_at` restituisce stati di fine
   passo invece di interpolare.
5. Restano le altre note "Known code issue" dei manuali e i punti 5–7 della §5.

**Esito del quarto giro.** Tutti i controlli eseguiti passano e il test comparativo degli
integratori è di nuovo nella suite. **Non è una certificazione**: restano i punti di §9.3.

## 10. Quinto giro — verifica degli integratori uno a uno (5 dicembre 2026, 22:30–23:20 UTC)

Codice controllato: AstDyn `9315e6f`; app `d646831` con submodule a `9315e6f`, XCFramework ricostruito
e non committato. Programmi in `scripts/integratori/` (compilati contro la libreria con
`build_probe.py`), dati in `data/integratori/`, log in `log/giro5/`.

### 10.1 Metodo

- **Lettura del codice** di ogni integratore: coefficienti, ordine, controllo del passo,
  avanzamento del tempo dentro il passo, uso di velocità e forze, limiti di passi.
- **Ordine empirico a passo fisso** su un'orbita a due corpi (a = 2,5 AU, e = 0,3, 1000 giorni)
  contro la soluzione esatta di Keplero (`order_probe.cpp`; tolleranza enorme e passo minimo =
  massimo; per Gauss tolleranza 1e-14, perché lì governa l'iterazione implicita).
- **Confronto con Horizons** su (9091) Ishidatakaki (JPL#67) e (1566) Icarus (JPL#196, A2,
  perielio 0,187 AU il 2026-07-14) e con la soluzione esatta a due corpi, a +30, 100, 365, 1000 e
  3000 giorni da JD 2461200.5, con i parametri di default dell'app (passo 0,1 g, tolleranza 1e-12,
  AAS 1e-4) e il tempo di calcolo (`integ_compare.cpp`).

### 10.2 Esito per integratore

| Integratore | Ordine misurato (atteso) | Difetti trovati | Correzione | Prima → dopo | Commit |
|---|---|---|---|---|---|
| RK4 | 4,03 (4) | nessuno | — | — | — |
| RKF78 | 8,23 (8) | nessun difetto di codice; alla tolleranza 1e-12 l'errore su (9091) cresce fino a 41 km a 3000 g (1e-13: 5,8 km; 1e-14: 0,067 km, sempre ≤ 0,2 s) | nessuna: si propone 1e-14 come default dell'app (non applicato) | — | — |
| Gauss (Gauss-Legendre 3 stadi) | 6,00 (6) | uscite silenziose (passo sotto h_min, oltre 1e6 passi) con lo stato di un istante precedente; la "tolleranza" governa solo l'iterazione implicita (con tolleranza larga il metodo scende al 2° ordine: misurato 2,1); nessuna stima dell'errore di troncamento (il passo segue r^1,5 e il numero di iterazioni) | eccezione esplicita | — | `21099ba` |
| Radau IIA (3 stadi) | 5,71 (5, più l'estrapolazione) | teneva il passo intero invece dei due mezzi passi del controllo d'errore (32 volte l'errore stimato); Newton a blocchi diagonali | estrapolazione di Richardson; Newton semplificato accoppiato | due corpi, 10 anni, tolleranza 1e-13: **4,15 → 0,00024 km**; valutazioni −12% | `f683e3e` |
| GRKN64 (RKN 6(4)) | 5,87 (6) | (giro 4: velocità nulla nei termini dipendenti dalla velocità); `integrate_at` restituiva lo stato di fine passo; uscite silenziose | passi che finiscono sulle epoche richieste; eccezioni | `integrate_at` esatto entro 1e-3 km (test) | `21099ba` |
| AAS (Yoshida 4, passo di Sundman) | 4,00 (4); coefficienti di Yoshida verificati | (giro 4: tempo fermo nel passo, uscita silenziosa); il kick valutava le forze dipendenti dalla velocità (relatività) con la velocità di inizio kick: schema di 1° ordine in quei termini | velocità al punto medio del kick (una valutazione in più) | Icarus, 1 anno, AAS − RKF78 (1e-14): **2,50 → 0,0003 km**; Icarus +3000 g contro Horizons **54,1 → 0,91 km** | `9315e6f` |
| SABA4 | 2,00 → esatto sui due corpi | coefficienti che non sono quelli di SABA4 (c = 0,161, 0,339, 0, …) e deriva libera: 2° ordine; uscita silenziosa; vettore di stato con la STM letto come 7 corpi | riscritto: deriva kepleriana esatta (f e g), coefficienti di Laskar e Robutel, SABA2 per la stima d'errore, eccezioni; solo stato a 6 componenti | due corpi 1000 g a passo 0,5 g: **3,3e3 km → 6e-6 km**; (9091) +3000 g: 0,023 km in 150 s → 0,15 km in 0,30 s | `b85a68c` |
| OrbFit DP (5(4)) e OrbFit RK4 | ~5 e 4,03 | uscita silenziosa al limite di passi | eccezione | — | `21099ba` |

Test aggiunti (tutti in `tests/test_integrator_comparative.cpp` e `test_external_validation.cpp`):
`OrderOfConvergenceAtFixedStep`, `SABA4ExactOnTwoBody`, `SABA4AccettatoEPreciso`,
`GRKNIntegrateAtHitsTheEpochs`, `GaussRefusesToStopEarlySilently`, `AASWithRelativityOnIcarus`,
`TwoBodyTenYearsAgainstKepler` (Radau e SABA4 ora entro 0,1 km).

### 10.3 Tabella finale (dopo tutte le correzioni)

**(9091) vs Horizons** (km dalla referenza; tra parentesi il tempo di calcolo in s)

| Integratore | +30 g | +100 g | +365 g | +1000 g | +3000 g |
|---|---:|---:|---:|---:|---:|
| RKF78 | 5.8e-05 (0.00) | 0.039 (0.01) | 0.656 (0.01) | 6.483 (0.04) | 41.400 (0.11) |
| GAUSS | 6.0e-05 (0.04) | 6.6e-04 (0.11) | 0.010 (0.37) | 0.114 (0.97) | 0.140 (3.11) |
| RADAU | 4.4e-05 (0.01) | 7.3e-04 (0.04) | 0.011 (0.12) | 0.098 (0.35) | 0.072 (1.02) |
| GRKN64 | 5.8e-05 (0.02) | 6.7e-04 (0.01) | 0.010 (0.03) | 0.117 (0.08) | 0.140 (0.24) |
| AAS | 5.7e-05 (0.28) | 6.5e-04 (0.85) | 0.010 (2.77) | 0.114 (8.08) | 0.139 (30.40) |
| SABA4 | 6.0e-05 (0.00) | 6.6e-04 (0.01) | 0.010 (0.04) | 0.129 (0.10) | 0.153 (0.30) |
| RK4 | 6.9e-04 (0.03) | 0.002 (0.10) | 0.015 (0.35) | 0.143 (0.97) | 0.202 (2.91) |

**(1566) Icarus vs Horizons** (km dalla referenza; tra parentesi il tempo di calcolo in s)

| Integratore | +30 g | +100 g | +365 g | +1000 g | +3000 g |
|---|---:|---:|---:|---:|---:|
| RKF78 | 0.002 (0.02) | 0.057 (0.04) | 0.062 (0.06) | 0.247 (0.18) | 0.531 (0.49) |
| GAUSS | 0.001 (0.31) | 0.068 (1.09) | 0.085 (1.50) | 0.315 (4.44) | 0.905 (12.66) |
| RADAU | 0.002 (0.09) | 0.067 (0.30) | 0.087 (0.43) | 0.317 (1.24) | 0.965 (3.56) |
| GRKN64 | 0.002 (0.04) | 0.067 (0.09) | 0.071 (0.12) | 0.274 (0.37) | 0.529 (1.16) |
| AAS | 0.001 (3.31) | 0.068 (10.99) | 0.085 (15.00) | 0.314 (49.05) | 0.908 (154.64) |
| SABA4 | 0.001 (0.01) | 0.068 (0.02) | 0.085 (0.04) | 0.315 (0.11) | 0.906 (0.32) |
| RK4 | 0.006 (0.03) | 2.544 (0.09) | 5.014 (0.33) | 15.970 (0.93) | 85.790 (2.76) |

**due corpi esatto** (km dalla referenza; tra parentesi il tempo di calcolo in s)

| Integratore | +30 g | +100 g | +365 g | +1000 g | +3000 g |
|---|---:|---:|---:|---:|---:|
| RKF78 | 9.4e-06 (0.00) | 4.1e-05 (0.00) | 3.9e-04 (0.00) | 0.003 (0.00) | 0.009 (0.00) |
| GAUSS | 9.9e-06 (0.00) | 2.4e-06 (0.00) | 4.7e-05 (0.00) | 2.1e-05 (0.00) | 1.7e-05 (0.00) |
| RADAU | 1.4e-05 (0.00) | 2.0e-05 (0.00) | 1.0e-04 (0.00) | 4.9e-04 (0.00) | 4.9e-04 (0.00) |
| GRKN64 | 2.0e-05 (0.00) | 5.0e-06 (0.00) | 1.6e-05 (0.00) | 5.6e-05 (0.00) | 1.5e-04 (0.00) |
| AAS | 1.7e-04 (0.00) | 3.5e-04 (0.00) | 2.1e-04 (0.01) | 2.4e-04 (0.03) | 0.002 (0.10) |
| SABA4 | 1.3e-05 (0.00) | 1.4e-05 (0.00) | 1.2e-05 (0.00) | 1.2e-05 (0.00) | 8.1e-06 (0.00) |
| RK4 | 7.8e-04 (0.00) | 0.003 (0.00) | 0.009 (0.00) | 0.023 (0.00) | 0.078 (0.00) |

I valori di AAS vengono dalla ripetizione dopo la correzione del kick
(`data/integratori/confronto_aas_corretto.txt`); gli altri da `confronto_dopo_radau_saba4_gauss.txt`.
Su Icarus tutti gli integratori convergono verso 0,5–0,97 km a 3000 giorni: è la differenza fra il
nostro modello di forze e quello di Horizons, non un errore d'integrazione. RK4 a passo fisso
0,1 g non segue il perielio di Icarus (85,8 km a 3000 g): è atteso per un metodo senza controllo
del passo.

### 10.4 Controlli del quinto giro

| # | Controllo | Esito | Log |
|---|---|---|---|
| 1 | Suite gtest con dati reali | **258/258, 0 saltati** (55,7 s) | `log/giro5/gtest_completo.log` |
| 2 | ctest | **258/258** (57,4 s) | `log/giro5/ctest.log` |
| 3 | Senza variabili d'ambiente | 245 passati, 13 saltati | `log/giro5/gtest_senza_env.log` |
| 4 | ASan + UBSan | **258/258, 0 errori** (build 31 s, esecuzione 271 s) | `log/giro5/asan_run.log` |
| 5 | Campagna di validazione, eventi, AstDyS | **identici al quarto giro** (usa RKF78 e Gauss, i cui risultati non cambiano) | `scripts/campaign9.sh`, `data/campagna_giro5/` |

### 10.5 Punti aperti

1. **RKF78 alla tolleranza di default 1e-12**: errore che cresce più degli altri con le
   perturbazioni (41 km a 3000 g su (9091)); con 1e-14 si allinea agli altri. Causa non
   identificata (sui due corpi la stessa tolleranza dà 0,012 km in dieci anni). Proposta: default
   1e-14, da decidere.
2. **Gauss**: nessun controllo dell'errore di troncamento; la precisione dipende dal passo iniziale.
3. **AAS**: la STM usa solo l'Hessiano del corpo centrale; il passo di Sundman usa solo il Sole (non
   rallenta negli incontri ravvicinati con i pianeti); è 30–150 volte più lento degli altri.
4. **SABA4**: solo orbite legate (deriva kepleriana ellittica) e senza STM.

## 11. Sesto giro — tolleranza di default 1e-14 e AAS (5 dicembre 2026, 23:20–00:40 UTC)

Codice controllato: AstDyn `e70681d`; app `339dabe` (campagna con XCFramework costruito da AstDyn
`a7ac655`, che contiene la nuova tolleranza; le modifiche successive toccano solo AAS, non usato
dalla campagna). Log in `log/giro6/`, dati in `data/campagna_giro6/` e `data/integratori/`.

### 11.1 Tolleranza di default 1e-14 (scelta di Michele)

AstDynConfig e chiave `integrator.tolerance` da 1e-13 a 1e-14 (AstDyn `a7ac655`), bridge e app da
1e-12 a 1e-14 (app `339dabe`); le impostazioni salvate dell'app con il vecchio default 1e-12
passano una volta a 1e-14, una tolleranza scelta diversa resta (test). Campagna rifatta
(`scripts/campaign10.sh`, 4 min 38 s contro 4 min 27 s del quinto giro: +4 %).

Test A (elementi JPL contro Horizons, mas) con tolleranza 1e-14:

| Asteroide | −180 g | −90 g | −60 g | −30 g | +30 g | +60 g | +90 g | +180 g |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| (1) Ceres | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (2) Pallas | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (433) Eros | 0,04 | 0,01 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (101955) Bennu | 1,85 | 0,50 | 0,20 | 0,04 | 0,03 | 0,11 | 0,24 | 0,90 |
| (9091) Ishidatakaki | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |
| (420248) 2011 JW2 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 | 0,00 |

Prima (tolleranza 1e-12, §2): Ceres fino a 0,08, Pallas 0,34, (9091) 0,07, 2011 JW2 0,55 mas; ora
**0,00** per tutti e tre i casi, Eros invariato (0,04 a −180 g), Bennu invariato (forze non
gravitazionali spente). Test B (motore, elementi JPL): massimo per oggetto Ceres 0,05 → 0,01,
Pallas 0,32 → 0,01, (9091) 0,07 → 0,01, 2011 JW2 0,18 → 0,01 mas; **Eros 0,03 → 0,04 mas
(peggiora di 0,01 mas)**; Bennu 1,87 invariato. Gauss su (9091): 0,00 invariato.

Eventi (elementi JPL): (9091) 1563,9 km e TCA invariati (0,0000001 MJD); **(420248) 847,6 → 847,4 km,
cioè 0,4 km dal calcolo indipendente (847,8 km) invece di 0,2 km: peggiora di 0,2 km**. Con la
`.eq1`: (420248) 812,5 → 812,3 km, (9091) invariato. Confronto con AstDyS: differenze ≤ 0,1 mas.
Tempo di una propagazione di ±180 g: 0,08–0,21 s.

### 11.2 AAS reso competitivo

| Passo | Misura (prima → dopo) | Commit |
|---|---|---|
| Somma compensata (Kahan) di q, p, t | due corpi 1000 g: precisione 1e-4 2,1e-4 → 6,9e-7 km; 1e-6 3,9e-3 → 2,1e-6 km (l'errore ora scende con la precisione) | `4850e2b` |
| Precisione 1e-3 invece di 1e-4 (ordine 4) | (9091) 3000 g 0,139 km in 2,7 s invece di 0,14 km in 30 s; Icarus 0,90 km in 12,6 s invece di 155 s | (misura) |
| Ordine 6 (triplo salto di Yoshida), predefinito, precisione 1e-2 | ordine misurato 5,93–6,00; (9091) 3000 g **0,138 km in 0,83 s**; Icarus **0,90 km in 3,6 s**; due corpi 3000 g 2,5e-3 km | `4850e2b` |
| Passo simmetrico nel tempo (opzione) | vedi 11.3 | `e70681d` |

Confronto a 3000 giorni con i default (`data/integratori/aas_final.txt`): GRKN64 0,14 km in 0,27 s e
0,53 km in 1,06 s; RKF78 a 1e-14 0,067 km in 0,18 s e 0,91 km in 0,64 s. **AAS ora ha la stessa
accuratezza ma resta 3–6 volte più lento** di GRKN e RKF78: per lo stesso errore fa circa 35 000
valutazioni di forza su (9091) contro circa 3 000 di RKF78 (24 µs l'una). Il passo considera solo
il Sole (non rallenta negli incontri con i pianeti) e la STM usa solo l'Hessiano del Sole:
non modificati.

### 11.3 Simpletticità di AAS (misurata)

Orbita a due corpi, 200 orbite (288 761 giorni), energia e momento angolare relativi agli
stessi istanti di fase (`scripts/integratori/energy_drift.cpp`, `data/integratori/drift_*.txt`):

| Caso (e = 0,6, passi grandi: troncamento dominante) | dE/E a 50 / 100 / 150 / 200 orbite | Comportamento |
|---|---|---|
| AAS, passo adattivo (precisione 0,08) | −7,2e-9 / −1,4e-8 / −2,2e-8 / −2,9e-8 | **deriva lineare: non simplettico** |
| AAS, passo simmetrico nel tempo (0,08) | +5,7e-11 / +7,4e-11 / +7,2e-11 / +6,1e-11 | limitato, oscillante |
| AAS, passo simmetrico con 2 iterazioni | +8,6e-9 / … / +7,3e-8 | deriva (il punto fisso va risolto) |
| AAS, passo fisso 40 g | 2,3e-3 / 2,9e-4 / 8,6e-4 / 4,8e-3 | nessuna deriva, ma impreciso al perielio |
| RKF78 1e-9 | +1,8e-7 / +3,5e-7 / +5,3e-7 / +7,1e-7 | deriva lineare |
| GRKN 1e-9 | −6,2e-9 / −1,2e-8 / −1,8e-8 / −2,5e-8 | deriva lineare |

Con e = 0,3 e passi piccoli (default): AAS adattivo resta al livello dell'arrotondamento (≤ 4e-15)
in 200 orbite, RKF78 a 1e-12 deriva linearmente (1,6e-12 → 6,4e-12; momento angolare 3,9e-11 →
1,6e-10), RKF78 a 1e-14 −4,7e-13 → −2,0e-12. Con la relatività del Sole (dipende dalla velocità,
kick al punto medio non simplettico) energia e momento angolare newtoniani non sono più invarianti:
variazioni 1,7–9,8e-13 per AAS e 4,7e-12 per RKF78 a 1e-14 in 200 orbite. Costo del passo
simmetrico: circa 4 volte ((9091) 3000 g 3,6 s, Icarus 19,6 s, stessi errori). Opzione
`integrator.aas_time_symmetric`, predefinita **false**.

### 11.4 Controlli del sesto giro

| # | Controllo | Esito | Log |
|---|---|---|---|
| 1 | Suite gtest con dati reali | **260/260, 0 saltati** (22,8 s) | `log/giro6/gtest_completo.log` |
| 2 | ctest | **260/260** | `log/giro6/ctest.log` |
| 3 | Senza variabili d'ambiente | 246 passati, 14 saltati | `log/giro6/gtest_senza_env.log` |
| 4 | ASan + UBSan | **260/260, 0 errori** (build 30 s, esecuzione 214 s) | `log/giro6/asan_run.log` |
| 5 | Test Swift | **15/15** (1 saltato: istantanee dell'interfaccia) | — |
| 6 | Campagna di validazione | rifatta, risultati in 11.1 | `data/campagna_giro6/` |

### 11.5 Punti aperti

1. (420248): con 1e-14 l'impatto si allontana di 0,2 km dal calcolo indipendente (da 0,2 a 0,4 km).
2. AAS: 3–6 volte più lento di GRKN/RKF78; passo e STM con il solo Sole; passo simmetrico 4 volte
   più costoso, non predefinito.
3. Con le forze dipendenti dalla velocità nessun integratore è simplettico in senso stretto.


## 12. Confronto con OWC sull'evento (420248) (6 dicembre 2026, 01:10 UTC)

Michele ha incollato il record OWC dell'evento (420248) 2011 JW2 del
2026-12-25, in testo semplice; il record è trascritto con i tag `occelmnt`
in `data/eventi_indipendenti/owc_420248_20261225.txt` (non è il file XML
originale). Lo script `scripts/owc_event.py` è `owc_9091.py` con stella e
data come argomenti: sull'XML di (9091) riproduce identica
`owc_9091_analisi.txt`. Uscita: `data/eventi_indipendenti/owc_420248_analisi.txt`.

| Grandezza | OWC (elementi besseliani) | AstDyn, elementi JPL (giro 6) | Indipendente (Horizons + Gaia) | AstDyn, `.eq1` (giro 6) |
|---|---:|---:|---:|---:|
| TCA (UT) | 00:12:30,72 | 00:12:30,74 | 00:12:30,754 | 00:12:33,80 |
| Impatto | 847,22 km | 847,4 km | 847,8 km | 812,3 km |
| Velocità | 14,763 km/s | 14,76 km/s | 14,763 km/s | 14,76 km/s |
| Durata | 0,312 s (4,600 km / v; OWC 0,31 s) | 0,31 s | — | 0,31 s |
| 1σ trasversale | 0,0647″ = 99,9 km | — | — | 102,2 km |

- **Soluzione orbitale.** OWC dichiara `JPL#23+INTG:2026-Mar-14`; l'API SBDB
  di JPL, interrogata il 2026-12-06, dà per (420248) `orbit_id` 23,
  `soln_date` 2026-03-14 11:15:30. È la stessa soluzione usata da AstDyn
  (elementi da Horizons) e dai vettori del calcolo indipendente
  (`horizons_vectors_420248.txt`, `{source: JPL#23}`).
- **Stella.** UCAC4 575-034498 di OWC (6,88600685 h, 24,8000711°) e Gaia DR3
  3381329040909932032, propagata col moto proprio all'evento, distano
  0,65 mas (+0,24 in RA·cos δ, −0,61 in Dec), 1,0 km all'asteroide: è la
  stessa stella.
- **Esito.** Con la stessa soluzione JPL AstDyn sta a **0,2 km** e 0,02 s da
  OWC; il calcolo indipendente a 0,6 km. Con la `.eq1` di AstDyS lo scarto è
  34,9 km, 0,34σ. Il valore OWC di 797 km citato nel §9 (e lì già
  ritirato) è sostituito da 847,22 km; il §9 non è stato modificato.

## 13. Settimo giro — nutazione IAU 2000A, moto polare, frame bias, GM, EMB, covarianza (6 dicembre 2026, 00:10–02:00 UTC)

Codice controllato: AstDyn `1354eb3`; app con submodule a `1354eb3` e libomp statica nel bridge
(app `ff21d2e`). Dati in `data/campagna_giro7/`, `data/nutazione_moto_polare/`, `data/covarianza/`,
`data/costanti/`; campagna `scripts/campaign11.sh` (= `campaign10.sh` più le tracce d'ombra).

### 13.1 Suite e build

- `ctest` senza variabili d'ambiente: 264 passati **di cui 16 saltati** (servono i percorsi delle
  effemeridi, degli SPK, del catalogo osservatori e dei dati: `log/giro7/ctest_senza_env.log`).
  Con le variabili (`ASTDYN_EPHEMERIS_PATH`, `ASTDYN_ASTEROID_SPK`, `ASTDYN_ASTEROID_SPK_FULL`,
  `ASTDYN_OBSCODES`, `ASTDYN_TEST_DATA`): **264/264, 0 saltati** (`log/giro7/gtest_con_dati.log`,
  dopo `43b5f67`). Una stesura precedente di questo paragrafo diceva "264/264" senza distinguere i
  saltati. Al primo lancio di questo giro due test (`Dut1Test.ReadsIersFinalsFile`,
  `Dut1Test.LinesWithoutUt1AreIgnored`) fallivano sotto ctest perché non trovavano il file di dati:
  lo cercano con un percorso relativo alla cartella di lancio, e ctest lancia dalla cartella di
  build. Lo stesso binario lanciato dalla cartella `astdyn/` li passa, sia con le modifiche di
  questo giro sia con il codice di `6e0196a`. Ora il percorso viene da CMake (`8b414df`).
- XCFramework ricostruito da `1354eb3`: nessun warning nuovo (restano due avvisi di deprecazione di
  `GaiaClient` in `GaiaDR3Catalog.cpp`, preesistenti), `otool -L` senza `/opt/homebrew`, minos 14.0.
- App: `swift build` senza warning, test Swift 15/15 (1 saltato), `bridge_smoke` identico byte per
  byte a quello della dylib precedente.

### 13.2 Nutazione IAU 2000A, origine CIO, moto polare (`8b414df`)

Prima: nutazione IAU 2000B **ridotta a 20 termini**, s = −XY/2, moto polare identità. Ora: IAU 2000A
completa (678 termini luni-solari e 687 planetari, coefficienti copiati da ERFA v2.0.1 con
`astdyn/tools/generate_iau2000a_tables.py`), aggiustamenti IAU 2006, s06, s′, e x_p, y_p letti da
`finals2000A.all` (IERS, scaricato il 2026-12-05 17:42 UTC, Last-Modified 2026-12-03).

Confronto con ERFA (pyerfa 2.0.1.5) su 26 epoche 2025-01-01…2026-12-25, x_p e y_p dal file IERS
(`scripts/nut_compare.cpp`, `scripts/gen_ref.py`, uscita `data/nutazione_moto_polare/nut_compare.txt`):

| Grandezza | Prima | Dopo |
|---|---:|---:|
| Matrice GCRS→CIRS (c2i06a), scarto angolare | 1,0–6,7 mas | ≤ 2,3e−8 mas |
| Matrice GCRS→ITRS (c2t06a) con moto polare | 324–477 mas (10,0–14,7 m a terra) | ≤ 2,3e−8 mas (7e−7 mm) |

Test di unità contro ERFA (`tests/test_celestial_to_terrestrial_erfa.cpp`, sei epoche 1990–2080):
nutazione entro 0,01 µas, s entro 0,1 µas, matrice completa entro 50 µas (soglie del test).

Effetto sugli eventi del 2026-12-25 (elementi JPL, `scripts/event_path.cpp`, `scripts/path_diff.py`,
tracce in `data/nutazione_moto_polare/` e `data/campagna_giro7/path_*.txt`): la traccia d'ombra a
terra (centro, bordi e 1σ) si sposta di

| Evento | prima → dopo `8b414df` | prima → giro 7 (`1354eb3`) |
|---|---|---|
| (9091) | medio 8,12 m, massimo 11,16 m | medio 8,15 m, massimo 11,35 m |
| (420248) | medio 6,30 m, massimo 11,14 m | medio 6,35 m, massimo 12,04 m |

Parametro d'impatto, TCA e velocità **invariati** (grandezze geocentriche). Il moto polare per il
2026-12-25 è una **previsione** IERS (flag P): x_p = 0,0844″, y_p = 0,3537″, incertezza dichiarata
3,8 mas (~0,1 m). Test B (posizione astrometrica geocentrica) **identico** al sesto giro: nutazione
e moto polare non vi entrano.

### 13.3 Frame bias (`cf58310`)

`j2000_to_icrs()` restituiva la matrice ICRS→J2000 (coincide con `eraBp06` rb entro 0,094 mas,
dista 46 mas da quella giusta). Ora è la trasposta della rotazione IERS 2010 eq. 5.33 con
dα₀ = −14,6 mas: entro 0,001 mas da ERFA (test `FrameBiasDirectionMatchesErfa`). Nessun chiamante
in `src/`: effetto sui risultati nullo.

### 13.4 Una sola tabella GM (`e5ed6fe`)

Fonte: NAIF `gm_de440.tpc` (`data/costanti/`, scaricato il 2026-12-06). `Constants.hpp` aveva i
valori DE440 dei sistemi planetari; `PlanetaryData.hpp`, usata dalla dinamica, aveva Marte senza
satelliti e Saturno, Urano, Nettuno da un'altra effemeride (fino a 1,3e−6 relativo). Ora
`PlanetaryData` rimanda a `constants::`. Il GM del Sole resta k² in km³/s² (132712440041,9394): il
valore DE440 (…41,27942) rompe la coerenza con la dinamica (k²) e con gli elementi gaussiani —
misurato: tre test di convergenza a due corpi passavano da < 1e−3 km a 0,024 km in 1000 giorni.
Effetto sulla campagna: Test A identico in mas (cambiano solo ultime cifre di Δa, Δe), Test B
identico salvo (9091) a −180 g 0,01 → 0,00 mas e (420248) un segno di 0,00, confronto AstDyS
(`three.txt`) all'ultima cifra (1e−9°), eventi identici.

### 13.5 Ripiego sull'EMB (`1354eb3`)

`DE441Provider` restituiva in silenzio il baricentro Terra-Luna se l'SPK non aveva la Terra (399)
o la Luna (301); ora lancia un'eccezione. **Verificato solo leggendo il codice** e con la suite: non
c'è un SPK con l'EMB e senza 399 per provarlo.

### 13.6 Covarianza e sigma trasversale: verifica

Percorso nel codice (bridge `eq1_covariance`, `OccultationLogic::apply_uncertainty`):
1. covarianza 6×6 del `.eq1` di AstDyS, elementi equinoziali (a [AU], h, k, p, q, λ [°]),
   triangolo superiore (`CovarianceIO::read_eq1`, controllo di simmetria e definita positività);
2. scala ad a [km], λ [rad], jacobiana equinoziale→cartesiano, poi AU e AU/giorno;
3. trasporto lineare (Φ) e del secondo ordine (Ψ) con `StateTransitionTensor` (nucleo DKD Yoshida-4
   con passo AAS, precisione 1e−4): **stato nominale con tutte le forze**, gradienti con Sole, J2
   solare e termini diretti dei pianeti e asteroidi (senza relatività, termini indiretti, forze
   non gravitazionali);
4. proiezione sul piano del cielo all'evento, somma della covarianza della stella Gaia DR3 (5×5
   con correlazioni, quando la soluzione ha 5 o più parametri);
5. sigma lungo la normale alla velocità dell'ombra, moltiplicata per la distanza.

La covarianza ricavata da un nostro fit (`ioc_fit_orbit`, cartesiana) è calcolata e salvata
nell'app, che ne mostra la σ di posizione all'epoca del fit, ma **non entra nella sigma
dell'evento**: non implementato. Nell'app la sigma dell'evento esiste solo nel confronto OWC o
con la chiave YAML `occultation.covariance_eq1`.

Verifiche indipendenti, propagando con il motore (RKF78, tolleranza 1e−14, tutte le forze):

| Evento | σ lineare (STT) | σ lineare a differenze finite, ±1σ lungo i 6 autovettori | asimmetria ±1σ | Monte Carlo |
|---|---:|---:|---:|---|
| (9091) | 23,219 km | 23,216 km | ≤ 0,7 m | 500 orbite: 21,85 km; ogni orbita coincide con la previsione lineare entro 1,2 m (rms 0,4 m) |
| (420248) | 102,176 km | 102,176 km | ≤ 2,1 m | in corso |

(`scripts/mc_sample_eq1.py`, `scripts/mc_event.cpp`, `scripts/fd_sigma_samples.py`, dati in
`data/covarianza/`). La σ del Monte Carlo di (9091) è più bassa di quella lineare per il
campionamento: le 500 orbite estratte hanno deviazione 0,953 lungo l'autovettore dominante
invece di 1, e la mappa lineare applicata alle stesse orbite dà 21,847 km. Conclusione: a queste
distanze di tempo la propagazione è lineare entro il metro e la σ lineare è quella giusta per la
covarianza AstDyS.

Lo scarto di 44–58 km fra la traiettoria nominale della STT e la traccia dell'evento, visto con gli
elementi JPL, **non è un errore del nucleo**: la STT parte dalla `.eq1` e la traccia dagli elementi
JPL, che differiscono lungo la traccia di 3,4 s × 13,18 km/s = 45 km per (9091). Con la `.eq1` per
entrambe lo scarto è 1,2 km (approssimazione lineare del tempo-luce), invariato con precisione
1e−4, 1e−5, 1e−6 (la σ non cambia nella quinta cifra).

Confronto con OWC: per (9091) OWC dà 1,85 km contro i nostri 23,2 km, per (420248) 99,9 km contro
102,2 km. OWC usa le soluzioni JPL (JPL#67 e JPL#23, "Known errors"); dall'API SBDB di JPL
(`data/covarianza/sbdb_*.json`, 2026-12-06) l'incertezza formale di a è 5,4e−10 AU per JPL#67
contro 5,35e−9 AU della `.eq1` AstDyS (10 volte), e 3,2e−8 contro 4,8e−8 AU per JPL#23. La differenza
su (9091) viene quindi dalla covarianza della soluzione orbitale, non dal metodo; il calcolo di OWC
non è stato riprodotto (le sigma di SBDB sono a epoche di covarianza diverse e servono solo come
ordine di grandezza).

## 14. Covarianza dal nostro fit e propagatore della STM (6 dicembre 2026, 01:40–02:10 UTC)

Codice: AstDyn `045c387`, `43b5f67`; app `09b61c1`. Dati in `data/covarianza/fit/` e
`data/covarianza/rwo/` (`.rwo` di AstDyS scaricati il 2026-12-06 da
`newton.spacedys.com/~astdys2/mpcobs/numbered/`).

### 14.1 Quale integratore usa la propagazione della covarianza

- **Sigma degli eventi** (`StateTransitionTensor`): nucleo proprio, fisso, Drift-Kick-Drift di
  Yoshida di ordine 4 con il passo di AAS (precisione 1e−4, modificabile solo con
  `ASTDYN_STT_PRECISION`), indipendente dall'integratore scelto. Traiettoria nominale con tutte le
  forze; variazionali con Sole, J2 solare e termini diretti di pianeti e asteroidi (senza
  relatività, termini indiretti, forze non gravitazionali). Verificato contro RKF78 a 1e−14 con
  tutte le forze (§13.6): differenze finite 23,216/102,176 km contro 23,219/102,176 km; Monte Carlo
  di 500 orbite per evento, ciascuna entro 1,1 m ((9091)) e 6,4 m ((420248)) dalla previsione
  lineare (`data/covarianza/mc_confronto_lineare.txt`).
- **Fit** (`StateTransitionMatrix`): RKF78 dedicato a tolleranza 1e−11, jacobiana analitica di Sole
  e pianeti (diretti), senza asteroidi, relatività e forze non gravitazionali. L'opzione della
  jacobiana numerica (`STMSettings::use_numerical_jacobian`, chiave JSON `stm.use_numerical_jacobian`)
  è letta dal caricatore JSON ma **non viene mai applicata** al fit: codice morto, non modificato.

### 14.2 Due errori trovati nel fit

| Errore | Effetto misurato | Correzione |
|---|---|---|
| Codice osservatorio sconosciuto → osservazione ridotta **dal geocentro**, in silenzio | (420248), orbita `.eq1` di AstDyS: residui RMS 1,39″ (RA) e 1,34″ (Dec) senza il catalogo MPC degli osservatori, 0,373″ e 0,338″ con il catalogo; AstDyS nel `.rwo` 0,375″ e 0,291″. Fit senza catalogo: 58 osservazioni scartate su 289, RMS 1,17″, impatto 1001,5 km | `43b5f67`: il fit si ferma con l'elenco dei codici sconosciuti |
| Fit in GCRF: covarianza restituita senza rotazione, mentre il bridge la dichiara eclittica | nessuno con i default (integrazione eclittica) | `045c387`: covarianza sempre in ECLIPJ2000 |

L'app carica il catalogo degli osservatori prima del fit (`AsteroidSheets.swift`); gli strumenti
di validazione e le sonde di questo rapporto prima di questo giro non lo facevano.

### 14.3 Covarianza dal fit fino all'evento

Bridge (`09b61c1`): `IOC_OccultationConfig.covariance_source` (`IOC_COVARIANCE_ASTDYS` default,
`IOC_COVARIANCE_FIT`), `fit_covariance[36]` (stato cartesiano eclittico J2000, AU e AU/giorno) ed
epoca; la covarianza del fit si accetta solo con gli elementi del fit (stessa epoca) e per un solo
oggetto. Stessa catena di §13.6 dopo la covarianza iniziale. App: opzione "Covarianza dell'orbita"
(YAML `occultation.covariance_source: astdys | fit`, default `astdys`); il confronto OWC scrive
l'origine accanto alla 1σ e, senza covarianza del fit, non calcola la 1σ invece di ripiegare su
AstDyS. Test Swift 16/16 (1 saltato).

Cosa fa il nostro fit rispetto a OrbFit/AstDyS (verificato nel codice e nei file):
- pesi a priori: colonne RMS del `.rwo` (modello d'errore di AstDyS; l'intestazione dei due file
  dichiara `errmod = 'fcct14'`);
- debiasing: sottrae le colonne Bias del `.rwo` (correzione di catalogo pubblicata da AstDyS);
- in più, **non** come AstDyS: riduzione dei pesi per notte (σ·√(N/4) per N > 4, Veres 2017),
  secondo passaggio con pesi per stazione ricavati dai nostri residui, nostro rigetto degli outlier
  (i flag di selezione del `.rwo` non sono usati);
- covarianza (AᵀWA)⁻¹ con i pesi a priori, **non** moltiplicata per il χ² ridotto.
Non è quindi equivalente a OrbFit/AstDyS.

Risultati (`scripts/fit_covariance_event.cpp`, `scripts/fd_sigma_fit.py`, `data/covarianza/fit/`),
modello di forze completo, RKF78 1e−14, catalogo osservatori caricato:

| | (9091) | (420248) |
|---|---:|---:|
| Osservazioni / scartate (nostro fit) | 3402 / 70 | 289 / 0 |
| Scartate da AstDyS nel `.rwo` | 11 | 1 |
| RMS nostro fit | 0,350″ | 0,362″ |
| χ² / gradi di libertà / χ² ridotto | 3045,1 / 6658 / **0,457** | 346,7 / 572 / **0,606** |
| Impatto con l'orbita del fit | 1559,8 km | 922,7 km |
| Impatto: `.eq1` AstDyS / elementi JPL / OWC | 1565,7 / 1563,9 / 1563,79 km | 812,3 / 847,4 / 847,22 km |
| 1σ dal fit: STT / differenze finite RKF78 | 12,115 / 12,111 km | 57,652 / 57,651 km |
| 1σ dalla `.eq1` AstDyS | 23,22 km | 102,18 km |
| Distanza del fit da JPL, in σ del fit | 4,1 km = 0,34σ | 75,3 km = 1,31σ |
| Distanza di AstDyS da JPL, in σ di AstDyS | 1,8 km = 0,08σ | 35,1 km = 0,34σ |

Valutazione: la propagazione della covarianza del fit è verificata (differenze finite entro 4 m),
ma **la covarianza del fit in sé non lo è**: χ² ridotto 0,46–0,61 (pesi a priori pessimisti per i
residui che otteniamo dopo i pesi per stazione), rigetto degli outlier più severo di AstDyS su
(9091), e su (420248) un'orbita a 1,31σ da JPL contro 0,34σ di AstDyS. Due eventi non bastano per
dire quale sigma sia realistica. L'opzione resta **facoltativa**, con default AstDyS, e l'origine è
sempre indicata accanto alla sigma.

### 14.4 XML di OWC per (420248)

Michele ha incollato l'XML completo del record (2026-12-06), salvato in
`data/eventi_indipendenti/owc_420248_20261225.xml`: i campi coincidono uno per uno con la
trascrizione di §12 e `scripts/owc_event.py` dà un'uscita identica a `owc_420248_analisi.txt`
(847,22 km, TCA 00:12:30,72 UT). La riserva "trascritto da testo" è tolta da documento di
validazione, manuali e report; §12 resta com'era.

## 15. Fit "come AstDyS" (6 dicembre 2026, 01:30–02:30 UTC)

Codice: AstDyn `be7d4bf` (flag di selezione del `.rwo`, `fit_use_rwo_selection`), `e46311d` (RMS
999 del `.rwo` conservato); app `0b3ae05` (`fit_astdys_mode`, YAML `diffcorr.use_rwo_selection`,
covarianza del fit con elementi propagati). Dati in `data/covarianza/fit_modi/`.

### 15.1 Due correzioni al lettore `.rwo` e al fit

| Errore | Effetto | Correzione |
|---|---|---|
| RMS del `.rwo` ≥ 100″ sostituito dal default 1″ (AstDyS usa 999 per "peso nullo") | (420248): una riga WISE (C51, "O x") entrava nel fit con peso 1″ e, senza posizione del satellite, ridotta dal geocentro; impatto del fit di default 922,7 → 922,1 km | `e46311d`, test sulla riga reale |
| Controllo dei codici osservatorio (§14.2) bloccava anche le osservazioni di peso nullo | il fit di (420248) si fermava su C51 | `e46311d`: ignorate le osservazioni con σ ≥ 100″ |

### 15.2 Confronto dei modi del fit

"Come AstDyS": solo le osservazioni con flag A = 1 nel `.rwo`, pesi a priori del `.rwo`, nessuna
ripesatura per notte o per stazione, nessun rigetto proprio degli outlier. Modello di forze
completo, RKF78 1e−14, catalogo osservatori caricato (`scripts/fit_covariance_event.cpp`).

| | (9091) default | (9091) come AstDyS | (420248) default | (420248) come AstDyS |
|---|---:|---:|---:|---:|
| Osservazioni usate / scartate | 3402 / 70 | 3391 / 0 | 289 / 0 | 288 / 0 |
| Accettate da AstDyS nel `.rwo` | 3391 | 3391 | 288 | 288 |
| RMS | 0,350″ | 0,378″ | 0,362″ | 0,347″ |
| χ² ridotto | 0,457 | 0,170 | 0,606 | 0,306 |
| Impatto con l'orbita del fit | 1559,76 km | **1565,39 km** | 922,14 km | **811,55 km** |
| Impatto con la `.eq1` di AstDyS | 1565,74 km | 1565,74 km | 812,30 km | 812,30 km |
| 1σ con la covarianza del fit | 12,11 km | **23,18 km** | 57,66 km | **96,67 km** |
| 1σ con la covarianza `.eq1` | 23,22 km | 23,22 km | 102,18 km | 102,18 km |
| 1σ con la covarianza scalata per χ² ridotto | 8,20 km | 9,55 km | 44,86 km | 53,45 km |

Verifiche: differenze finite RKF78 sul fit come AstDyS di (420248) 96,674 km contro 96,674 del
trasporto; con gli elementi del fit propagati a MJD 61390 la 1σ resta 96,6738 km e l'impatto
811,5537 km (`prop_420248.txt`).

Conclusioni:
- con selezione e pesi di AstDyS il nostro fit ritrova l'orbita della `.eq1` (0,35 e 0,75 km
  sull'impatto) e la sua covarianza (1σ entro 0,2 % e 5 %);
- il fit di default dell'app se ne allontana (6,0 e 109,8 km) per i pesi per notte e per stazione e
  per il rigetto proprio degli outlier;
- il χ² ridotto è sotto 1 in tutti i casi (pesi a priori pessimisti); AstDyS pubblica la covarianza
  **non scalata**, e la nostra non scalata è quella che la riproduce. Si usa quindi la covarianza
  non scalata; quella scalata è riportata solo per confronto.

Default **non cambiato** (resta il fit di default dell'app e, per la 1σ, la covarianza AstDyS):
la scelta spetta a Michele.

### 15.3 Fit come AstDyS predefinito nell'app (scelta di Michele, 6 dicembre 2026)

App `f3974f4`: `diffcorr.use_rwo_selection` vale `true` di default, anche per le configurazioni
salvate prima che il campo esistesse; una scelta esplicita già salvata resta com'è (test Swift
`testFitLikeAstDySIsTheDefault`). Il bridge (`ioc_default_occultation_config`) imposta
`fit_astdys_mode = 1`: con configurazione NULL il fit di (420248) usa 288 osservazioni, χ² ridotto
0,3057, semiasse identico al fit come AstDyS di §15.2 alle 12 cifre. Il default della libreria
(`AstDynConfig::fit_use_rwo_selection`) resta `false` per chi la usa direttamente. La 1σ degli
eventi resta calcolata dalla covarianza AstDyS (`.eq1`), con quella del fit come opzione.
Controlli: `swift build` senza warning, test Swift 17/17 (1 saltato), `bridge_smoke` identico.
