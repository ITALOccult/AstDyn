# Rapporto di controllo qualità — AstDyn e IOccultCalc-app

Data delle misure: 5 dicembre 2026 (macOS, Apple Silicon arm64, clang di Xcode).
Codice controllato:

- AstDyn (ITALOccult/AstDyn, branch `claude/project-thread-kat0pg`, PR #1): commit `0ca1a7d`.
- IOccultCalc-app (ITALOccult/IOccultCalc-app, branch `feature/jpl-orbit-source`, PR #1): commit `d4befba`,
  submodule `external/AstDyn` a `0ca1a7d`.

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
