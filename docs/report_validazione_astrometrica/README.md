# Report di validazione astrometrica (versione italiana)

Report tecnico-scientifico sulla validazione della catena astrometrica e delle
occultazioni di AstDyn: confronto con JPL Horizons (test A e B), calcolo con gli
elementi AstDyS (test C), riproduzione degli eventi OWC (test D), covarianza e
sigma trasversale, integratori, orientazione della Terra, budget degli errori,
limiti noti. La traduzione inglese seguirà.

Ogni numero viene dai file del controllo qualità in
`astdyn/docs/qc/2026-12-05/` (dati in `data/`, script in `scripts/`).

## Rigenerare

```bash
cd figure && python3 -I genera_tabelle.py && python3 -I genera_figure.py && cd ..
latexmk -pdf report_validazione_astrometrica.tex
```

Servono Python 3 con matplotlib e numpy, e una distribuzione LaTeX (MacTeX).
