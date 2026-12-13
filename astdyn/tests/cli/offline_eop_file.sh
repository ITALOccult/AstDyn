#!/bin/sh
# Off-line, il file Earth orientation (IERS) e' obbligatorio: se manca o non si
# legge il programma esce con 1 e lo nomina, senza usare la tabella interna.
# Con le effemeridi installate, la variabile ASTDYN_EOP_FILE e la chiave
# earth_orientation.file devono dare lo stesso evento reale di (9091).
# Uso: offline_eop_file.sh <ioccultcalc> <sorgente astdyn> <cartella di lavoro>
IOCCULTCALC=$1; SOURCE_DIR=$2; WORK_DIR=$3
EPHEMERIS_DIR="${ASTDYN_EPHEMERIS_DIR:-$HOME/.ioccultcalc/ephemerides}"
EOP_FILE="$SOURCE_DIR/validation/data/iers/finals2000A_2025-2027.all"
DATA_DIR="$SOURCE_DIR/tests/data/cli"
rm -rf "$WORK_DIR" && mkdir -p "$WORK_DIR" && cd "$WORK_DIR" || exit 1

run() {  # run <effemeride> <altre opzioni...>
    ephemeris=$1; shift
    "$IOCCULTCALC" --off-line-mode --asteroid 9091 --eq1 "$SOURCE_DIR/validation/data/astdys/9091.eq1" \
        --asteroid-info "$DATA_DIR/asteroid_9091.csv" --star "$DATA_DIR/stars_9091_senza_colore.csv" \
        --ephemeris "$ephemeris" --jd-start 2461399.4 --duration 0.2 --min-moon-dist 0 "$@" > run.log 2>&1
}
expect_refused() {  # expect_refused <caso>: ultimo codice di uscita in $code
    [ "$code" = 1 ] && grep -q "ERRORE: Earth orientation file not found or unreadable" run.log && return
    echo "$1: uscita $code, attesa 1 con l'errore sul file EOP"; cat run.log; exit 1
}

echo "segnaposto" > any.bsp
: > empty.all
printf 'earth_orientation:\n  file: "missing.all"\n' > missing.yaml
ASTDYN_EOP_FILE=missing.all run any.bsp; code=$?; expect_refused "variabile, file assente"
ASTDYN_EOP_FILE=empty.all run any.bsp; code=$?; expect_refused "variabile, file vuoto"
ASTDYN_EOP_FILE="$EOP_FILE" run any.bsp --conf missing.yaml; code=$?; expect_refused "chiave, file assente"
echo "file EOP assente o illeggibile: uscita 1"

for file in de440s.bsp sb441-n16.bsp; do
    [ -f "$EPHEMERIS_DIR/$file" ] || { echo "manca $EPHEMERIS_DIR/$file: parte con i dati saltata"; exit 0; }
done
printf 'earth_orientation:\n  file: "%s"\n' "$EOP_FILE" > eop.yaml
printf 'verbose: true\n' > no_eop.yaml
ASTDYN_EOP_FILE="$EOP_FILE" run "$EPHEMERIS_DIR/de440s.bsp" --conf no_eop.yaml \
    --asteroid-ephemeris "$EPHEMERIS_DIR/sb441-n16.bsp" --json-output variable.json || { cat run.log; exit 1; }
ASTDYN_EOP_FILE=missing.all run "$EPHEMERIS_DIR/de440s.bsp" --conf eop.yaml \
    --asteroid-ephemeris "$EPHEMERIS_DIR/sb441-n16.bsp" --json-output key.json || { cat run.log; exit 1; }
grep -q "9091" variable.json || { echo "nessun evento"; cat variable.json; exit 1; }
# prediction_mjd e' l'ora del calcolo.
for source in variable key; do grep -v '"prediction_mjd"' $source.json > $source.txt; done
cmp variable.txt key.txt || { echo "la chiave e la variabile danno eventi diversi"; exit 1; }
echo "variabile e chiave: stesso evento"
