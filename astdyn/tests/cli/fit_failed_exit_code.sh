#!/bin/sh
# Un fit richiesto che fallisce fa uscire ioccultcalc con codice 5 anche in
# linea (fino alla 4.3.1 solo fuori linea), dopo aver scritto le previsioni con
# l'orbita data. Il .rwo di (9091) e' vuoto: il fit non ha osservazioni.
# Uso: fit_failed_exit_code.sh <ioccultcalc> <sorgente astdyn> <cartella di lavoro>
# Esce con 77 (test saltato) se mancano le effemeridi di ioccultcalc_setup.py.
IOCCULTCALC=$1; SOURCE_DIR=$2; WORK_DIR=$3
EPHEMERIS_DIR="${ASTDYN_EPHEMERIS_DIR:-$HOME/.ioccultcalc/ephemerides}"
SKIPPED=77; FIT_FAILED=5
for file in de440s.bsp sb441-n16.bsp; do
    [ -f "$EPHEMERIS_DIR/$file" ] || { echo "manca $EPHEMERIS_DIR/$file: test saltato"; exit $SKIPPED; }
done
rm -rf "$WORK_DIR" && mkdir -p "$WORK_DIR/obs" && cd "$WORK_DIR" || exit 1
: > obs/9091.rwo
printf '{"objects":{"observations_dir":"%s/obs"},"diffcorr":{"enabled":true,"gaia_fpr":"off"}}' \
    "$WORK_DIR" > conf.json
DATA_DIR="$SOURCE_DIR/tests/data/cli"
export ASTDYN_EOP_FILE="$SOURCE_DIR/validation/data/iers/finals2000A_2025-2027.all"
"$IOCCULTCALC" --conf conf.json --asteroid 9091 --eq1 "$SOURCE_DIR/validation/data/astdys/9091.eq1" \
    --asteroid-info "$DATA_DIR/asteroid_9091.csv" --star "$DATA_DIR/stars_9091.csv" \
    --ephemeris "$EPHEMERIS_DIR/de440s.bsp" --asteroid-ephemeris "$EPHEMERIS_DIR/sb441-n16.bsp" \
    --jd-start 2461399.4 --duration 0.2 --min-moon-dist 0 \
    --json-output "$WORK_DIR/events.json" > run.log 2>&1
code=$?
[ $code -eq $FIT_FAILED ] || { echo "codice di uscita $code, atteso $FIT_FAILED"; cat run.log; exit 1; }
grep -q '"fitted": false' events.json || { echo "orbit_used senza fitted false"; cat events.json; exit 1; }
echo "fit fallito: codice 5, previsione scritta con l'orbita data"
