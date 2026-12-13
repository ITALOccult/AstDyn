#!/bin/sh
# --json-output senza --xml-output deve scrivere il JSON dell'evento (prima non
# scriveva nulla). Evento reale di (9091) del 2026-12-24 con il file .eq1 AstDyS
# e la stella Gaia DR3 3363101199707149440.
# Uso: json_output_alone.sh <ioccultcalc> <sorgente astdyn> <cartella di lavoro>
# Esce con 77 (test saltato) se mancano le effemeridi di ioccultcalc_setup.py.
IOCCULTCALC=$1; SOURCE_DIR=$2; WORK_DIR=$3
EPHEMERIS_DIR="${ASTDYN_EPHEMERIS_DIR:-$HOME/.ioccultcalc/ephemerides}"
SKIPPED=77
for file in de440s.bsp sb441-n16.bsp; do
    [ -f "$EPHEMERIS_DIR/$file" ] || { echo "manca $EPHEMERIS_DIR/$file: test saltato"; exit $SKIPPED; }
done
rm -rf "$WORK_DIR" && mkdir -p "$WORK_DIR" && cd "$WORK_DIR" || exit 1
DATA_DIR="$SOURCE_DIR/tests/data/cli"
export ASTDYN_EOP_FILE="$SOURCE_DIR/validation/data/iers/finals2000A_2025-2027.all"
# La finestra (JD 2461399.4-2461399.6) contiene il solo evento, alle 00:10 TDB circa.
"$IOCCULTCALC" --off-line-mode --asteroid 9091 --eq1 "$SOURCE_DIR/validation/data/astdys/9091.eq1" \
    --asteroid-info "$DATA_DIR/asteroid_9091.csv" --star "$DATA_DIR/stars_9091.csv" \
    --ephemeris "$EPHEMERIS_DIR/de440s.bsp" --asteroid-ephemeris "$EPHEMERIS_DIR/sb441-n16.bsp" \
    --jd-start 2461399.4 --duration 0.2 --min-moon-dist 0 \
    --json-output "$WORK_DIR/events.json" > run.log 2>&1 || { cat run.log; exit 1; }
[ -s events.json ] || { echo "events.json non scritto"; cat run.log; exit 1; }
grep -q '"mag_drop_v"' events.json || { echo "events.json senza l'evento"; cat events.json; exit 1; }
[ -z "$(ls ./*.xml 2>/dev/null)" ] || { echo "scritto un XML non richiesto"; exit 1; }
echo "events.json scritto con l'evento, nessun XML"
