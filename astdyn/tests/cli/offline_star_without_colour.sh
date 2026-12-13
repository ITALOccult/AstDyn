#!/bin/sh
# Off-line, una stella della lista --star senza BP/RP: V = G con un avviso,
# e il calcolo prosegue (scelta di Michele: niente uscita con errore).
# Stesso evento reale di (9091) di json_output_alone.sh, con BP e RP tolti.
# Uso: offline_star_without_colour.sh <ioccultcalc> <sorgente astdyn> <cartella di lavoro>
IOCCULTCALC=$1; SOURCE_DIR=$2; WORK_DIR=$3
EPHEMERIS_DIR="${ASTDYN_EPHEMERIS_DIR:-$HOME/.ioccultcalc/ephemerides}"
SKIPPED=77
for file in de440s.bsp sb441-n16.bsp; do
    [ -f "$EPHEMERIS_DIR/$file" ] || { echo "manca $EPHEMERIS_DIR/$file: test saltato"; exit $SKIPPED; }
done
rm -rf "$WORK_DIR" && mkdir -p "$WORK_DIR" && cd "$WORK_DIR" || exit 1
DATA_DIR="$SOURCE_DIR/tests/data/cli"
export ASTDYN_EOP_FILE="$SOURCE_DIR/validation/data/iers/finals2000A_2025-2027.all"
"$IOCCULTCALC" --off-line-mode --asteroid 9091 --eq1 "$SOURCE_DIR/validation/data/astdys/9091.eq1" \
    --asteroid-info "$DATA_DIR/asteroid_9091.csv" --star "$DATA_DIR/stars_9091_senza_colore.csv" \
    --ephemeris "$EPHEMERIS_DIR/de440s.bsp" --asteroid-ephemeris "$EPHEMERIS_DIR/sb441-n16.bsp" \
    --jd-start 2461399.4 --duration 0.2 --min-moon-dist 0 \
    --json-output "$WORK_DIR/events.json" > run.log 2>&1 || { cat run.log; exit 1; }
grep -q "senza BP/RP locali, V = G" run.log || { echo "manca l'avviso V = G"; cat run.log; exit 1; }
# La V della stella deve essere la sua G (10.007439...), non una V da colori.
grep -q '"mag_v": 10.00743' events.json || { echo "V della stella diversa da G"; cat events.json; exit 1; }
echo "avviso V = G presente, V della stella = G"
