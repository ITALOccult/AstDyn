#!/bin/sh
# Il diametro del fotocentro di Gaia arriva al fit di --publish-orbits e della
# ricerca: da --asteroid-info, altrimenti da allnum.db; se manca, avviso e
# nessuno spostamento. (2797) Teucer con la sola astrometria Gaia FPR.
# Uso: gaia_target_diameter.sh <ioccultcalc> <sorgente astdyn> <cartella di lavoro>
# Esce con 77 (test saltato) se mancano le effemeridi di ioccultcalc_setup.py.
IOCCULTCALC=$1; SOURCE_DIR=$2; WORK_DIR=$3
EPHEMERIS_DIR="${ASTDYN_EPHEMERIS_DIR:-$HOME/.ioccultcalc/ephemerides}"
SKIPPED=77
for file in de440s.bsp sb441-n16.bsp; do
    [ -f "$EPHEMERIS_DIR/$file" ] || { echo "manca $EPHEMERIS_DIR/$file: test saltato"; exit $SKIPPED; }
done
rm -rf "$WORK_DIR" && mkdir -p "$WORK_DIR/obs" "$WORK_DIR/with/.ioccultcalc/database" "$WORK_DIR/without" && cd "$WORK_DIR" || exit 1
DATA_DIR="$SOURCE_DIR/tests/data"
export ASTDYN_EOP_FILE="$SOURCE_DIR/validation/data/iers/finals2000A_2025-2027.all"
printf "version =   2\nerrmod  = 'fcct14'\nEND_OF_HEADER\n" > obs/2797.rwo
cp "$DATA_DIR/2797_gaia_fpr.csv" obs/
printf 'number,name,diameter,diameter_error\n2797,Teucer,100.0,1.0\n' > info.csv
printf '{"objects":{"observations_dir":"%s/obs"},"diffcorr":{"enabled":true,"gaia_fpr":"companion"}}' "$WORK_DIR" > conf.json
python3 - with/.ioccultcalc/database/allnum.db <<'PY' || exit 1
import sqlite3, sys
db = sqlite3.connect(sys.argv[1])
db.execute("CREATE TABLE allnum_asteroids (number INTEGER, name TEXT, diameter_km REAL, diameter_sigma_km REAL, diameter_source TEXT)")
db.execute("INSERT INTO allnum_asteroids VALUES (2797, '(2797) Teucer', 89.43, 0.76, 'JPL')")
db.commit()
PY
# run <home> <cartella di uscita> [opzioni]
run() {
    home=$1; out=$2; shift 2
    HOME="$WORK_DIR/$home" "$IOCCULTCALC" --conf conf.json --off-line-mode --asteroid 2797 \
        --eq1 "$DATA_DIR/cli/2797.eq1" --ephemeris "$EPHEMERIS_DIR/de440s.bsp" \
        --asteroid-ephemeris "$EPHEMERIS_DIR/sb441-n16.bsp" "$@" > "$out.log" 2>&1 \
        || { echo "$out: ioccultcalc fallito"; cat "$out.log"; exit 1; }
}
expect() { grep -q "$2" "$1" || { echo "$1 senza: $2"; cat "$1"; exit 1; }; }
elements() { grep EQU "$1/2797.eq1"; }

run with catalogue --publish-orbits catalogue
expect catalogue/2797.eq1 'Gaia photocentre for 89.4 km'
run without missing --publish-orbits missing
expect missing/2797.eq1 'Gaia photocentre no (diameter not measured)'
expect missing.log 'ATTENZIONE: nessun diametro misurato'
[ "$(elements catalogue)" != "$(elements missing)" ] || { echo "il diametro del catalogo non agisce"; exit 1; }
run with search_given --asteroid-info info.csv --star "$DATA_DIR/cli/star_2797.csv" \
    --jd-start 2461061.705887 --duration 0.08 --min-moon-dist 0 --json-output search_given.json
expect search_given.json '"gaia_photocentre_diameter_km": 100.0'
echo "diametro del fotocentro: catalogo, --asteroid-info, mancante"
