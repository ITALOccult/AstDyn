#!/bin/sh
# Uno scaricamento non riuscito non esce mai con 0: 1 per --download-observations
# e --update-observatories, che non fanno altro; 6 per una previsione scritta
# senza i dati Gaia FPR che l'archivio non ha dato (fino alla 4.4.2 usciva con 0).
# Il proxy su una porta chiusa fa fallire subito ogni connessione.
# Uso: failed_downloads_exit_code.sh <ioccultcalc> <sorgente astdyn> <cartella di lavoro>
# Esce con 77 (test saltato) se mancano le effemeridi di ioccultcalc_setup.py.
IOCCULTCALC=$1; SOURCE_DIR=$2; WORK_DIR=$3
EPHEMERIS_DIR="${ASTDYN_EPHEMERIS_DIR:-$HOME/.ioccultcalc/ephemerides}"
SKIPPED=77; ERROR=1; DOWNLOAD_FAILED=6
export https_proxy=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9 no_proxy= NO_PROXY=
rm -rf "$WORK_DIR" && mkdir -p "$WORK_DIR/obs" && cd "$WORK_DIR" || exit 1

expect_exit() {
    expected=$1; shift
    "$IOCCULTCALC" "$@" > run.log 2>&1
    code=$?
    [ $code -eq "$expected" ] || { echo "$*: uscita $code, attesa $expected"; cat run.log; exit 1; }
    grep -q "\[rete\] ERRORE" run.log || { echo "$*: motivo non scritto"; cat run.log; exit 1; }
}

expect_exit $ERROR --asteroid 9091 --download-observations obs
expect_exit $ERROR --update-observatories=ObsCodes.txt

for file in de440s.bsp sb441-n16.bsp; do
    [ -f "$EPHEMERIS_DIR/$file" ] || { echo "manca $EPHEMERIS_DIR/$file: test saltato"; exit $SKIPPED; }
done
cp "$SOURCE_DIR/validation/data/astdys/420248.rwo" obs/ || exit 1
printf 'number,name,diameter,diameter_error\n420248,,2.0,0.2\n' > info.csv
printf '{"objects":{"observations_dir":"%s/obs"},"observatories":{"file":"%s/tests/data/mpc/ObsCodes.txt"},"diffcorr":{"enabled":true,"gaia_fpr_cache":"%s/fpr"}}' \
    "$WORK_DIR" "$SOURCE_DIR" "$WORK_DIR" > conf.json
DATA_DIR="$SOURCE_DIR/tests/data/cli"
export ASTDYN_EOP_FILE="$SOURCE_DIR/validation/data/iers/finals2000A_2025-2027.all"
expect_exit $DOWNLOAD_FAILED --conf conf.json --asteroid 420248 --eq1 "$SOURCE_DIR/validation/data/astdys/420248.eq1" \
    --asteroid-info info.csv --star "$DATA_DIR/stars_9091.csv" \
    --ephemeris "$EPHEMERIS_DIR/de440s.bsp" --asteroid-ephemeris "$EPHEMERIS_DIR/sb441-n16.bsp" \
    --jd-start 2461399.4 --duration 0.2 --min-moon-dist 0
grep -q "Gaia archive (FPR)" run.log || { echo "archivio Gaia non nominato"; cat run.log; exit 1; }
grep -q "orbita raffinata" run.log || { echo "il fit non e' proseguito"; cat run.log; exit 1; }
echo "scaricamenti falliti: codice 1 da soli, 6 con la previsione scritta"
