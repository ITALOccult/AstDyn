#!/bin/sh
# --off-line-mode vieta gli scaricamenti dall'MPC: codice di uscita 3 e nessun
# file scritto. Non usa la rete.
# Uso: offline_mpc_downloads.sh <ioccultcalc> <cartella di lavoro>
IOCCULTCALC=$1; WORK_DIR=$2
OFFLINE_EXIT=3
rm -rf "$WORK_DIR" && mkdir -p "$WORK_DIR" && cd "$WORK_DIR" || exit 1

expect_offline_error() {
    "$IOCCULTCALC" --off-line-mode "$@" > run.log 2>&1
    code=$?
    [ "$code" -eq "$OFFLINE_EXIT" ] || { echo "$*: uscita $code invece di $OFFLINE_EXIT"; cat run.log; exit 1; }
}

expect_offline_error --asteroid 9091 --download-observations obs
expect_offline_error --update-observatories=ObsCodes.txt
[ ! -e obs ] && [ ! -e ObsCodes.txt ] || { echo "scritti dei file off-line"; ls -R; exit 1; }

# --observations-since da sola non scarica nulla: e' un errore, non una ricerca.
if "$IOCCULTCALC" --off-line-mode --observations-since 2026-01-21 > run.log 2>&1; then
    echo "--observations-since senza --download-observations accettata"; exit 1
fi
grep -q "needs --download-observations" run.log || { cat run.log; exit 1; }
echo "off-line: uscita 3 e nessun file"
