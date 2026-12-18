#!/bin/bash
# Prova di AstDyn 4.3.1 (ramo claude/fix-windows-4.3.1) su Windows, shell MSYS2 UCRT64.
# Uso, da un clone del ramo claude/fix-windows-4.3.1:
#   bash checks/windows-4.3.1/verifica_431_windows.sh <cartella dei dati, es. /c/Users/<utente>/.ioccultcalc>
# La cartella dei dati deve essere %USERPROFILE%\.ioccultcalc (serve alla prova senza HOME).
# Risultato in ~/check_431/report.txt.
DATA=${1:?cartella dei dati .ioccultcalc}
EPH="$DATA/ephemerides"
HERE=$(cd "$(dirname "$0")" && pwd)
W=~/check_431; mkdir -p "$W" && cd "$W" || exit 1
exec > report.txt 2>&1
SRC=$(git -C "$HERE" rev-parse --show-toplevel)
echo "== sorgenti"; git -C "$SRC" log --oneline -1
echo "== build"
cmake -S "$SRC/astdyn" -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DASTDYN_BUILD_TESTS=ON -DASTDYN_BUILD_VALIDATION=ON > cfg.log 2>&1 \
  && cmake --build build -j8 > build.log 2>&1 || { echo "build fallita"; tail -30 build.log; exit 1; }
echo ok
echo "== dati del Mac (bias.dat Eggl 2020 e finals2000A.all)"
mkdir -p $W/data
gzip -dc "$HERE/data/bias.dat.gz" > $W/data/bias.dat
gzip -dc "$HERE/data/finals2000A.all.gz" > $W/data/finals2000A.all
(cd $W/data && sha256sum -c "$HERE/data/SHA256SUMS") || { echo "checksum diversi dal Mac"; exit 1; }
export ASTDYN_EPHEMERIS_DIR="$EPH" ASTDYN_EPHEMERIS_PATH="$EPH/de440s.bsp" ASTDYN_ASTEROID_SPK="$EPH/sb441-n16.bsp" ASTDYN_OBSCODES="$DATA/observatories/ObsCodes.txt"
echo "== ctest (-j8)"
ctest --test-dir build -j8 --output-on-failure > ctest.log 2>&1
grep -E "tests passed|tests failed" ctest.log; grep -E "\*\*\*Failed|\*\*\*Exception|Not Run|\(Failed\)" ctest.log
echo "== validazione"
VAL=$(ls build/validation/astdyn_validation.exe build/validation/astdyn_validation 2>/dev/null | head -1)
python3 "$SRC/astdyn/validation/run_validation.py" "$VAL" > val.txt 2>&1
echo "PASS $(grep -c ' PASS' val.txt) FAIL $(grep -c FAIL val.txt)"
BIN=$(ls build/tools/bin/ioccultcalc.exe build/tools/bin/ioccultcalc 2>/dev/null | head -1)
echo "== OWC 9091 e 420248 off-line con il fit, confronto con il Mac"
for a in 9091 420248; do
  O=$W/owc; mkdir -p $O
  printf '{"objects":{"observations_dir":"%s"},"observatories":{"file":"%s"},"earth_orientation":{"file":"%s"},"diffcorr":{"enabled":true,"compute_covariance":true,"gaia_fpr_cache":"%s","catalog_debiasing":"%s"}}' \
    "$(cygpath -m "$HERE/obs")" "$(cygpath -m "$DATA/observatories/ObsCodes.txt")" "$(cygpath -m "$W/data/finals2000A.all")" \
    "$(cygpath -m "$HERE/gaia_fpr")" "$(cygpath -m "$W/data/bias.dat")" > $O/conf.json
  "$BIN" --conf "$(cygpath -m $O/conf.json)" --off-line-mode --asteroid $a --eq1 "$(cygpath -m $HERE/in/$a.eq1)" \
     --asteroid-info "$(cygpath -m $HERE/in/asteroids.csv)" --star "$(cygpath -m $HERE/in/stars_$a.csv)" \
     --ephemeris "$(cygpath -m $EPH/de440s.bsp)" --asteroid-ephemeris "$(cygpath -m $EPH/sb441-n16.bsp)" \
     --jd-start 2461398.5 --duration 2 --min-moon-dist 0 \
     --xml-output "$(cygpath -m $O/$a.xml)" > $O/$a.log 2>&1; echo "$a rc=$?"
  grep '\[fit\]' $O/$a.log | tail -2
  grep '\[fit\] .*orbita raffinata' "$HERE/mac/$a.log" | sed 's/^/  Mac: /'
  diff <(grep -v -i 'generat\|<ID>' "$HERE/mac/$a.xml" | tr -d '\r') <(grep -v -i 'generat\|<ID>' $O/$a.xml | tr -d '\r') > $O/$a.diff
  echo "  righe XML diverse dal Mac: $(grep -c '^[<>]' $O/$a.diff)"
done
echo "== senza HOME: effemeride trovata in USERPROFILE ($USERPROFILE)"
unset ASTDYN_EPHEMERIS_PATH ASTDYN_EPHEMERIS_DIR
O=$W/owc
env -u HOME "$BIN" --conf "$(cygpath -m $O/conf.json)" --off-line-mode --asteroid 9091 --eq1 "$(cygpath -m $HERE/in/9091.eq1)" \
   --asteroid-info "$(cygpath -m $HERE/in/asteroids.csv)" --star "$(cygpath -m $HERE/in/stars_9091.csv)" \
   --asteroid-ephemeris "$(cygpath -m $EPH/sb441-n16.bsp)" --jd-start 2461398.5 --duration 2 --min-moon-dist 0 \
   --xml-output "$(cygpath -m $O/senza_home.xml)" > $O/senza_home.log 2>&1; echo "rc=$?"
grep -i -E 'de44[01]|bsp|effemerid|ephemeris' $O/senza_home.log | head -5
grep -c '<Event' $O/senza_home.xml 2>/dev/null | sed 's/^/eventi nel XML: /'
echo "fine $(date)"
