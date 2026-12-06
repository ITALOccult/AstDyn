#!/bin/zsh
S=$1; T=/Users/michelebigi/Development/ASTDYN/IOccultCalc-app/bridge/tests; BSP=$HOME/.ioccultcalc/ephemerides/de440_full.bsp
cd $T
for n in 9091 1 2 433 101955 420248; do
  : > $S/run11/${n}_prop.txt; : > $S/run11/${n}_pos.txt
  for m in 61020 61110 61140 61170 61230 61260 61290 61380; do
    for try in 1 2 3; do out=$(./validation_propagation $n /private/tmp/val_multi/$n.eq1 $BSP 1 $m 2>&1 | grep '^dt'); [ -n "$out" ] && break; sleep 3; done
    echo "${out:-FAIL $m}" >> $S/run11/${n}_prop.txt
  done
  for m in 61020 61110 61140 61170 61200 61230 61260 61290 61380; do
    for try in 1 2 3; do out=$(./validation_positions $n /private/tmp/val_multi/$n.eq1 $BSP $m 2>&1 | grep -E '^(MJD|motore|orbita)'); [ $(echo "$out" | grep -c .) -eq 3 ] && break; sleep 3; done
    echo "$out" >> $S/run11/${n}_pos.txt
  done
done
: > $S/run11/9091_gauss.txt
for m in 61020 61110 61140 61170 61230 61260 61290 61380; do
  for try in 1 2 3; do out=$(./validation_propagation 9091 /private/tmp/val_multi/9091.eq1 $BSP 4 $m 2>&1 | grep '^dt'); [ -n "$out" ] && break; sleep 3; done
  echo "${out:-FAIL $m}" >> $S/run11/9091_gauss.txt
done
cd $S/final11
./forcefield 9091 /private/tmp/val_multi/9091.eq1 $BSP 61379 61380 61381 61382 61383 2>/dev/null | grep MJD > $S/run11/forcefield.txt
: > $S/run11/three.txt
for n in 9091 1 2 433 101955 420248; do
  for t in 61020.00080073 61110.00080076 61140.00080076 61170.00080076 61200.00080075 61230.00080074 61260.00080073 61290.00080072 61380.00080073; do
    for r in 1 2 3; do o=$(./three_way $n /private/tmp/val_multi/$n.eq1 $BSP $t 2>/dev/null); [ -n "$o" ] && break; sleep 2; done
    echo "${o:-$n $t FAIL}" >> $S/run11/three.txt
  done
done
echo DONE
cd $S/final11
./event_jpl 9091 /private/tmp/val_multi/9091.eq1 $BSP ~/.catalog/crossreference/gaia_dr3_occult_pro.db 3363101199707149440 61398.95 61399.05 2>/dev/null | grep t_ca > $S/run11/event_9091.txt
./event_jpl 420248 /private/tmp/val_multi/420248.eq1 $BSP ~/.catalog/crossreference/gaia_dr3_occult_pro.db 3381329040909932032 61398.95 61399.05 2>/dev/null | grep t_ca > $S/run11/event_420248.txt
echo EVENTS DONE
cd $S/final11
for n in 9091 420248; do
  star=$([ $n = 9091 ] && echo 3363101199707149440 || echo 3381329040909932032)
  ./event_path $n /private/tmp/val_multi/$n.eq1 $BSP ~/.catalog/crossreference/gaia_dr3_occult_pro.db $star 61398.95 61399.05 2>/dev/null | grep -E '^(evento|punto)' > $S/run11/path_$n.txt
done
echo PATHS DONE
