#!/bin/zsh
S=$1; cd $S/sel; BSP=$HOME/.ioccultcalc/ephemerides/de440_full.bsp; MJDS=(61020 61110 61140 61170 61230 61260 61290 61380)
mkdir -p out
for mode in nospk 16 50 100 373; do
  for n in 9091 1 2 433 101955 420248; do
    f=out/${mode}_${n}.txt; : > $f
    for m in $MJDS; do
      for try in 1 2 3; do
        if [ $mode = nospk ]; then o=$( { /usr/bin/time -p env HOME=$S/nohome ./vprop_sel $n /private/tmp/val_multi/$n.eq1 $BSP 1 $m ; } 2>&1 | grep -E '^dt|^user' | tr '\n' ' ');
        else o=$( { /usr/bin/time -p env AST_COUNT=$mode ./vprop_sel $n /private/tmp/val_multi/$n.eq1 $BSP 1 $m ; } 2>&1 | grep -E '^dt|^user' | tr '\n' ' '); fi
        echo "$o" | grep -q '^dt' && break; sleep 3
      done
      echo "$o" >> $f
    done
  done
done
echo DONE
