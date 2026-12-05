#!/bin/zsh
# Test A (elementi JPL contro Horizons) di Bennu e Apophis con e senza forze non gravitazionali.
# Valori da JPL SBDB (2026-12-05): Bennu #118 AMRAT = 2.635943157E-6 m^2/kg;
# Apophis #220 A1 = 4.999999873689E-13, A2 = -2.901766720242E-14 AU/d^2.
T=/Users/michelebigi/Development/ASTDYN/IOccultCalc-app/bridge/tests; BSP=$HOME/.ioccultcalc/ephemerides/de440_full.bsp
cd $T
for m in 61020 61110 61140 61170 61230 61260 61290 61380; do
  echo "bennu senza    $(./validation_propagation 101955 /private/tmp/val_multi/101955.eq1 $BSP 1 $m 2>&1 | grep '^dt')"
  echo "bennu SRP      $(IOC_SRP_AMRAT=2.635943157E-6 ./validation_propagation 101955 /private/tmp/val_multi/101955.eq1 $BSP 1 $m 2>&1 | grep '^dt')"
  echo "apophis senza  $(./validation_propagation 99942 $1 $BSP 1 $m 2>&1 | grep '^dt')"
  echo "apophis A1A2   $(IOC_YARKOVSKY_A1=4.999999873689E-13 IOC_YARKOVSKY_A2=-2.901766720242E-14 ./validation_propagation 99942 $1 $BSP 1 $m 2>&1 | grep '^dt')"
done
