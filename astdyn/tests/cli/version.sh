#!/bin/sh
# ioccultcalc --version scrive la versione del progetto ed esce con 0.
# Uso: version.sh <ioccultcalc> <versione attesa>
answer=$("$1" --version) || { echo "uscita diversa da 0"; exit 1; }
[ "$answer" = "ioccultcalc $2 (AstDyn)" ] || { echo "'$answer', attesa la $2"; exit 1; }
