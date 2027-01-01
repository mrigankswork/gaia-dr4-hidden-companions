#!/bin/sh
# crv_run.sh TAG key=value ...   the seven useful pieces of spectrum, 6 at a time
T=$1; shift; printf '%s\n' "3 1" "3 3" "4 3" "3 2" "2 1" "5 2" "5 3" | xargs -P 6 -I{} sh -c "../../.venv-astro/bin/python nirps/crv.py {} tag=$T $* > nirps/out/crv/log_${T}_\$(echo {} | tr ' ' '_').txt 2>&1"
