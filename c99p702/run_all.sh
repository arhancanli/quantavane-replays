#!/bin/sh
# Usage: PY=python3 sh run_all.sh CLONE_DIR   (CLONE_DIR from fetch.sh)
PY=${PY:-python3}; cd "$(dirname "$0")"; mkdir -p results; C=$1
$PY -I prog_a.py "$C" > results/a_main.txt 2>&1; $PY -I prog_b.py "$C" > results/b_main.txt 2>&1
QV_NUM=1785064250 $PY -I prog_a.py > results/a_red_num.txt 2>&1; QV_NUM=1785064250 $PY -I prog_b.py > results/b_red_num.txt 2>&1
QV_LO=35141310 $PY -I prog_a.py > results/a_red_decimal.txt 2>&1
tail -n 2 results/a_main.txt results/b_main.txt; grep -H RESULT results/*_red_*.txt
