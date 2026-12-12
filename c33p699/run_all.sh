#!/bin/sh
# Usage: PY=python3 sh run_all.sh
PY=${PY:-python3}; cd "$(dirname "$0")"; mkdir -p results
$PY -I prog_a.py > results/a_main.txt 2>&1; $PY -I prog_b.py > results/b_main.txt 2>&1
QV_T4=66494 $PY -I prog_a.py > results/a_red_t4.txt 2>&1; QV_T4=66494 $PY -I prog_b.py > results/b_red_t4.txt 2>&1
QV_N42=26 $PY -I prog_a.py > results/a_red_hist.txt 2>&1; QV_N42=26 $PY -I prog_b.py > results/b_red_hist.txt 2>&1
grep -H RESULT results/*.txt
