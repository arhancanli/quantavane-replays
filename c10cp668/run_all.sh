#!/bin/sh
# Replay of teorth/optimizationproblems PR #668 (10c, C_10c <= 1423/500). Needs python3 with numpy (B only).
# Usage: PY=python3 sh run_all.sh      (A: ~15-25 min on 8 cores; B: ~10-20 min single core)
PY=${PY:-python3}
mkdir -p results
$PY -I prog_a.py --selftest            > results/a_selftest.txt 2>&1; tail -1 results/a_selftest.txt
$PY -I prog_b.py --selftest            > results/b_selftest.txt 2>&1; tail -1 results/b_selftest.txt
$PY -I prog_a.py --workers ${WORKERS:-8} > results/a_main.txt 2>&1;  tail -1 results/a_main.txt
$PY -I prog_b.py                       > results/b_main.txt 2>&1;   tail -1 results/b_main.txt
for red in target gamma c3 d1; do
  extra=""; case $red in target|gamma) extra="--theorems-only";; esac
  QV_RED=$red $PY -I prog_a.py --workers ${WORKERS:-8} $extra > results/a_red_$red.txt 2>&1; echo "A red $red rc=$? $(tail -1 results/a_red_$red.txt | cut -c1-80)"
  QV_RED=$red $PY -I prog_b.py $extra > results/b_red_$red.txt 2>&1; echo "B red $red rc=$? $(tail -1 results/b_red_$red.txt | cut -c1-80)"
done
