#!/bin/sh
# 5b (PR #706) small-case checks. Usage: PY=python3 sh run_all.sh   (about 2 minutes with 4 cores)
PY=${PY:-python3}; cd "$(dirname "$0")"; mkdir -p results
QV_SELFTEST=1 QV_VMAX=8 QV_N=42 $PY -I prog_a.py > results/a_main.txt 2>&1 &
QV_VMAX=8 QV_N=42 $PY -I prog_b.py > results/b_main.txt 2>&1 &
QV_VMAX=2 QV_N=3 QV_R=40 $PY -I prog_a.py > results/a_random.txt 2>&1 &
for p in a b; do
  QV_VMAX=7 QV_N=10 QV_COEF=14 $PY -I prog_$p.py > results/${p}_red_coef14.txt 2>&1
  QV_VMAX=7 QV_N=10 QV_CT=0 $PY -I prog_$p.py > results/${p}_red_noc.txt 2>&1
  QV_VMAX=7 QV_N=10 QV_NOF7=1 $PY -I prog_$p.py > results/${p}_red_nof7.txt 2>&1
done
wait
grep -v "RESULT\|SELF" results/a_main.txt | sed 's/ example=.*//' > results/a_cmp.txt
grep -v "RESULT" results/b_main.txt > results/b_cmp.txt
if cmp -s results/a_cmp.txt results/b_cmp.txt; then echo "A and B main outputs IDENTICAL"; else echo "A and B DIFFER"; fi
echo "main violation lines: $(cat results/a_main.txt results/b_main.txt results/a_random.txt | grep -c VIOLATION) (expect 0)"
for f in results/*_red_*.txt; do echo "$f: $(grep -c VIOLATION $f) violation lines (expect > 0)"; done
