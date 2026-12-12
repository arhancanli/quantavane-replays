#!/bin/sh
# Usage: PY=python3 sh run_all.sh   (needs numpy + scipy for prog_b only; prog_a is pure-Python Fractions; ~5 min for general on one core)
PY=${PY:-python3}; here=$(cd "$(dirname "$0")" && pwd); cd "$here"; mkdir -p results
$PY -I prog_a.py selftest > results/a_selftest.txt 2>&1; $PY -I prog_b.py selftest > results/b_selftest.txt 2>&1
for m in general iso trifree; do $PY -I prog_a.py $m --json results/a_$m.json > results/a_$m.txt 2>&1; $PY -I prog_b.py $m --json results/b_$m.json > results/b_$m.txt 2>&1; done
$PY -I prog_b.py general --a results/a_general.json > results/b_general_cross.txt 2>&1
# red controls (each must print RESULT FAIL): alpha raised to 0.6216; the sqrt(z) cusp (YX) term removed
$PY -I prog_a.py general 15540 25000 > results/a_red_alpha.txt 2>&1; $PY -I prog_b.py general 15540 25000 > results/b_red_alpha.txt 2>&1
$PY -I prog_a.py general --nocusp > results/a_red_nocusp.txt 2>&1
grep -H 'RESULT\|SELFTEST\|cross-check' results/*.txt
