#!/bin/sh
# Replay of teorth/optimizationproblems #518 (10c, ternary n=13 [Leo2026]). Needs python3 + numpy (B only). < 10 s.
PY=${PY:-python3}
$PY -I progA.py > a_main.txt 2>&1; echo "main A: $(tail -1 a_main.txt)"
$PY -I progB.py > b_main.txt 2>&1; echo "main B: $(tail -1 b_main.txt)"
for red in count V triple budget thresh; do
  QV_RED=$red $PY -I progA.py > a_red_$red.txt 2>&1; QV_RED=$red $PY -I progB.py > b_red_$red.txt 2>&1
  echo "red $red: $(tail -1 a_red_$red.txt) | $(tail -1 b_red_$red.txt) | A fails: $(grep -c ^FAIL a_red_$red.txt), B fails: $(grep -c ^FAIL b_red_$red.txt)"
done
