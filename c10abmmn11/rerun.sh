#!/bin/zsh
# Re-run: both programs, then 3 red controls in each (every red must print RESULT ... FAIL). About 3-4 minutes.
# PY = a Python 3.10+ with sympy, numpy, mpmath (we used sympy 1.14.0, numpy 2.5.3, mpmath from the same venv).
PY=${PY:-python3}
cd "${0:A:h}"
$PY -I progA.py > progA.log 2>&1; tail -1 progA.log
$PY -I progB.py > progB.log 2>&1; tail -1 progB.log
: > reds.log
for r in h3 coef sign; do
  for p in progA progB; do
    $PY -I $p.py --red $r > red_${p}_$r.log 2>&1
    echo "$p red=$r: $(grep -m1 '^FAIL' red_${p}_$r.log | cut -c1-120) | $(tail -1 red_${p}_$r.log)" >> reds.log
  done
done
cat reds.log
