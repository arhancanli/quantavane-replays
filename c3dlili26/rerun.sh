#!/bin/zsh
# Re-run: both programs on the paper's construction, then 5 red controls in each (every red must print RESULT ... FAIL).
# PY = any Python 3.10+ with numpy and mpmath (we used ~/quantavane-engine/.venv/bin/python). ~30 s in total.
PY=${PY:-python3}
cd "${0:A:h}"
$PY -I progA.py > progA.log 2>&1; tail -1 progA.log
$PY -I progB.py > progB.log 2>&1; tail -1 progB.log
: > reds.log
for r in W rec H d21 target; do
  for p in progA progB; do
    $PY -I $p.py --red $r > red_${p}_$r.log 2>&1
    echo "$p red=$r: $(grep -m1 '^FAIL' red_${p}_$r.log | cut -c1-110) | $(tail -1 red_${p}_$r.log)" >> reds.log
  done
done
cat reds.log
