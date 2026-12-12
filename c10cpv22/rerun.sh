#!/bin/zsh
# Re-run both programs and the 10 red controls. Needs Python 3.12 with mpmath 1.3+/numpy (progB); progA is standard library only.
P=${PY:-python3}
cd "${0:A:h}"
$P -I progA.py > progA.log 2>&1; echo "progA exit=$? $(grep RESULT progA.log)"
$P -I progB.py > progB.log 2>&1; echo "progB exit=$? $(grep RESULT progB.log)"
: > reds.log
for r in v1 v2 q gamma sum; do for g in A B; do
  $P -I prog$g.py $r > red_prog${g}_$r.log 2>&1; echo "prog$g red=$r exit=$? $(grep RESULT red_prog${g}_$r.log)" >> reds.log
done; done
echo "reds refused: $(grep -c 'exit=1 .*REFUSED' reds.log)/10"
