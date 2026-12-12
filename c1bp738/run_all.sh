#!/bin/sh
# Usage: PY=python3 sh run_all.sh [CERTS_ROOT]   (run fetch.sh first; needs numpy for prog_a; ~1 min)
# prog_a.py and prog_b.py are byte-identical to ../c1bp709 (written for PR #709); convert.py only turns the decimal strings into ints.
PY=${PY:-python3}; here=$(cd "$(dirname "$0")" && pwd); root=${1:-$here/certs}; cd "$here"; mkdir -p results
J=$root/pr738/norm.json; W=$root/pr738/reds
NUM=6612304694845865496055638015838875; DEN=17361742620725829882898847100829696; DEC=0.380854896843841683
(cd "$root" && shasum -a 256 -c "$here/SHA256SUMS") > results/sha.txt 2>&1
$PY -I convert.py "$root/pr738/construction.json" "$J" > results/convert.txt 2>&1
$PY -I prog_a.py --selftest > results/a_selftest.txt 2>&1; $PY -I prog_b.py --selftest > results/b_selftest.txt 2>&1
$PY -I prog_a.py "$J" $NUM $DEN $DEC > results/a_main.txt 2>&1; $PY -I prog_b.py "$J" $NUM $DEN $DEC > results/b_main.txt 2>&1
$PY -I make_reds.py "$J" "$W" > results/reds_made.txt 2>&1
for r in mass swap range; do
  $PY -I prog_a.py "$W/red_$r.json" $NUM $DEN $DEC > results/a_red_$r.txt 2>&1; $PY -I prog_b.py "$W/red_$r.json" $NUM $DEN $DEC > results/b_red_$r.txt 2>&1
done
NUM1=$(echo "$NUM" | sed 's/5$/4/')
$PY -I prog_a.py "$J" $NUM1 $DEN $DEC > results/a_red_num.txt 2>&1; $PY -I prog_b.py "$J" $NUM1 $DEN $DEC > results/b_red_num.txt 2>&1
$PY -I prog_a.py "$J" $NUM $DEN 0.380854896843841682 > results/a_red_dec.txt 2>&1; $PY -I prog_b.py "$J" $NUM $DEN 0.380854896843841682 > results/b_red_dec.txt 2>&1
grep -H 'RESULT\|OK\|FAIL\|converted\|reds written' results/*.txt
