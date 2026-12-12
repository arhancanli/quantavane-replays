#!/bin/sh
# Usage: PY=python3 sh run_all.sh [CERTS_ROOT]   (run fetch.sh first; needs numpy for prog_a; ~1 min)
PY=${PY:-python3}; here=$(cd "$(dirname "$0")" && pwd); root=${1:-$here/certs}; cd "$here"; mkdir -p results
J=$root/pr709/construction.json; W=$root/pr709/reds
NUM=3549954051966237470849502470419086492884483; DEN=9321014594698346391188757246770994848202752; DEC=0.380854896846250859
(cd "$root" && shasum -a 256 -c "$here/SHA256SUMS") > results/sha.txt 2>&1
$PY -I prog_a.py --selftest > results/a_selftest.txt 2>&1; $PY -I prog_b.py --selftest > results/b_selftest.txt 2>&1
$PY -I prog_a.py "$J" $NUM $DEN $DEC > results/a_main.txt 2>&1; $PY -I prog_b.py "$J" $NUM $DEN $DEC > results/b_main.txt 2>&1
$PY -I make_reds.py "$J" "$W"
for r in mass swap range; do
  $PY -I prog_a.py "$W/red_$r.json" $NUM $DEN $DEC > results/a_red_$r.txt 2>&1; $PY -I prog_b.py "$W/red_$r.json" $NUM $DEN $DEC > results/b_red_$r.txt 2>&1
done
NUM1=$(echo "$NUM" | sed 's/3$/2/')
$PY -I prog_a.py "$J" $NUM1 $DEN $DEC > results/a_red_num.txt 2>&1; $PY -I prog_b.py "$J" $NUM1 $DEN $DEC > results/b_red_num.txt 2>&1
$PY -I prog_a.py "$J" $NUM $DEN 0.380854896846250858 > results/a_red_dec.txt 2>&1; $PY -I prog_b.py "$J" $NUM $DEN 0.380854896846250858 > results/b_red_dec.txt 2>&1
grep -H 'RESULT\|OK\|FAIL' results/*.txt
