#!/bin/sh
# Re-run: sh fetch.sh && PY=python3 sh run_all.sh   (pure Python 3, no packages; a few seconds)
PY=${PY:-python3}; mkdir -p results
cmp -s certs/h9_json.txt certs/h9_lean.txt && echo "tables: H9_witness.json F == C37aMasterH9.lean h9Mask" || echo "tables DIFFER"
$PY -I prog_a.py certs/h9_json.txt > results/prog_a.log 2>&1; echo "prog_a exit $? $(tail -1 results/prog_a.log)"
$PY -I prog_b.py certs/h9_lean.txt certs/h9_terms_lean.txt > results/prog_b.log 2>&1; echo "prog_b exit $? $(tail -1 results/prog_b.log)"
$PY -I make_reds.py
red() { # name, A args, B args
  n=$1; shift
  $PY -I prog_a.py $1 $2 $3 > results/red_${n}_a.log 2>&1; ea=$?
  $PY -I prog_b.py $4 certs/h9_terms_lean.txt $2 $3 > results/red_${n}_b.log 2>&1; eb=$?
  echo "red $n: A exit $ea, B exit $eb $( [ $ea = 1 ] && [ $eb = 1 ] && echo REFUSED-by-both || echo NOT-REFUSED )"
}
red flip511 certs/red_flip511.txt "" "" certs/red_flip511.txt
red flipunit certs/red_flip1.txt "" "" certs/red_flip1.txt
red claim61 certs/h9_json.txt --claims 13:61 certs/h9_lean.txt
red perm04 certs/h9_json.txt --perm 0,4 certs/h9_lean.txt
red fliph63 certs/h9_json.txt --flip-h 63 certs/h9_lean.txt
red fliph7 certs/h9_json.txt --flip-h 7 certs/h9_lean.txt
