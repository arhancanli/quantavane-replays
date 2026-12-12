#!/bin/zsh
# Re-run the 97a #728 replay: fetch the data commit (read as text, never built), parse, run program B and its three reds.
# Needs python-flint >= 0.9 (arb ball arithmetic) for program B; program A needs only Python 3.
set -e
H=${0:A:h}; D=${TMPDIR:-/tmp}/c97a-2ed0b84a; P=${PY:-python3}
[[ -d $D ]] || { mkdir -p $D; cd $D; git init -q; git fetch -q --depth 1 https://github.com/math-optimization-problems/c97a-reciprocal-fourier-extremal-constant HEAD; git checkout -q FETCH_HEAD; }
cd $D; [[ $(git rev-parse HEAD) == 2ed0b84a275b02a02ca8ce01d40880cef02c4de9 ]] || echo "WARNING: repo HEAD moved past 2ed0b84a"
cd $H
$P -I parse97a.py $D/lower-bound-lean/C97a/CertData.lean $D/cert97a.json
$P -I progB_taylor.py $D/cert97a.json none 64 | tail -3
for r in lowB bump_a drop_a; do $P -I progB_taylor.py $D/cert97a.json $r 64 | tail -1; done
# Program A: transcription of the authors' checkers (Lo cells [0,10], Hi cells [10,64], tail x >= 64) over their tables.
R=$D/lower-bound-lean/C97a
for r in none lowB drop_a bump_mid; do $P -I progA_lo.py $R $r 0-79 | tail -1; done
for r in none lowB bump_mid; do $P -I progA_hi.py $R $r | tail -1; done
for r in none bump_a bump_p; do $P -I progA_tail.py $R $r | tail -1; done
