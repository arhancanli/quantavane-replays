#!/bin/zsh
# Re-run the 1b (#722) leaf replay. Data: math-optimization-problems/c1b-erdos-minimum-overlap-constant @ e9c87134 (read as text, never built or run).
# Program A (exact Sylvester/Bareiss) takes ~1 min for leaves 5-10, ~6-8 min for leaf 4 and ~20-30 min for leaf 3; program B ~35 s for all.
set -e; D=${1:-/tmp/c1b}; H=${0:A:h}; PY=${PY:-python3}
[[ -d $D ]] || { mkdir -p $D; cd $D; git init -q; git fetch -q --depth 1 https://github.com/math-optimization-problems/c1b-erdos-minimum-overlap-constant e9c87134ed396c7d0731979e90988e7e5eb2e4f6; git checkout -q FETCH_HEAD; }
cd $H; $PY -I parse1b.py $D/lower-bound-lean | tail -1
$PY -I progB_congr.py | tail -1
for m in red1 red2; do $PY -I progA_exact.py $m 10,9 | tail -1; $PY -I progB_congr.py $m 10,9 | tail -1; done
$PY -I progA_exact.py 10,9,8,7,6,5,4,3 | tail -2
