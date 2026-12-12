#!/bin/zsh
# Re-run the 42a (#726) replay. Data: math-optimization-problems/c42a-turan-power-sum-constant @ 21d313d1 (read as text, never built or run).
set -e; D=${1:-/tmp/c42a}; H=${0:A:h}; PY=${PY:-python3}
[[ -d $D ]] || { mkdir -p $D; cd $D; git init -q; git fetch -q --depth 1 https://github.com/math-optimization-problems/c42a-turan-power-sum-constant 21d313d17a97c58797fa1ebd47192a35918de7c0; git checkout -q FETCH_HEAD; }
cd $H; $PY -I parse42a.py $D/lower-bound-lean
$PY -I progA_replay.py | tail -1; $PY -I progB_binary.py | tail -1
for m in red1 red2; do $PY -I progA_replay.py $m | tail -1; $PY -I progB_binary.py $m | tail -1; done
