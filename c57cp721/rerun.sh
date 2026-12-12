#!/bin/zsh
# Re-run the 57c #721 replay: fetch the data commit (read as text, never built), parse, run both programs and both reds.
set -e
H=${0:A:h}; D=${TMPDIR:-/tmp}/c57c-93d1d112; P=${PY:-python3}
[[ -d $D ]] || { mkdir -p $D; cd $D; git init -q; git fetch -q --depth 1 https://github.com/math-optimization-problems/c57c-univalent-bloch-constant 93d1d1120c3667b60e19864cb1bf30156971f379; git checkout -q FETCH_HEAD; }
cd $H
$P -I parse57c.py $D/lower-bound-lean/UnivalentBloch $D/cert57c.json
$P -I progA_replay.py $D/cert57c.json | tail -2
$P -I progB_own.py $D/cert57c.json | tail -2
for r in drop1 badz; do $P -I progA_replay.py $D/cert57c.json $r | tail -1; $P -I progB_own.py $D/cert57c.json $r | tail -1; done
