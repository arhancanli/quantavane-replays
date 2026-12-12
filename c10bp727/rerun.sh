#!/bin/zsh
# Re-run the 10b (#727) partial replay. Data: math-optimization-problems/c10b-complex-grothendieck-constant @ 1c776e9e (read as text, never built or run).
set -e; D=${1:-/tmp/c10b}; H=${0:A:h}
[[ -d $D ]] || { mkdir -p $D; cd $D; git init -q; git fetch -q --depth 1 https://github.com/math-optimization-problems/c10b-complex-grothendieck-constant 1c776e9e5eb56bd1de9397c9f61d77e85250613d; git checkout -q FETCH_HEAD; }
cd $H; python3 -I parse_tables.py $D/upper-bound-lean; python3 -I progA_fraction.py | tail -1; python3 -I progB_branches.py $D/upper-bound-lean | tail -1
