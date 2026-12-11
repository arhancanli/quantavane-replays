#!/bin/sh
# Replay the 54-point 49a family of PR #680 (Roehrig's 459 products minus 31 plus 30) with two separately written exact
# programs (A: Python, IE completions z & (x|y) == x & y and bit-plane products; B: JavaScript, brute force over every
# block pair and triple, typed-array loops, BigInt counts): Sperner, no 3-sunflower over every multiset of three
# products, the four port counts; then the growth rate by exact rationals and by an integer square-root bracket
# (rate_check.py); then red controls (a repeated product, a pendant member containing another, an empty left box)
# that both programs must refuse. verify.cjs of the source was neither read nor run.
# Usage: ./run_all.sh [CERTS_ROOT]   (default: ./certs)
# Python 3.9+ with numpy, node 18+; a few minutes, under 1 GB.
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
out="$here/results/c49p680.txt"
mkdir -p "$here/results"
B="$root/pr680/base-c49.json"; Dl="$root/pr680/delta.json"
PY=${PY:-python3}
{
  echo "== PR #680 (49a): Roehrig c49.json @ 812a0aa plus Sparks delta.json @ 299d5c0, program A then program B"
  $PY -I "$here/family_a.py" "$B" "$Dl" 2>&1 | tail -2
  node "$here/family_b.mjs" "$B" "$Dl" 2>&1 | tail -2
  echo "== growth rate (exact rationals; integer isqrt bracket)"
  $PY -I "$here/rate_check.py" 2>&1 | tail -1
  for c in dup pendant core; do
    echo "== red control $c"
    $PY -I "$here/family_a.py" "$B" "$Dl" --control $c 2>&1 | grep "RESULT"
    node "$here/family_b.mjs" "$B" "$Dl" $c 2>&1 | grep "RESULT"
  done
} > "$out" 2>&1
pass=$(grep -c "^RESULT [AB]: .* violations=0 .* PASS" "$out"); ref=$(grep -c "RESULT [AB] control .* REFUSED" "$out")
rate=$(grep -c "RESULT rate_check.*beats_prev_1.567868436047630=True" "$out"); bad=$(grep -c -i "traceback\|error" "$out")
if [ "$pass" = 2 ] && [ "$ref" = 6 ] && [ "$rate" = 1 ] && [ "$bad" = 0 ]; then
  echo "RESULT: ALL CHECKS PASS (both programs: 458 products, every pair and multiset of three products, no containment, no shared member, no 3-sunflower, counts (4397947596, 7212127346, 7211954490, 11504691990) as stated; rate above 1.5678684781350837082; three red controls refused by both)" >> "$out"; tail -1 "$out"; exit 0
else
  echo "RESULT: FAILED (pass=$pass refused=$ref rate=$rate errors=$bad)" >> "$out"; tail -1 "$out"; exit 1
fi
