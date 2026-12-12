#!/bin/sh
# Replay the 1a step function of PR #692 with two separately written exact programs (A: numpy number-theoretic
# transform modulo four primes below 2^32 with Garner reconstruction, every shortlisted knot then summed exactly in Python
# integers; B: a base-10 Kronecker squaring in the decimal module, block by block, no primes, no floats in the decision), then red
# controls that both must refuse. No program of the source repository was read or run (only SPEC.md and the witness).
# Usage: ./run_all.sh [CERTS_ROOT]   (default: ./certs)
# Python 3.9+ with numpy; programs run one after the other; about 10 (1a) or 20 (1d) minutes in all, under 3.5 GB of memory.
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
out="$here/results/c1a692.txt"
tmp=$(mktemp -d)
mkdir -p "$here/results"
F="$root/pr692/witness_c1a_N8388608.i64le.gz"
PY=${PY:-python3}
pair() { name=$1; shift
  $PY -I "$here/c1a692_a.py" 1a "$F" "$@" > "$tmp/$name.a" 2>&1
  $PY -I "$here/c1a692_b.py" 1a "$F" "$@" > "$tmp/$name.b" 2>&1; }
pair main 2985913856604513029170466330242143223808 1987079372275053254412196206690446139353
pair x1 2985913856604513029170466330242143223808 1987079372275053254412196206690446139353 --bump 4692479 1000000000000000
pair x2 2985913856604513029170466330242143223807 1987079372275053254412196206690446139353
{
  echo "== PR #692 (1a): witness_c1a_N8388608.i64le.gz (c1a-sidon-autocorrelation @ 6e48666), program A then program B"
  echo "   (checked against the stated fraction 2985913856604513029170466330242143223808/1987079372275053254412196206690446139353)"
  grep -h "raw sha256\|^N=\|RESULT" "$tmp/main.a" "$tmp/main.b"
  echo "== red control 1: entry 4692479 plus 1000000000000000, against the stated fraction"; grep -h "CONTROL\|RESULT" "$tmp/x1.a" "$tmp/x1.b"
  echo "== red control 2: the stated fraction with numerator minus one (a claim just below the exact value)"; grep -h "RESULT" "$tmp/x2.a" "$tmp/x2.b"
} > "$out" 2>&1
la=$(grep "RESULT A" "$tmp/main.a" | sed 's/.*lag=\([0-9]*\) max=\([0-9]*\).*/\1 \2/'); lb=$(grep "RESULT B" "$tmp/main.b" | sed 's/.*lag=\([0-9]*\) max=\([0-9]*\).*/\1 \2/')
ok=$(cat "$tmp/main.a" "$tmp/main.b" | grep -c "RESULT.*bound_equals_claim=True bound<=claim=True")
ref=$(cat "$tmp/x1.a" "$tmp/x1.b" "$tmp/x2.a" "$tmp/x2.b" | grep -c "RESULT.*bound<=claim=False")
bad=$(cat "$tmp"/* | grep -c -i "traceback\|error")
rm -rf "$tmp"
if [ -n "$la" ] && [ "$la" = "$lb" ] && [ "$ok" = 2 ] && [ "$ref" = 4 ] && [ "$bad" = 0 ]; then
  echo "RESULT: ALL CHECKS PASS (both programs give exactly the stated fraction, the same maximizing knot and the same maximum: $la; two red controls refused by both)" >> "$out"; tail -1 "$out"; exit 0
else
  echo "RESULT: FAILED (ok=$ok refused=$ref errors=$bad; A: $la / B: $lb)" >> "$out"; tail -1 "$out"; exit 1
fi
