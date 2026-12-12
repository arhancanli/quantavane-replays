#!/bin/sh
# Replay of PR #697 (89a, C_89a <= 0.0301388301229196): the monochromatic K4 density of the weighted 7680-block step
# graphon, counted exactly by two separately written programs, after brute-force self-tests, then red controls.
#   A (prog_a.py, Python/numpy): P = Kc + Phi, the 64 labelled Phi-edge sets in 11 isomorphism types, one hand-derived
#     contraction per type; float64 arithmetic modulo 13 primes < 2^21 (CRT) plus 2 check primes.
#   B (prog_b.c + b_check.py, C): the same split, but the S4 orbits of the 64 masks are found by the program, coarse
#     classes assigned by depth-first search and the fine sum done by generic variable elimination; uint64 arithmetic
#     modulo 10 primes < 2^29 (CRT) plus 1 check prime.
#   Self-tests: three random instances of the certificate's schema (m = 27, 24, 20; nb graphs C9(1,2), 2K4, K5) whose
#     numerator is counted by brute force over every 4-tuple of fine vertices (brute.py); A and B must match exactly.
#   Red controls (make_controls.py): one F entry and its transpose +1; one F entry +1 on one side only; two weights
#     swapped between classes; claimed numerator -1. Each must be refused by both (2 primes suffice to refuse).
# The claimant's verifier scripts were neither read nor run; only the certificate, its schema and the PR text were read.
# Usage: ./run_all.sh [CERTS_ROOT]  (default ./certs; run ./fetch.sh first).  Python 3.9+ with numpy, a C compiler.
# About 25 minutes on a loaded Mac, under 1.5 GB.
here=$(cd "$(dirname "$0")" && pwd)
root=${1:-$here/certs}
CERT="$root/pr697/cert_c89a_k4_ub.json.gz"
PY=${PY:-python3}
out="$here/results/c89p697.txt"; tmp=$(mktemp -d); export TMPDIR="$tmp"
mkdir -p "$here/results"
cc -O2 -o "$tmp/prog_b" "$here/prog_b.c" || exit 1
{
  echo "== certificate"; shasum -a 256 "$CERT"
  echo "== self-tests (brute force over every 4-tuple)"
  $PY -I "$here/brute.py" "$tmp/st"
  for i in c9_12 twoK4 K5; do
    $PY -I "$here/prog_a.py" "$tmp/st/$i.json" 2>&1 | grep "RESULT" | sed "s/^/selftest $i /"
    $PY -I "$here/b_check.py" "$tmp/st/$i.json" "$tmp/prog_b" 2>&1 | grep "RESULT" | sed "s/^/selftest $i /"
  done
  echo "== program A on the certificate"; $PY -I "$here/prog_a.py" "$CERT" 2>&1
  echo "== program B on the certificate"; $PY -I "$here/b_check.py" "$CERT" "$tmp/prog_b" 2>&1
  echo "== red controls"
  $PY -I "$here/make_controls.py" "$CERT" "$tmp/ctrl"
  for c in ctrl_F ctrl_asym ctrl_W ctrl_claim; do
    $PY -I "$here/prog_a.py" "$tmp/ctrl/$c.json.gz" --primes 2 2>&1 | grep -E "RESULT|Traceback" | sed "s/^/control $c /"
    $PY -I "$here/b_check.py" "$tmp/ctrl/$c.json.gz" "$tmp/prog_b" --primes 2 2>&1 | grep -E "RESULT|Traceback" | sed "s/^/control $c /"
  done
} > "$out" 2>&1
rm -rf "$tmp"
st=$(grep -c "^selftest .* RESULT [AB] PASS" "$out"); main=$(grep -c "^RESULT [AB] PASS" "$out")
ref=$(grep "^control .* RESULT [AB] FAIL" "$out" | awk '{print $2, $4}' | sort -u | wc -l | tr -d " "); bad=$(grep -c -i "traceback" "$out")
if [ "$st" = 6 ] && [ "$main" = 2 ] && [ "$ref" = 8 ] && [ "$bad" = 0 ]; then echo "ALL CHECKS PASS ($out)"; exit 0
else echo "CHECKS FAILED: selftests $st/6, main $main/2, controls refused $ref/8, tracebacks $bad ($out)"; exit 1; fi
