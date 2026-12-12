#!/bin/sh
# Re-run everything for PR #708 (98a). Usage: PY=python3 sh run_all.sh CERTS_DIR   (CERTS_DIR = .../pr708 from fetch.sh,
# which holds verify_r2.py as data plus w.in and beta.txt written by extract.py). Needs numpy. Writes results/c98p708.txt.
here=$(cd "$(dirname "$0")" && pwd); C=$1; PY=${PY:-python3}; out=$here/results/c98p708.txt
mkdir -p "$here/results"; U=$(mktemp -d)
{
echo "== START $(date)"
echo "== data"; (cd "$C" && shasum -a 256 -c "$here/SHA256SUMS"); $PY -I "$here/extract.py" "$C/verify_r2.py" "$U"
cmp "$U/w.in" "$C/w.in" && cmp "$U/beta.txt" "$C/beta.txt" && echo "extract reproducible"
echo "== self-test A (uniform w = 1 on 52x52: expect M = 1, loads 1, 1, 1, 1/2)"
$PY -c "print('\n'.join(' '.join(['65536']*52) for _ in range(52)))" > "$U/w.in"
$PY -I "$here/prog_a.py" "$U" --claim 1/2 --mass 1 | grep -E "mass|load|A ="
echo "== self-test B (uniform w = 1, no clock cut: expect loads 1, 1, 0.5, J(centre) = 4, REFUSE)"
$PY -I "$here/prog_b.py" "$C" --uniform 1 | grep -E "load|J sampled|RESULT"
echo "== main A"; $PY -I "$here/prog_a.py" "$C"
echo "== main B"; $PY -I "$here/prog_b.py" "$C" --roots 1200
echo "== red 1: w scaled by 1.0001 (horizontal load 2.00015 > 2)"
$PY -I "$here/prog_a.py" "$C" --scale-h 10001/10000 --claim 1.5630813 | grep -E "A =|RESULT"
$PY -I "$here/prog_b.py" "$C" --scale-h 1.0001 --roots 5 | grep -E "A ~|RESULT"
echo "== red 2: claim 1.5631 (above the mass)"; $PY -I "$here/prog_a.py" "$C" --claim 1.5631 | grep RESULT
echo "== red 3: J without the clock cut"; $PY -I "$here/prog_b.py" "$C" --noclock 1 --roots 20 | grep -E "J sampled|RESULT"
echo "== red 4: risk limit 0.999 instead of 49999/50000"; $PY -I "$here/prog_b.py" "$C" --limit 0.999 --roots 200 | grep -E "J sampled|RESULT"
echo "== RESULT_END $(date)"
} > "$out" 2>&1
rm -rf "$U"; grep -E "RESULT|J sampled|START|reproducible" "$out"
