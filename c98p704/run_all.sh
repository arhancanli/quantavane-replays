#!/bin/sh
# Re-run everything for PR #704 (98a). Usage: PY=python3 sh run_all.sh CERTS_DIR   (CERTS_DIR = .../pr704 from fetch.sh)
# Needs numpy for prog_b. Writes results/c98p704.txt. Takes about 5 minutes on one core.
here=$(cd "$(dirname "$0")" && pwd); C=$1; PY=${PY:-python3}; out=$here/results/c98p704.txt
mkdir -p "$here/results"; U=$(mktemp -d)
{
echo "== START $(date)"
echo "== data"; (cd "$C" && shasum -a 256 -c "$here/SHA256SUMS")
echo "== self-test A (uniform H = 1: expect M = 1, loads 1, 1, 1, 1/2, 1/2)"
$PY -c "print('\n'.join(' '.join(['10000000']*40) for _ in range(40)))" > "$U/h.in"
$PY -I "$here/prog_a.py" "$U" --claim 1 --K 3 | grep -E "mass|load \(|RESULT"
echo "== self-test B (uniform H = 1, no clock cut: expect loads 1, 1, 1, 0.5, 0.5 and J(centre) = 4, REFUSE)"
$PY -I "$here/prog_b.py" "$C" --uniform 1 | grep -E "load \(|J sampled|RESULT"
echo "== main A"; $PY -I "$here/prog_a.py" "$C"
echo "== main B"; $PY -I "$here/prog_b.py" "$C" --cells 200
echo "== red 1: H scaled by 1.004 (horizontal load 2.0018 > 2)"
$PY -I "$here/prog_a.py" "$C" --scale-h 1004/1000 | grep -E "A =|RESULT"
$PY -I "$here/prog_b.py" "$C" --scale-h 1.004 --cells 1 | grep -E "A ~|RESULT"
echo "== red 2: claim 1.5602"
$PY -I "$here/prog_a.py" "$C" --claim 1.5602 | grep RESULT
$PY -I "$here/prog_b.py" "$C" --claim 1.5602 --cells 1 | grep RESULT
echo "== red 3: K = 3.2899 with the stated claim"
$PY -I "$here/prog_a.py" "$C" --K 3.2899 | grep -E "sqrt|RESULT"
$PY -I "$here/prog_b.py" "$C" --K 3.2899 --cells 1 | grep RESULT
echo "== red 4: J without the clock cut (all mass counted as earlier)"
$PY -I "$here/prog_b.py" "$C" --noclock 1 --cells 3 | grep -E "J sampled|RESULT"
echo "== RESULT_END $(date)"
} > "$out" 2>&1
rm -rf "$U"; grep -E "RESULT|J sampled|START" "$out"
