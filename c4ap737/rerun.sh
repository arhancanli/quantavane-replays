#!/bin/zsh
# Re-run the Quantavane replay of teorth/optimizationproblems #737 (4a, deletfsi, Lambda >= 2.22967576593).
# Needs python3 with mpmath. Uses four files of the claimant's repo, as data only (no Lean build, no claimant code).
# Time: progB ~3 s; progA (exact rationals) ~4 min CPU; reds ~6 min more.
set -e
cd "${0:A:h}"
PY=${PY:-python3}
R=https://raw.githubusercontent.com/deletfsi/cap-set-growth-constant/9ec6ab64b0dc072205dbf4f0bcfd67527def1a12/versions/v1
mkdir -p data/CapSetLowerBound
for f in certificate.json Solution.lean CapSetLowerBound/Gadget28Sync.lean CapSetLowerBound/WeightsAndStepMatrix.lean; do
  [[ -f data/$f ]] || curl -sL -o data/$f $R/$f
done
shasum -a 256 -c <<'SUMS'
ec7fdcf6bb822e22ecc2f3ddcd7727b6c3506672583656b45a4ad2103bb9a966  data/certificate.json
feb7acbdc05db8a567ac0d5d5c95e36255f2fe07efb313fb8c5973fe6a68c3b2  data/Solution.lean
66d1dd14d87c755d06d0e60c4075f2d70ba4dcf62acc508be975e3bd2e6e1662  data/CapSetLowerBound/Gadget28Sync.lean
b9c73ff7a15bc1f9c15a38e7485b961bc9ee6ebbbefded74a7ff36942b178e95  data/CapSetLowerBound/WeightsAndStepMatrix.lean
SUMS
$PY -I progB.py data/Solution.lean data/certificate.json > progB.log 2>&1; tail -1 progB.log
$PY -I progA.py data/certificate.json data/CapSetLowerBound > progA.log 2>&1; tail -1 progA.log
: > reds.log
for r in tn_plus1 tn_plus2 s_up v01_one vp1_one thr2c5; do
  echo "== B red $r" >> reds.log; $PY -I progB.py data/Solution.lean data/certificate.json --red $r 2>&1 | grep -E "violations|RESULT" >> reds.log
done
for r in s_up v01_one vp1_one thr2c5; do
  echo "== A red $r" >> reds.log; $PY -I progA.py data/certificate.json data/CapSetLowerBound --red $r 2>&1 | grep -E "sync|RESULT" >> reds.log
done
echo "== A red tn_plus2 (stage 4 only)" >> reds.log
$PY -I progA.py data/certificate.json data/CapSetLowerBound --red tn_plus2 --stage4-only 2>&1 | grep -E "RESULT" >> reds.log
echo "reds: $(grep -c 'RESULT.*REFUSED' reds.log) of 10 red runs REFUSED (expected 10); tn_plus1 (info) PASS in B: $(grep -c 'red=tn_plus1.*PASS' reds.log)"
