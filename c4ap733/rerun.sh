#!/bin/zsh
# Re-run the Quantavane replay of teorth/optimizationproblems #733 (4a, [Qian2026]); about 4 minutes.
# Needs python3 with numpy, mpmath, python-flint (>= 0.9). Uses only cert/w3a_spec.json of the claimant's repo, as data.
set -e
cd "${0:A:h}"
PY=${PY:-python3}
if [[ ! -f w3a_spec.json ]]; then
  curl -sL -o w3a_spec.json https://raw.githubusercontent.com/Civitasmass/capset-capacity-w3a/8f0d39c922a89bd0749504c5c2a9edf6077068f1/cert/w3a_spec.json
fi
echo "474ea16dac2c7f47cf8c2fd0509686bc424685630cecdeb3993280f17890757b  w3a_spec.json" | shasum -a 256 -c
$PY -I progA.py w3a_spec.json > progA.log 2>&1; tail -1 progA.log
$PY -I progB.py w3a_spec.json > progB.log 2>&1; tail -1 progB.log
: > reds.log
for r in nobc blk0 occ10 l0 tgt; do
  echo "== A red $r" >> reds.log; $PY -I progA.py w3a_spec.json --red $r 2>&1 | grep -E "Lemma|RESULT" >> reds.log
  echo "== B red $r" >> reds.log; $PY -I progB.py w3a_spec.json --red $r 2>&1 | grep -E "Lemma|RESULT" >> reds.log
done
echo "== A bc 1,1,1,1" >> reds.log; $PY -I progA.py w3a_spec.json --bc 1,1,1,1 2>&1 | grep -E "Lemma2.4|RESULT" >> reds.log
echo "== B bc 1,1,1,1" >> reds.log; $PY -I progB.py w3a_spec.json --bc 1,1,1,1 2>&1 | grep -E "Lemma2.4|RESULT" >> reds.log
echo "reds: $(grep -c 'RESULT.*FAIL' reds.log) of 12 runs end in FAIL (expected 12)"
