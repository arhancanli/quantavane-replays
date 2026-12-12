#!/bin/zsh
# Re-run the 101a [Mil2026b] replay (teorth/optimizationproblems#711): fetch certificate.json and PROOF.md at the
# pinned commit (read as data, their scripts never run), check the digest, run our four programs and the reds.
# Under 5 s on one core; needs python-flint (program B) and nothing else.
H=${0:A:h}; D=${TMPDIR:-/tmp}/c101a-ab671374; P=${PY:-python3}
U=https://raw.githubusercontent.com/milo417/optimizationproblems-certificates/ab671374ef4ca9cd3ba1b656812127d706e62794/c101a
mkdir -p $D; for f in certificate.json PROOF.md; do [[ -f $D/$f ]] || curl -sL -o $D/$f $U/$f; done
shasum -a 256 $D/certificate.json $D/PROOF.md
cd $H
$P -I progA_consts.py $D/certificate.json | tail -1
$P -I progB_consts.py $D/certificate.json | tail -1
$P -I idA_symbolic.py | tail -1
$P -I idB_grid.py | tail -1
for r in tau Y loss P stab q; do $P -I progA_consts.py $D/certificate.json $r | tail -1; $P -I progB_consts.py $D/certificate.json $r | tail -1; done
for r in slope cut; do $P -I idA_symbolic.py $r | tail -1; $P -I idB_grid.py $r | tail -1; done
