#!/bin/zsh
# Re-run the 100a #712 replay: fetch the data commit as a tarball (read as text, never built), run both programs
# on both parts and the six reds. About 10 minutes on one core; needs numpy and python-flint.
set -e
H=${0:A:h}; D=${TMPDIR:-/tmp}/c100a-6e758e69; P=${PY:-python3}
C=$D/optimization-constants-certificates-6e758e696ebc440bac248aac02c3a101d519de12/unit-equilateral-density-25/C100a/certificate.txt
[[ -f $C ]] || { mkdir -p $D; curl -sL https://codeload.github.com/AndreRoehrig/optimization-constants-certificates/tar.gz/6e758e696ebc440bac248aac02c3a101d519de12 | tar xz -C $D; }
shasum -a 256 $C
cd $H
$P -I progA_finite.py $C | tail -1
$P -I progB_finite.py $C | tail -1
$P -I progA_axis.py $C | tail -1
$P -I progB_axis.py $C | tail -1
for r in tri tight:1:1; do $P -I progA_finite.py $C $r | tail -1; $P -I progB_finite.py $C $r | tail -1; done
for r in Araise:1000000000000000 flip; do $P -I progA_axis.py $C $r | tail -1; $P -I progB_axis.py $C $r | tail -1; done
