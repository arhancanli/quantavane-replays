#!/bin/zsh
# Re-run the 95a ring-loading replay ([N2026] = Thanh-Van-2001/ring-loading-9-8 @58dd7e8d; [Mak2026] issue #12 sequences).
# Fetches the three instance files as data (none of their scripts is run), prints digests, runs our four programs and reds.
# About 1 min on one core. Needs numpy and scipy (ring programs); the sequence programs need only Python.
H=${0:A:h}; D=${TMPDIR:-/tmp}/c95-58dd7e8d; P=${PY:-python3}
U=https://raw.githubusercontent.com/Thanh-Van-2001/ring-loading-9-8/58dd7e8d16bfb1bc177a48f99ad5811897a7aa2a/instances
mkdir -p $D; for f in instance_m15_den16_a.json ring_instance_n30.json ring_instance_distinct_pairs_n43.json; do [[ -f $D/$f ]] || curl -sL -o $D/$f $U/$f; done
shasum -a 256 $D/*.json
cd $H
$P -I seqA.py $D/instance_m15_den16_a.json | tail -1
$P -I seqB.py | tail -1
for f in ring_instance_n30.json ring_instance_distinct_pairs_n43.json; do
  $P -I ringA.py $D/$f 15/2 69/8 | tail -1; $P -I ringB.py $D/$f 15/2 69/8 | tail -1; done
echo "--- reds (every line below must say FAIL)"
for r in claim perturb; do $P -I seqA.py $D/instance_m15_den16_a.json $r | tail -1; $P -I seqB.py $r | tail -1; done
$P -I ringA.py $D/ring_instance_n30.json 15/2 69/8 dem | tail -1; $P -I ringB.py $D/ring_instance_n30.json 15/2 69/8 dem | tail -1
$P -I ringA.py $D/ring_instance_n30.json 15/2 35/4 | tail -1; $P -I ringB.py $D/ring_instance_n30.json 15/2 35/4 | tail -1
$P -I ringA.py $D/ring_instance_n30.json 59/8 69/8 | tail -1; $P -I ringB.py $D/ring_instance_n30.json 59/8 69/8 | tail -1
