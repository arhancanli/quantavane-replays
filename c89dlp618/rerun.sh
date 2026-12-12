#!/bin/zsh
# Replay of teorth/optimizationproblems#618 (C_89d >= 1.69556e-9, A. Roehrig, c89d @3d7a6b8f). None of the upstream code is run.
# Needs: python3 with numpy + networkx (program A), python-flint (arithA), a C11 compiler with __int128 (program B).
# PYA = python with numpy+networkx; PYF = python with python-flint.  ~3 min (B) + ~7 min (A).
set -u
H=${0:A:h}; PYA=${PYA:-python3}; PYF=${PYF:-python3}; W=$(mktemp -d)
curl -sL -o $W/g57.json.gz https://raw.githubusercontent.com/AndreRoehrig/optimization-constants-certificates/3d7a6b8f49496d5e7931dbdc45570453bc554435/c89d/ppss_g57.json.gz
echo "uncompressed sha256 (expect 5d7b64c668e4be26bfeb54d7ce4899466435c3e748a5c8384a400a049b62b7ba): $(gzip -dc $W/g57.json.gz | shasum -a 256 | cut -c1-64)"
cc -O3 -std=c11 -o $W/progB_hosts $H/progB_hosts.c && python3 -I $H/progB_conv.py $W/g57.json.gz > $W/b.txt
$PYF -I $H/arithA.py | tail -1; python3 -I $H/arithB.py | tail -1
$PYF -I $H/arithA.py 8280981029 250000000000000 42390 25000000000000 | tail -1      # red: target 1.6956e-9
python3 -I $H/arithB.py 8198171218 250000000000000 42389 25000000000000 | tail -1    # red: six-clique input x0.99
$W/progB_hosts 19779979 982563 0 < $W/b.txt | tail -1
$W/progB_hosts 19779981 982563 0 < $W/b.txt | tail -1   # L + 2e-11: still PASS (min excess 2.376e-11)
$W/progB_hosts 19779982 982563 0 < $W/b.txt | tail -1   # red: L + 3e-11 must FAIL
$W/progB_hosts 19779979 982563 1 < $W/b.txt | tail -1   # red: one host class dropped must FAIL
$W/progB_hosts 19779979 900000 0 < $W/b.txt | tail -1   # red: gamma 90 must FAIL
$PYA -I $H/progA_hosts.py $W/g57.json.gz | grep -v progress | tail -2
$PYA -I $H/progA_hosts.py $W/g57.json.gz 19779979 982563 1 | tail -1   # red: dropped host
$PYA -I $H/progA_hosts.py $W/g57.json.gz 19779982 982563 0 | tail -1   # red: L + 3e-11
