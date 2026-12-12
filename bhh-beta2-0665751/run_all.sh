#!/bin/sh
# Re-run for the BHH gap-split bound beta_2 >= 0.665751331111 (conditional on the holder's other terms; see README.md).
#   sh run_all.sh          quick: compile, re-sum both programs' shipped per-cell logs in exact rationals, P0 cross-check + red (~1-3 min)
#   sh run_all.sh full     cold: recompute all 164 cells with program A (8 processes, ~2.3 CPU-h) and program B2 (8 processes,
#                          ~185 s per cell, ~1 h wall) into results/, then sum them. Needs a C compiler and Python 3 with numpy.
set -e
PY=${PY:-python3}; cd "$(dirname "$0")/code"; mkdir -p ../results
cc -O2 -o gapsplit_a gapsplit_a.c -lm && cc -O2 -o p0_harness p0_harness.c -lm
if [ "$1" = "full" ]; then
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
  split -l 21 top164.txt ../results/ch_
  for f in ../results/ch_a?; do b=$(basename $f); ./gapsplit_a $f 21 10 8 6 7 5 128 7 5 0 36 ../results/det_$b.txt > ../results/full_$b.log 2>&1 & done
  for i in 0 1 2 3 4 5 6 7; do awk -v i=$i 'NR%8==i' b2_order.txt > ../results/b2t_$i
    n=$(wc -l < ../results/b2t_$i); $PY -I gapsplit_b2.py ../results/b2t_$i 0 $n 10 10 8 6 7 5 64 7 5 36 0 > ../results/b2_full_$i.log 2>&1 & done
  wait; A='../results/full_ch_a?.log'; B='../results/b2_full_*.log'
else A='../logs/full_ch_a?.log'; B='../logs/b2_2*.log'; fi
$PY -I combine_a.py "$A" | tee ../results/combine_a.txt
$PY -I combine_b2.py "$B" 1e-4 | tee ../results/combine_b2.txt
$PY -I check_p0_ab.py 15 16 17 0.015625 0 | tail -1 | tee ../results/check_p0_pass.txt    # expect PASS
$PY -I check_p0_ab.py 15 16 17 0.015625 1 | tail -1 | tee ../results/check_p0_red.txt     # red control: expect FAIL
