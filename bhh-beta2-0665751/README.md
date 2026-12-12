# beta_2 >= 0.665751331111 (BHH constant): a finer split of the gap term in Kır and Çetin's bound B5

## What is proved, and under which conditions

The Beardwood-Halton-Hammersley constant beta_2 (constant 12a of teorth/optimizationproblems) satisfies

    beta_2 >= 0.665751331111,

which is 1.2405e-4 above 0.665627283866, the bound B5(0.54, -0.08) >= 0.66562728386664149 of Ö. B. Kır and B. Çetin,
"Bounds 0.6656 ≤ β ≤ 0.8356 for the Euclidean traveling salesman constant: Lean 4 proof, paper, supplement, programs and logs",
Zenodo, doi:10.5281/zenodo.24704779 (release v1.4, 10 December 2026), https://github.com/ozgunbaris/bhh-tsp-bounds.

**Conditions.** This is a conditional improvement of their bound. Their Theorem B5 is a sum of terms,
beta >= 15/8 kappa + c - J/2 + T + T2 + T3 + 1/2 E^o[A(o)] + Mbar + W, in which the gap term 1/2 E^o[A(o)] enters with
coefficient 1. We replace only their certified lower bound for that gap term by a larger certified lower bound. Every other term
(J, T, T2, T3, Mbar, W) and their certified gap value Aval = 0.0005335768 are taken from their release and were not re-derived
here. Their Lean 4 proof covers beta >= 0.6656; the new bound 0.665751331111 is **not** checked in Lean. It has been checked by
two programs of our own, written separately, and by an internal referee; it has not been peer reviewed.

## The argument (details in LEMMA_split_levels.md)

Their level bound for the gap term is sum_j dxi_j * Aval_j with Aval_j = max(0, sum over cells C in S_j of v_C),
v_C = P(C) - E[N;C]/2, over disjoint 1/16 boxes C of (d1, d2, d3) and levels xi_j. We apply their Lemma levels(c) to the finer
disjoint family C^e = C n {1(z(o,p_1) < xi) = e} (splitting on the first neighbour; atoms with |e| >= 2 dropped), which gives
a certified lower bound new_C = P0low - Nup/2 on the true level-j value of C. For any set of (cell, level) pairs,
f(xi_j) >= sum_{C != C*} (true_C)_+ + new_C* >= Aval_j - U_C* + new_C*, since Aval_j <= sum_{S_j} (v_C)_+ and
U_C* = (P(C*) - N_low/2)_+ >= (true_C*)_+ >= (v_C*)_+. A cell whose total gain is negative is simply not replaced, so every
cell adds max(0, gain_C). Over 164 of their cells (code/top164.txt) and their first 199 levels (xi <= 0.59375; widths
2^-10, 2^-9, 2^-8, the same as theirs):

    1/2 E[A] >= Aval + sum_(C,j) dxi_j (P0low - Nup/2 - U) >= Aval + 1.240472455341e-4,

and B5 >= 0.665627283866 + 1.240472455341e-4 = 0.6657513311115 >= 0.665751331111 (exact rational sums, the smaller of the two
programs' totals).

## The two programs and their outputs (logs/)

- **Program A** (code/gapsplit_a.c, C, outward rounding with directed rounding modes; code/combine_a.py sums the per-cell
  lower bounds in exact rationals, keeping the smaller value if a cell appears twice):
  `RESULT combine_a cells=164 dup=0 certified_gain=1.365727821935e-04 ... B5_exact_floor12=0.665763856648`
- **Program B2** (code/gapsplit_b2.py, Python/numpy, written separately: interval pairs with nextafter, closed-form lens areas,
  triple areas by Green's theorem, chord slack 2m sin(dphi/4), 64 sectors; code/combine_b2.py accepts only cells of A's list):
  `RESULT combine_b2 cells=164 certified_gain=1.240472455341e-04 ... gain>=1.0e-04:PASS B5_exact_floor12=0.665751331111`
- **Cross-check and red control** (code/check_p0_ab.py with code/p0_harness.c): the per-element enclosures of the main
  probability from A and from B2 overlap on all 4096 elements of cell (15,16,17) at xi = 1/64 (PASS); with B2's bound raised by
  1/64 all 4096 are disjoint (FAIL, as it must).
- **Red control for the duplicate rule** (logs/red_dup_min_s60.log): with every log read twice and one copy of a cell lowered,
  combine_a's total drops, so the smaller value is the one kept.
- **Independent Monte Carlo** (code/ref_split_mc_20261212.py, logs/out_ref_split_mc_15_16_17.txt; 1.2M exact-conditional samples
  on cell (15,16,17)): P(C) matches program A; A's P0 lower bound lies below the sampled true value by 4.6 to 5 standard errors;
  Nup lies above the sampled E[N;C^0]; B2's P0 lower bound lies below the sampled value.

## Re-run

    sh run_all.sh          # ~1 min: compiles A, re-sums both programs' shipped logs, runs the cross-check and its red control
    sh run_all.sh full     # cold: recomputes all 164 cells with A (~2.3 CPU-h) and B2 (~185 s per cell), 8 processes each

Needs a C compiler and Python 3 with numpy (`PY=/path/to/python sh run_all.sh` to choose the interpreter). Outputs go to results/.

## Not covered

The terms of B5 other than the gap term, and their Aval (taken from the holder's release); the a-priori area error bound inside
program A (covered numerically by B2's separate enclosure, not re-derived by hand); Lean.

Prepared with AI assistance (Claude, Anthropic). Licence: MIT, as the rest of this repository.
