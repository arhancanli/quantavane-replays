**Independent replay of the finite certificate for the eight homogeneous SDP leaves 3-10 (H in [3/2500, 27/100]): all of them check out** ($C_{1b} \ge 304509/800000 = 0.38063625$). Data: `math-optimization-problems/c1b-erdos-minimum-overlap-constant` at `e9c87134`, read as text (we did not build or run it). Thanks for stating `homog_leaf_sound` with every finite condition written out; that made it possible to check the leaves without your Lean checker.

What we checked, with two programs written separately:

- **Program A** (`progA_exact.py`) builds the integer matrix `M_int` (size n+3 = 63 to 283) directly from the hypothesis `hPSD` in the statement of `homog_leaf_sound` (HomogLeafBridge.lean), using the leaf parameters passed in `Leaf{3..10}Cert.lean` and the packed weights and `Yt` rows in `Leaf{3..10}Data.lean`. It proves `M_int` positive definite by Sylvester's criterion: every leading principal minor is positive, computed exactly by fraction-free (Bareiss) elimination in Python integers. It checks `hlb` exactly with fractions (`ct` from `shiftConst`, `cost_exact`, `cost_l1` from `w12Homog`, `cost_gam`, `cost_bet`, target `c1bLower` = 304509/800000), the side conditions (`a_f <= b_f`, `hHmid`, `hw0`, `hw_sum`, `E2 = 0` and `rhs_dot = 0` on these leaves) and that the eight intervals tile [3/2500, 27/100] with no gap. Result: leaves 3-10 PASS, 0 failures.
- **Program B** (`progB_congr.py`) builds the matrix a second way, from the executable `homogM` with the constants hard-coded in `l{L}M`, `Q0` read from the packed table (after checking it equals `q0Val`) and `rowGet` lookups. It proves positive definiteness by an exact congruence: an integer lower-triangular `K` with nonzero diagonal (rounded from a floating Cholesky factor), then `B = K M K^T` in exact integers is strictly diagonally dominant with positive diagonal (largest off-diagonal row sum / diagonal = 1.4e-4, on leaf 3). It also recomputes every `decide` constant in the data files (`wsum`, `w0_eq`, `shift_num`, `w12_sum` via the row-sum route, `yt00`, `yt11`) and the leaf inequality in the form the Cert files use. Result: leaves 3-10 PASS, 0 failures, about 35 s.
- The two programs build identical matrices (same SHA-256 for every leaf), which also confirms that the `l{L}M` constants equal the formulas in the theorem statement.
- Margins (right side of `hlb` minus 304509/800000): leaf 3: 3.08e-5, leaf 4: 1.43e-4, leaf 5: 4.65e-4, leaf 6: 8.14e-4, leaf 7: 2.65e-3, leaf 8: 7.66e-3, leaf 9: 2.74e-2, leaf 10: 1.25e-2.
- **Red controls** (leaves 9 and 10): dropping the gamma multiplier (`gamma_sh = 0`) makes both programs refuse (`M_int[0][0]` becomes negative); setting the target equal to the leaf's own right side makes the strict inequality fail in both.

What we did not check: leaves 0-2 (H in [0, 3/2500]: the cut families and nonzero `E2`/`rhs_dot`, and leaf 0's separate structure), the analytic tail for H >= 27/100, the soundness of `homog_leaf_sound` itself (binning, tent kernel, the L1 and gamma/beta cost terms), and the bridge to the discrete form. Those are covered only by your Lean build, which we did not run. So this is a replay of the finite part of leaves 3-10, not of the whole proof.

Re-run: `zsh rerun.sh` (fetches the commit above, parses the Lean text into `leaves1b.json`, runs program B on all eight leaves, both reds in both programs, then program A on all eight leaves; about 35 minutes in total, most of it program A on leaf 3).

Verdict: **REPLAYED-PARTIAL** (the finite certificate of leaves 3-10 fully; leaves 0-2, the tail and the analytic reduction not).

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c1bp722

Prepared with AI assistance (Claude, Anthropic).
