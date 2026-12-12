**Independent replay of this pull request's certificate: two programs of our own check all four stages (2 → 2.22933401760 → 2.22967528141 → 2.22967576524 → 2.22967576593) and both PASS. Each stage's input is below the previous stage's conclusion.** Data: `deletfsi/cap-set-growth-constant` at `9ec6ab64`, `versions/v1`. We read four files only, as data: `certificate.json`, `Solution.lean` (the stage literals), and from `CapSetLowerBound/` the row list in `Gadget28Sync.lean` and the constants η, b in `WeightsAndStepMatrix.lean`. Their SHA-256 sums match your `SHA256SUMS`. We did not run your `verify.py`, `replay.py`, `search.py` or the Lean build.

What we checked, in real arithmetic (not your 2^-64 fixed-point grid):

- **Synchronization (the finite conditions in `checkAllTriples`).** We looked at all 19,683 ordered row triples. No locked triple contains row 236. Every locked triple has a local score sum ≤ 0. On A steps, every threshold sum of a locked triple is ≥ 1, and the propagation condition holds on both layouts. Program A uses your METHOD.md form (P = 3(i+j)−2, Q = |i−j|−2h(i+j−1), D = i−j, test 1 = (4P−2D, 3Q), test 2 = (3Q−4D, 4P), thresholds as tabled). Program B uses the Lean literals in their negated test-2 sign. Both agree: 630 locked cases, 0 violations.
- **(A.1) rows.** In each stage, s^251, v^640, p^137 q^6 and p^9 q^718 / U0^3 satisfy h² < a·h + c at β = z/3, with η = 0.313235968350 and b = 0.288788. A checks this in exact rationals, B in 512-bit `mpmath` interval arithmetic.
- **Transfer matrices.** Rows are weighted by (X/2.23^7)^k ((64+Y)/2.23^7)^(5−k) times the scalar factor, with X = N·p and Y = 128·q. We built K_all (all 27 rows) and the two rejected-walk matrices (paths avoiding row 236 whose total score misses the first-row threshold). We also built the tilted matrices with X·r^−718, Y·r^9 and X·r^6, Y·r^−137, where r = 2001/2000.
  - Program A runs a forward pass in exact rationals. Rows are grouped by (ports, score) at each step, over integer numerators with one common denominator per step type.
  - Program B runs a backward pass row by row on a 2^-96 integer grid, rounded outward: down for K_all, up for everything subtracted or tilted.
  - The two agree on every rejected-walk entry to about 10^-17. Your eight `stageN_loss` literals are upper bounds of our exact values, within 10^-14 relative.
- **Spectral test.** K = K_all − K_bad1 − K_bad2 is entrywise positive in every stage.
  - Program A computes the Collatz–Wielandt bounds with your vectors, exactly.
  - Program B decides λ(K) ≥ (t/2.23)^1000 and λ(K±) < λ(K) from the characteristic polynomial, without vectors. It also checks your vectors by cross-multiplied integer inequalities.
  - Exact margins log10(λ(K)/(t/2.23)^1000) are 2.04e-9, 2.12e-9, 2.76e-9 and 1.96e-9. In t this is about 1.0–1.4e-11, so the next 11-digit value up, 2.22967576594, also passes the stage-4 test in our arithmetic (B). We do not claim it. In stage 4, the tilted bounds are below λ(K) by factors of about 10^-11.5 (K−) and 0.09 (K+).

Planted errors (each must be refused):

- Stage-4 target +2e-11: both programs refuse it (B margin −1.9e-9).
- s + 1e-3 in stage 1: both refuse it, because the (A.1) rows fail.
- v01 = 1: both refuse it (the main vector check fails).
- vp1 = 1: both refuse it (the tilted vector check fails).
- Test-2 class-5 threshold lowered by 1 (your Lean literal `uHeadA` +1): both refuse it at synchronization (120 violations).

10 of 10 red runs are refused.

Not covered: the inherited soundness chain. That is the propagation and synchronization argument and the cone filling, the theorem that these matrix tests give Λ ≥ t, the product padding in `Growth.lean`, and the provenance of η, b and the (A.1) form (Lu, arXiv:2611.30110, inherited reference). We also did not build the Lean proof. We replayed the finite conditions and the numerical certificate.

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c4ap737
Prepared with AI assistance (Claude, Anthropic).
