# c4ap737: replay of teorth/optimizationproblems #737 (4a cap set growth constant, Lambda >= 2.22967576593)

Claimant: deletfsi, repo deletfsi/cap-set-growth-constant @ 9ec6ab64b0dc072205dbf4f0bcfd67527def1a12 (versions/v1).
Data read (as data only, SHA-256 checked in rerun.sh): certificate.json, Solution.lean, CapSetLowerBound/Gadget28Sync.lean
(row list), CapSetLowerBound/WeightsAndStepMatrix.lean (eta, b). No claimant code and no Lean build is run.

- progA.py: exact rationals, forward pass, rows grouped by (ports, score), Collatz-Wielandt with the supplied vectors,
  METHOD.md score formulas, row-level triple check. Prints log10 margins (the fields "lam0/lamm", "lam0/lamp" are log10 ratios).
- progB.py: 512-bit mpmath intervals -> 2^-96 outward integer grid, backward pass row by row, Lean score literals (negated
  test 2), characteristic-polynomial Perron tests plus cross-multiplied vector checks, literal-vs-json comparison.
- Reds: tn_plus2 (stage-4 target +2e-11), s_up (stage-1 s +1e-3), v01_one, vp1_one, thr2c5 (test-2 class-5 threshold -1,
  i.e. Lean uHeadA literal +1). tn_plus1 is informational: the exact margin admits +1e-11 at stage 4 (B PASS).
- Result (12 Dec 2026): both PASS on the claim; 10/10 red runs REFUSED. Logs: progA.log, progB.log, reds.log.
- Re-run: ./rerun.sh (python3 + mpmath; about 10 minutes, mostly progA's exact arithmetic).
