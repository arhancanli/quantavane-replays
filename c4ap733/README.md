# Replay of teorth/optimizationproblems #733 (4a cap set, [Qian2026], Λ > 2.229671139787), 12 Dec 2026
Data: Civitasmass/capset-capacity-w3a @8f0d39c9, only cert/w3a_spec.json (SHA-256 474ea16d...0757b). Claimant code never run.
Lu arXiv:2611.30110v1 PDF read via pypdf (scratchpad): Table 2 p.11, Prop 5.2 p.12, (A.1) p.14, Thm 4.1 p.9.
- progA.py: max-plus Lemma 2.2, set reachability Lemma 2.4, loops Lemma 2.5; mpmath-iv (A.1); float64 forward DP, EPS 1e-9
  outward (a-priori bound ~2e-11: <= 31 steps x <= 1621 sequential flops + final sums 1e5 u + macro 3.3e3 u). 7 s.
- progB.py: boolean grids Lemma 2.2, pair enumeration + R^14/R^15 Lemma 2.4, sumset poly Lemma 2.5; Fraction (A.1);
  backward fmpz_poly DP (floor/ceil atom weights at 2^-64 only), 4x4 poly macro matrices, exact integer rho and z tests. 60 s.
- RESULT both PASS: chain 2 -> ...787, stable. Reds 12/12 FAIL (reds.log). K0 A vs B agree 5e-10 after (2.23/2.2296)^D.
- Not covered: Lu's imported Prop 2.3(1), Sec 5.1/App B, Lemma 5.1/Table 2/App C, Prop 5.2; Lean.
Run: PY=~/quantavane-engine/.venv/bin/python zsh rerun.sh
