# 50a (teorth/optimizationproblems PR #667, Eriksson): C_50 >= 15539/25000 - independent replay, 12 Dec 2026

Source read (not run): lluiseriksson/qmc-c50-commuting-circuit @ 950774f (paper/paper.tex, python/verify_zero_float.py).
Taken as given: Lemma 4.1 (edgewise bound R_lb(s), from Theorems 2.1 and 3.1, SDP star monogamy). Re-derived here: the bound itself.

- prog_a.py (pure Python Fractions, outward rounding to 2^-256): F_0, F_theta, F_phi via spherical harmonics x the closed-form
  Gaussian kernel K_l (our method, not the paper's Laguerre-Hermite-Wallis). Coefficients agree with paper Table 1 (8 digits, all
  rows). Adaptive rational tiling of Regions I/II/III: general 1892/18/4 PASS, isotropic 1296/17/4 PASS, triangle-free 284/18/4 PASS.
  Self-test 11/11 (kappa=1 closed forms 8/(3pi), pi^2/16, pi/4; Parseval; pi and exp brackets).
- prog_b.py (numpy): Theorem 2.1 by statevector (40 random 6-qubit graphs: max error 1e-15, 0 violations of (b)); F by direct
  integration against the direction-pair density (checked against (pi/4)s 2F1 for F_phi to 1e-14); R_lb at 45 points, min
  0.6215665 (general); inside A's enclosures at 13 points (max excursion 9e-15).
- Curve minimum (both programs): general 0.6215664 at s ~ -0.6747 (paper: 0.62157292 at -0.6701; our R(-0.6701) = 0.6215727);
  triangle-free ~0.625707 at s = -1/3; isotropic 0.6212647 at s ~ -0.659. Margins over the stated alphas: 6.4e-6, 2.7e-5, 1.5e-5.
- Reds refused: alpha = 0.6216 (A and B), cusp term removed (A).
- Re-run: PY=python3 sh run_all.sh (prog_b needs numpy + scipy; general tiling ~3-5 min on one core).
