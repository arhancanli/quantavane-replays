# c10abmmn11: replay of the computational core of [BMMN2011], row 10a (K_G < pi/(2 log(1+sqrt2)), strict)

Source: M. Braverman, K. Makarychev, Y. Makarychev, A. Naor, *The Grothendieck constant is strictly smaller than Krivine's
bound*, arXiv:1103.6161 (e-print SHA-256 748e5c96528556050f95f2fa8662ce0924e637894ecf5284e34ad4ee1af769f4; GroKri.tex read
as text, Section "A counterexample to Koenig's conjecture"). The step replayed: with f_eta(x1,x2) = 1 iff x2 >= eta h5(x1),
phi(eta) = B_K(f_eta,f_eta) satisfies phi(0) = 4 pi log(1+sqrt2), phi''(0) = 0, phi''''(0) = 38400 sqrt2, so
phi(eta) > phi(0) for small eta (Koenig's conjecture fails for n = 2). This counterexample is what the paper's Section 5
turns into K_G < pi/(2 log(1+sqrt2)) - eps0. No code of the authors exists or was run.

- progA.py (sympy, exact): h5 from the Rodrigues formula = the printed polynomial; Lemma (h5 fourth moment 4653/sqrt(pi),
  mixed cosine integral 49 sqrt2) by exact Gaussian-trig integration AND by the paper's generating-function coefficients
  (517/1600, 49/14400, recomputed); the sine identity for h5; then the partial derivatives of F at 0 DERIVED here from the
  definition of F (Leibniz on the thresholds, Psi(a,b;c) = int_a int_b e^{-(s^2+t^2)/2} sin(c+st)), not transcribed:
  F_20 = -4 sqrt(2pi), F_11 = 4 sqrt(2pi), F_40 = 93060 sqrt2, F_13 = -18612 sqrt2, F_22 = 196 sqrt2 (the paper's values),
  phi'' = 0, phi'''' = 2F_40 + 8F_13 + 6F_22 = 38400 sqrt2; arcsin(i) = i log(1+sqrt2). About 5 s.
- progB.py (numpy + mpmath, numerical): Lemma values by mpmath quadrature and Gauss-Hermite; Taylor coefficients of
  G = P + iQ (the quadrant integral with thresholds a, b) by Cauchy contour sums with complex thresholds, then
  c_n = phi^(n)(0)/n! by Gauss-Hermite: c0 = 11.0756671441949 = 4 pi log(1+sqrt2), c2 = 1.3e-13, c4 = 2262.741699785
  (claim 1600 sqrt2 = 2262.741699797, rel. 5e-12), c6 = -9.06e7. Also phi(eta) itself by direct quadrature (Chebyshev
  table of G, max error 3.6e-14 vs direct; composite outer Gauss-Legendre), information only. About 35 s.
- Reds (3 per program, all FAIL): h3 instead of h5 (B: c2 = -20, the second-order term no longer vanishes), weights
  (2,6,8) instead of (2,8,6) in phi'''' (gives 76016 sqrt2), and the opposite sign claim. 6/6 refused (reds.log).
- Observation (floating point, not certified): phi(eta) - phi(0) is +3.1e-8, +3.6e-7, +1.1e-6, +2.1e-7 at eta = 0.002,
  0.004, 0.006, 0.01 and negative from eta = 0.02 (-1.1e-4) on; c6 = -9.06e7, so the eta0 of the theorem is below ~0.02.
- Typos noticed (no effect on the results): in the proof of the fourth-moment identity the 1/14400 line has e^{-x^2/2}
  for e^{-x^2} (with e^{-x^2/2} the integral is 248893827 sqrt2/(16 sqrt(pi))); "multiply by exp(-(x1^2+x2^2)/2)" should
  read (x1^2+y1^2); "w = sqrt2 c + B" should read sqrt2 v + B; in the mixed second derivative h5(x2) should read h5(y1).
- Not covered: the passage from the counterexample to K_G < Krivine's bound (the paper's Section 5: Krivine-type
  preprocessing, analytic continuation to the strip, Rouche and Cauchy estimates); differentiation under the integral
  sign is taken as in the paper (B's Taylor route computes the same derivatives numerically from G); no explicit eps0.
- Re-run: PY=<python with sympy, numpy, mpmath> ./rerun.sh (about 3-4 minutes with the reds).
