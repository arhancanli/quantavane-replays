**Independent replay of the counterexample to König's conjecture in Braverman, Makarychev, Makarychev and Naor, arXiv:1103.6161 (row 10a, K_G strictly below Krivine's bound): two programs of our own confirm φ(0) = 4π log(1+√2), φ''(0) = 0 and φ''''(0) = 38400√2 for f_η(x) = sign(x₂ − η h₅(x₁)).**

What we checked:

- **Lemma values.** ∫e^{-x²}h₅⁴ = 4653/√π and the mixed cosine integral 49√2 hold. Program A computes both by exact Gaussian integration and again by your generating-function coefficients (517/1600 and 49/14400). Program B computes them by mpmath and Gauss–Hermite quadrature.
- **Derivatives, derived from the definition of F.** We did not transcribe them. Program A applies Leibniz' rule to the thresholds in exact arithmetic and gets your five partials: −4√(2π), 4√(2π), 93060√2, −18612√2 and 196√2. Hence φ'' = 0 and φ'''' = 38400√2.
- **Numerical route.** Program B takes the Taylor coefficients of the quadrant integral at complex thresholds (Cauchy sums) and then uses Gauss–Hermite quadrature. It gives c₂ = 1.3·10⁻¹³ and c₄ = 2262.741699785, against 1600√2 = 2262.741699797.

Red controls, refused by both programs: h₃ in place of h₅ (then c₂ = −20), weights (2,6,8) in place of (2,8,6), and the opposite sign. 6 of 6 red runs are refused.

Two remarks:

- **Size of η₀ (floating point, not certified).** By direct quadrature, φ(η) − φ(0) is positive at η = 0.002 to 0.01 but negative from η = 0.02 on. The next coefficient is c₆ ≈ −9.06·10⁷, so the η₀ of the theorem is below about 0.02.
- **Small typos.**
  - In the 1/14400 line of the fourth-moment proof, e^{-x²/2} should read e^{-x²}.
  - "exp(−(x₁²+x₂²)/2)" should read (x₁²+y₁²).
  - "w = √2c + B" should read √2v + B.
  - h₅(x₂) in the mixed second derivative should read h₅(y₁).

Not covered: Section 5, the step from the counterexample to K_G < π/(2 log(1+√2)) − ε₀.

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c10abmmn11
Prepared with AI assistance (Claude, Anthropic).
