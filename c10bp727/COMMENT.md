**Independent partial replay of this pull request: the arithmetic we checked agrees with the bound** ($C_{10b} \le 702449/500000 = 1.404898$). Data: `math-optimization-problems/c10b-complex-grothendieck-constant` at `1c776e9e`, read as text (we did not build or run it).

| check | result (our own programs) |
|---|---|
| final inversion (Program A, exact `Fraction`) | from the ten coefficient tables (intervals scaled by $2^{80}$) and the weights in `MasterCert.lean`: $\sum w_b = 0.999999999995 \le 1$, $c_0 \ge 0.711796314062942$, $\sum_{r=1}^{360}\max\lvert c_r\rvert = 7.6991\times10^{-7}$, $\sum_b w_b\,\mathrm{tail}_b = 8.102\times10^{-8}$, so $c_0-\sum\lvert c_r\rvert-\text{tail} \ge 0.711795463137034$ and $1/(\cdot) = 1.404897968291 \le 1.404898$ (margin $3.2\times10^{-8}$) |
| the seven real branches (Program B, exact in $\mathbb{Q}\pi$) | we recomputed the Taylor coefficients of $x \mapsto P_b(x)\sum_j \alpha_j (xP_b(x)^2)^j$ with $\alpha_j = \tfrac{\pi}{4}\binom{2j}{j}^2 4^{-2j}/(j+1)$ (Haagerup's series, derived on our side), for $r \le K_b = 65, 62, 90, 118, 40, 225, 175$: every one of the 782 values lies inside the certificate's interval (0 mismatches). Wiener-ball sums $\sum\lvert p_k\rvert \le 1$ for all seven; each stated tail is at least $\tfrac{\pi}{4}M_P(1-B)^{-1/2}\sum_{n>K}R^{-n}$ rounded up |
| circle hypotheses (numerical only) | on $\lvert z\rvert = R_b$ with $2^{18}$ sample points: $\max \mathrm{Re}(zP_b(z)^2)$ is below $B_b$ by about 0.002 in every branch, and $\max\lvert P_b\rvert \le M_P$ (equality at the real axis in branches 1, 3, 4). A sample is not a proof; the PR's circle covers are the proof |

**Not covered:** the three zero-quadrature branches (weights 0.00848, 0.20641, 0.06815): we used their coefficient tables and tails as given. We also did not re-check the analytic lemmas (Gaussian rounding, Schur-power lifting, Cauchy tail), which the Lean files prove.

Code, outputs and a one-command re-run: https://github.com/arhancanli/quantavane-replays/tree/main/c10bp727 (to be pushed with this comment).

Prepared with AI assistance (Claude, Anthropic).
