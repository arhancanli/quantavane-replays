# c10cpv22: replay of the constant derivations in [PV2022], row 10c (Spencer discrepancy constant)

Source: L. Pesenti, A. Vladu, *Discrepancy Minimization via Regularization*, arXiv:2211.05509. Both e-prints read as text,
no code of the authors exists or was run: v1 (SHA-256 fc1bdbe72dbf414e439c2773e19e4bada0bdba502b792ff781efc66833e27c27,
Theorem "3 sqrt(3n/2) + O(1)", the table's 3.674235, now withdrawn) and v2 of 14 Apr 2026 (SHA-256
2f89befccfc256b9cc904d62cd1ab50a9b4c8f0661f4d65635068f727b0f89cb, spencer.tex Theorem 4.5: 4.1 sqrt(n) + O(1), erratum
crediting H. Jiang and N. Bansal).

What is replayed (the finite and one-variable steps; Lemmas 3.x on the regulariser, explain/taylor/taylorplus, are analytic
and taken as given):
1. v1 final step: min over q, eta of n^{1-q}/(q eta) + eta n^q/(2q(1-q)) = 2 sqrt(n/(2 q^2 (1-q))), minimised at q = 2/3:
   exactly 3 sqrt(3/2) sqrt(n) = 3.674234614... (both programs). The v1 proof text says "eta = sqrt(3/2)" and
   "2 sqrt(3n/2)"; the optimum is eta^2 = 2/3 (in units n^{(1-2q)/2}) and the value 3 sqrt(3n/2) of the theorem is right.
2. v2 (erratum): the initial term becomes (2n)^{1-q}/(q eta) (doubled rows); min = 2 sqrt(n) min_q (2^q q^2 (1-q))^{-1/2}.
   Certified: global minimiser q* = 0.71386150058896..., min = 4.0896018184588... <= 4.1 (progA exact rational brackets,
   progB interval Newton at 200 bits); at the printed q = 0.71 the value is 4.0898464 <= 4.1. Ratio v2/v1 = 1.113049.
3. Summation by parts: sum_k (beta_k - beta_{k-1}) k^{q-1} <= sum_{k<=n} k^{q-1} <= n^q/q (Abel step exact on random
   beta_k <= k; the sum checked exactly at q = 1/2, and via Hurwitz zeta for six q up to n = 10^12).
4. Lemma 4.6 (spencerlem2): the printed closed form of f equals the definition for i <= k-1; the gamma function printed,
   sqrt(g) - 1/sqrt(g) + 1/(4 g^{3/2}) = g^{-3/2}(g - 1/2)^2, is the q = 1/2 case of g^{q-2}(g - 1/2)^2 (harmless: increasing on
   [1/2, 1] for every q in (0,1), max 1/4; the derivative identity is checked).

Finding for the authors (not an error claim about Theorem 4.5): the step "the maximum of f has to be attained when
l = gamma k with gamma in [1/2, 1]" does not cover extreme points z_l with l > k, which occur in the application (2n rows,
k active coordinates). By the definition of f, f(z_{2k}) / k^{q-1} = 0.5118... > 1/4 at q = 0.71, k = 1000 (progA exact,
progB interval), and sup over l in [k, 8k] is about 0.547. The printed closed form gives weights > 1 for i >= k (the
definition gives 1). The lemma's conclusion itself held on all 3000 numerical instances we tried (k = 12, l in [k, 4k],
second-smallest eigenvalue / k^{q-2} <= 1, equality at l = k with orthonormal rows), so a separate argument for l > k
(e.g. the trace argument of Lemma 3.2 without the projection) is what the route needs; we did not prove one.

Programs: progA.py (fractions only: ln 2 by the atanh series, 2^q by exp series and by integer roots, cross-checked),
progB.py (mpmath iv at 200 bits, interval Newton, grid exclusion of the edges, Hurwitz zeta, f by piecewise integration of
its definition, numpy eigenvalues). Both print RESULT PASS. Red controls (false claims that must be refused): v1 (3.67),
v2 (4.08), q (bound 4.1 at q = 0.6), gamma (max 0.24), sum (0.9 n^q/q): 10/10 refused (reds.log).
Re-run: `PY=python3 ./rerun.sh` (about 1 minute; progB needs mpmath and numpy).
