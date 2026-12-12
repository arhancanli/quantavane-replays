# c3dlili26: replay of [LiLi26], row 3d (single-set sum-difference exponent, lower bound 2)

Source: Haowei Lin and Shanda Li, *Settling the optimal exponent relating sumsets and difference sets*, arXiv:2607.27199
(e-print SHA-256 045751087b7e1c2f69504aa5bea1ac0205b44dfb2b005969312fd071e8aa6403, main.tex read as text, Section 2).
Claim (Theorem 1.1): for every positive even K the explicit set A_K of (2.11)-(2.12) has C(A_K) > 2K/(K+3), where
C(A) = log(|A+A|/|A|) / log(|A-A|/|A|); hence the page's lower bound C_3d >= 2. No code of the authors (nor their Lean
repository github.com/linhaowei1/sum-diff-proof) was read or run; both programs are ours, written from the text.

- progA.py (exact integers, Python big-int bitsets): seed (2.1); Lemma 2.1 for j <= 5; the carry automaton rebuilt from
  definition (2.5): reachable carry sets = {0}, {-1,0}, {0,1} and the table (2.6) = the printed M; t_j = e1^T M^j 1;
  recurrence (2.3) for j <= 8,860 and t_j against brute force for j <= 5; Lemma 2.3 exactly (105*16 < 41^2; (31/32)^22 < 1/2);
  Lemma 2.4 for K = 2, 4, 6; explicit A (CRT) for (K,d) = (2,1..4), (4,1..2), (6,1): |A| = 2(n+(rho-1)6^d), Lemma 2.5
  (|(R+R) mod q| = q), Lemma 2.6 (|(R-R) mod q| = rho n + (Q-rho) t_d, equality), Lemma 2.7; the chain (2.14)-(2.16) and
  the final step for every even K <= 400 in exact rationals (alpha = 2^(-21K-43) exactly, beta < (31/32)^d < 2^-(K+2),
  sigma > Q, Q beta < s/2, delta < 5s-2, s^(2b) > (8s)^a for target a/b = 2K/(K+3)).
- progB.py (numpy + mpmath, other methods): Y_j by outer sums; t_j by chunked outer differences (j <= 5) and FFT
  autocorrelation (j = 6); t_j for j <= 8,854 by a carry-SET dynamic program over subsets of {-2..2} (not the printed table);
  closed form (2.4) at 80 digits; Lemma 2.4 for K = 2..8; explicit A by filtering range(q) (no CRT formula), sumsets by outer
  sums, for (K,d) = (2,1..3), (4,1..2), (6,1), (8,1); then directly log(sigma_lb)/log(delta_ub) > 2K/(K+3) in interval
  arithmetic for every even K <= 400 (least margin 0.00636 at K = 400; the margin shrinks like 1/K and stays positive).
- Reds (5 per program, all must FAIL): W (digit set {0,1,2,4,5,8}), rec (recurrence 12 t - 16 t), H (drop m from H),
  d21 (d = 21(K+2)), target (2K/(K+1)). Result 12 Dec 2026: both PASS, 10/10 red runs refused (reds.log).
- Exact counts on small instances (both programs agree), e.g. K=2, d=3: |A| = 6,912, |A+A| = 169,476, |A-A| = 155,731.
- Not covered: the lemmas for general d are checked on instances (d <= 4) and re-derived by hand, not machine-proved; the
  carry argument of Lemma 2.2 (carries in {-1,0,1}) is checked against brute force for j <= 6 only; Staps' equality case
  (upper side, not needed for the lower bound); the Lean repository was not built.
- Re-run: PY=<python with numpy, mpmath> ./rerun.sh (about 30 s).
