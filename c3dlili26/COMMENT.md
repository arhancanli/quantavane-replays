**Independent replay of Theorem 1.1 of Lin and Li, arXiv:2607.27199 (row 3d, lower bound 2): two programs of our own, written from the paper's text, check every lemma of Section 2 and both PASS.**

What we checked:

- **Digit gadget.** (W+W) mod 12 is all of Z/12 and (W-W) mod 12 misses only 6. Rebuilt from definition (2.5), the carry automaton has exactly the three carry sets {0}, {-1,0}, {0,1}, and its transition counts are your matrix M. t_j = |(Y_j - Y_j) mod 12^j| matches brute force for j ≤ 6 (sets and FFT), satisfies t_{j+2} = 13 t_{j+1} - 16 t_j and matches the closed form (2.4). Lemma 2.3 holds exactly: 105·16 < 41², so λ/12 < 31/32, and (31/32)^22 < 1/2.
- **Outer basis and CRT.** Lemma 2.4 holds for K = 2, 4, 6, 8. We built explicit sets A for small K and d (the lemmas hold for every d ≥ 1), e.g. K = 2, d = 3 with |A| = 6,912. On every such set |A| = 2(n + (ρ-1)6^d), |(R+R) mod q| = q and |(R-R) mod q| = ρn + (Q-ρ)t_d hold with equality, and Lemma 2.7 holds.
- **Final estimate.** For every even K ≤ 400 with d = 22(K+2): α = 2^(-21K-43) exactly, β < (31/32)^d < 2^-(K+2), σ > Q and δ < 5s-2 (exact rationals). The certified lower bound log σ_lb / log δ_ub exceeds 2K/(K+3) in interval arithmetic; the least margin is 0.0064, at K = 400.

Red controls, each refused by both programs: digit set {0,1,2,4,5,8}, recurrence 12t - 16t, H without m, d = 21(K+2) (then (31/32)^21 > 1/2), and target 2K/(K+1). 10 of 10 red runs are refused.

Not covered: the general-d lemmas are machine-checked on instances only and re-derived by hand. The bounded-carry step of Lemma 2.2 is checked against brute force for j ≤ 6. Staps' equality case (the upper side) and the Lean repository are not checked.

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c3dlili26
Prepared with AI assistance (Claude, Anthropic).
