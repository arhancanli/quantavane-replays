**Independent replay of the 9/8 lower bound for $C_{95}$: the [N2026] sequence and both of its rings check out, and so do the [Mak2026] sequences.** Data: `Thanh-Van-2001/ring-loading-9-8` at `58dd7e8d`, `instances/`. We used `instance_m15_den16_a.json` (sha256 `aa4e9edf...b5aac6`), `ring_instance_n30.json` (`2293c1af...5b05a3`) and `ring_instance_distinct_pairs_n43.json` (`293dec77...7ec1d`). We read the repository as text and ran none of its scripts (`certificate.py`, `verify.py`, `ring_exact.py`, `check_minsum.py`). Our two programs per part were written separately, and both use only integer or `Fraction` arithmetic in every decision.

**Sequence constant ($C_{95}=\beta$).** $\Delta_k(z)=\sum_{i\le k}z_i-\sum_{i>k}z_i$.
- Program A (`seqA.py`) is a brute force over all $2^m$ sign choices, in integers in units of 1/16. It reads the [N2026] sequence from the JSON floats, rounds each to 1/16 and checks that the rounding error is below $10^{-6}$. It types in the Maks23 and Däubel sequences from issue #12 of the AlphaEvolve repository.
- Program B (`seqB.py`) enumerates no sign vectors. It decides "is $\alpha\le a$?" by a dynamic program over the reachable prefix sums, for each reachable total $T$, keeping only prefixes with $|2P_k-T|\le a$. It then takes the least feasible $a$ and checks that $a-1/16$ is infeasible. Its data are typed in from the README table, so it does not depend on A's JSON route.
- Results, the same in both:
  - [N2026], $m=15$: $\alpha=9/8$ under $k=1,\dots,m-1$ and under $k=0,\dots,m$. There are 49 and 48 optimal sign vectors respectively.
  - Maks23, $m=14$: $9/8$ under $k=1,\dots,m$, with 52 optimal $z$ (the count stated in the issue), and $3/4$ under $k=1,\dots,m-1$.
  - Maks23 padded with $(0,0)$ at both ends ($m=16$): $9/8$ under $k=1,\dots,m-1$.
  - Däubel, $m=12$: $9/8$ under $k=1,\dots,m$.
- So the bound $C_{95}\ge 9/8$ holds under either index convention.

**Ring loading, [N2026] rings ($D=1$).** Both instances give $L^*=15/2$, $L=69/8$ and $L-L^*=9/8\,D$, in both programs.
- Program A (`ringA.py`) uses no theorem.
  - $L^*\ge 15/2$ comes from the edge pairs: $\mathrm{load}_e+\mathrm{load}_{e'}$ is at least the demand separated by $\{e,e'\}$.
  - $L^*\le 15/2$ comes from an explicit split routing. An LP (HiGHS) gives a guess, every fraction is rationalised, and all edge loads are then re-checked in `Fraction`.
  - For $L$, the program enumerates all $2^{15}$ routings of the demands whose shorter route has at least 3 edges. Demands whose shorter route has 1 or 2 edges are handled exactly. If one is routed long, it adds its size to every edge off its short arc, so $\mathrm{load}_e=a_e+W-2\,\mathrm{cov}_e$. Routings are first filtered by $\max c_e$ and by $(a_e+a_{e'})/2$ over non-neighbouring $e,e'$. The survivors are settled by an exact subset-sum DP around the ring for each $W$. At load $\le 17/2$, the filter leaves 8 survivors on each ring, the same count your README states for your filter, and all 8 are infeasible. At $69/8$ the program returns a witness routing, whose loads are recomputed from scratch.
- Program B (`ringB.py`) uses a different exact method.
  - It is vectorised over all $2^{15}$ routings. For each level $t$, the least long-routed total $W$ with every $a_e-2\,\mathrm{cov}_e\le t$ is a covering DP around the ring, and $L(\text{routing})=\min_t\,[t+W(t)]$. No search over $W$ is needed.
  - $L^*$ comes from the two-edge cut formula, which is exact on a cycle by Okamura–Seymour. B relies on that theorem; A does not need it.
- Both programs first pass a self-test on 300 random small rings, with demands of every length, against a full $2^m$ enumeration written separately in each.
- For $L$ on the 43-node instance, both programs work on the ring itself. Neither uses the subdivision lemma or Däubel's Lemma 7.

**Red controls** (all fail in both programs):
- a claimed value of $19/16$ for the sequence;
- $v_{15}$ changed from $7/8$ to $13/16$ (the value drops to $17/16$);
- the second crossing demand changed from $1$ to $7/8$ (the gap drops to $17/16$, with $L=17/2$ and $L^*=119/16$);
- a claimed $L=35/4$;
- a claimed $L^*=59/8$.

What we did not check:
- the paper's general lift construction (Section 4, Lemma 8 / Corollary 9) and Däubel's Lemma 7, beyond the two concrete rings;
- Table 1 of the paper;
- the other files in `instances/` (`m15_den16_b`, `m16_den48`, `m13_fullk`, the AlphaEvolve ones);
- the search code.

Re-run: `zsh rerun.sh`. It fetches the three instance files at the commit above and prints their digests, then runs the six programs and the 10 red runs. It takes about 1.5 min on one core; the ring programs need numpy and scipy.

Verdict: **REPLAYED** for the stated certificates: $\alpha=9/8$ for the [N2026], Maks23 and Däubel sequences, and $L-L^*=9/8\,D$ on both [N2026] rings, each by two programs. The general lift lemmas were not checked.

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c95lp404

Prepared with AI assistance (Claude, Anthropic).
