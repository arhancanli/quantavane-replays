PR title: 12a: lower bound 0.665751331111* (finer split of the gap term in the B5 bound of [KC2026]; conditional on its other terms)

Proposed row (Known lower bounds, after [KC2026]):

| $0.665751331111$* | [QV2026-12a] | The bound $B\_5$ of [KC2026] with a larger certified value of its gap term $\tfrac12 E^o[A(o)]$ (which enters with coefficient 1): Lemma levels(c) of [KC2026] applied to the finer disjoint family $C \cap \{\mathbf 1(z(o,p\_1) < \xi) = e\}$ on 164 of their $1/16$ cells and their first 199 levels, which adds $\ge 1.2405\times10^{-4}$ (exact rational sum of per-cell lower bounds). Two programs written separately (C with directed rounding; Python/numpy interval enclosures) give gains $1.3657\times10^{-4}$ and $1.2405\times10^{-4}$; the smaller is used. Conditional on the other terms $J, T, T\_2, T\_3, \bar M, W$ and the certified gap value of [KC2026], which are taken from their release. Not checked in Lean. |

Proposed reference:

- <a id="QV2026-12a"></a>**[QV2026-12a]** A. Canli (Quantavane). *A finer split of the gap term in the lower bound $B\_5$ of Kır and Çetin: $\beta\_2 \ge 0.665751331111$*, December 2026. [Programs, logs and re-run script](https://github.com/arhancanli/quantavane-replays/tree/main/bhh-beta2-0665751).

Proposed contribution note:

The [QV2026-12a] row was prepared with AI assistance (Claude, Anthropic); both programs, the logs and the re-run script are public, and the bound is conditional on the other terms of [KC2026].

---

PR body:

**A finer split of the gap term raises the [KC2026] lower bound to $\beta\_2 \ge 0.665751331111$** (from $0.665627283866$; conditional on their other terms).

What we did, using the release of Kır and Çetin (doi:10.5281/zenodo.24704779, v1.4):

- Their Theorem B5 is $\beta \ge \tfrac{15}{8}\kappa + c - J/2 + T + T\_2 + T\_3 + \tfrac12 E^o[A(o)] + \bar M + W$; the gap term enters with coefficient 1, so a larger certified lower bound for it raises $B\_5$ by the same amount.
- Their level bound is $\sum\_j \Delta\xi\_j \max(0, \sum\_{C \in S\_j} v\_C)$ over disjoint $1/16$ boxes $C$ of $(d\_1,d\_2,d\_3)$. Applying their Lemma levels(c) to the finer disjoint family $C^e = C \cap \{\mathbf 1(z(o,p\_1) < \xi) = e\}$ (atoms $|e| \ge 2$ dropped) gives a certified lower bound $P\_0^{low} - N^{up}/2$ for the level value of $C$. Replacing a (cell, level) pair costs at most $U\_C = (P(C) - N\_{low}/2)\_+$, which bounds both the true and their per-cell positive part, so the replacement is valid for any set of pairs; a cell with negative total gain is left as it was.
- On 164 of their cells and their first 199 levels: **Program A** (C, directed rounding) gain $1.365727821935\times10^{-4}$; **Program B2** (Python/numpy interval enclosures, written separately) gain $1.240472455341\times10^{-4}$. Exact rational sums; the smaller gives $B\_5 \ge 0.665627283866 + 1.2405\times10^{-4} \ge 0.665751331111$.
- Cross-check: the per-element enclosures of the main probability from A and B2 overlap on all 4096 elements of a test cell; a red control (B2 raised by $1/64$) is refused on all 4096. A Monte Carlo of the true quantities on that cell (1.2M samples) lies inside both programs' bounds.

What we did not check: the terms $J, T, T\_2, T\_3, \bar M, W$ and the certified gap value of [KC2026] (taken from their release); the a-priori area error bound inside program A by hand (covered numerically by B2's separate enclosure); Lean.

Re-run: `sh run_all.sh` (about a minute: re-sums both programs' logs, cross-check and red control) or `sh run_all.sh full` (cold recompute, about 2.3 CPU-hours for A plus about 185 s per cell for B2).

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/bhh-beta2-0665751

Prepared with AI assistance (Claude, Anthropic).
