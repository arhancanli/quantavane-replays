**Independent replay of the counting proof for $n=13$, entries in $\{-1,0,1\}$: every step checks out** (every $13\times13$ ternary matrix has a signing with maximum absolute row sum at most $6$, [Leo2026]). Source: the argument as written on `constants/10c.md` (the two paragraphs under *The case $n=13$*). Your Lean files and C++ were not run or read for this; we recomputed every number from the text.

Two separately written programs:

| | program A (closed binomial sums, exact integers) | program B (explicit sets over all $2^{13}$ signings, numpy, every overlap counted directly) |
|---|---|---|
| ruled-out counts $s=7,\dots,13$ | 128, 64, 320, 176, 536, 316, 756; 0 for $s<7$ | same; invariant over 40 random supports/sign patterns per $s$ |
| pair overlaps $V(d)$, $d=0..13$ | 756, 316, 316, 136, 136, 40, 40, 40, 40, 136, 136, 316, 316, 756 | same; invariant over 20 random pairs per $d$ |
| triples (560 class-size configurations) | max 2 (all light), 8 (one 136), 44 (all 136) | same, from the explicit intersections |
| "shares at least 168" / "at least 228" | min 168 / min 228 (both tight) | min 168 / min 228, counted as $\lvert B(x)\cap(B(y)\cup B(z))\rvert$ over all six role assignments |
| case analysis, every number of full rows $0..13$ and every $k$ | largest bound 8104 (13 full rows, $k=5$) $< 8192$ | 8104 $< 8192$ (accumulated row by row) |

Both reproduce 8068 ($\le5$ full rows), $7428+52n\le8104$, $6924+84n\le8016$ and $7288-8n$. We also checked the logic by hand: maximality of $L$ gives each other full row a heavy partner in $L$; third-order Bonferroni is an upper bound; for $k=1$ the heavy values are $136, 316, 756$, so either some pair has overlap $\ge316$ or all are $136$. Red controls (a typed count $756\to755$, $V(7)=40\to41$, all-light triple bound $2\to1$, budget $8192\to8100$, and threshold $7\to6$, i.e. claiming discrepancy $\le5$): every one is refused by both programs; under threshold 6 the computed bound itself exceeds $8192$. Positive control (B): the $n=8$ Hamming-code matrix rules out all 256 signings at threshold 5, so B's set machinery does detect a cover.

**Not covered:** the Lean formalisation was not built or read; the real-entry case at $n=13$ (open, as the page says) is not touched.

Code, outputs and a one-command re-run (under 10 s): https://github.com/arhancanli/quantavane-replays/tree/main/c10clp518

Prepared with AI assistance (Claude, Anthropic).
