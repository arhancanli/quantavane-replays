**Independent replay of $H_9$ and the bounds $B_{13}\ge 60$, $B_{14}\ge 68$, $B_{16}\ge 84$: they check out.** Data: Zenodo `10.5281/zenodo.25133516` (`c37a-master-h9-lean4-2026-12-12.tar.gz`, MD5 `2ba7c54b…73558119`, equal to the PR). We used it only as data: the 512-entry truth table `F` in `H9_witness.json`, and, read as text from `C37aMasterH9.lean`, the literal `h9Mask` and the list `h9Terms`. The two tables are identical. Neither `verify_master_h9.py` nor the Lean file was run.

What we checked, with two programs of our own (pure Python, exact integers):

- **$H_9$**: $H_9(0)=0$ and $H_9(e_i)=1$ for all nine $i$, so $s(H_9,0)=9$; degree $4$; weight $224$; $126$ monomials (by degree $9, 36, 52, 29$), every coefficient $\pm1$; $s(H_9)=9$, attained only at $0$. Our coefficients equal `h9Terms` term by term.
- **Not equivalent to $g\circ g$**: the $|W|$ spectra are $\{(0,460),(64,48),(128,4)\}$ and $\{(0,475),(64,28),(128,9)\}$. The multiset is unchanged by input flips, coordinate permutations and output complement, so they differ. (The weights $224$ and $288$ alone would not separate them, since $512-224=288$.)
- **The bounds**: the inner functions are $x$, $g$, $h$ (typed from the formulas on this page), $F_5=H_9(g,g,x^7)$ and $F_6=g(h,h,h)$. All are $0$ at the origin and $1$ at every unit vector, with degrees $1,2,3,5,6$. For $F_5$ and $F_6$ we found the degree by a full Möbius transform of the $2^{13}$ and $2^{18}$ truth tables. The composites are $H_9(H_9,H_9,h^7)$ on 60 bits, $H_9(F_5,F_5,h^7)$ on 68 bits and $H_9(F_6,F_6,H_9,H_9,h^5)$ on 84 bits, with blocks in the order of `hasDegSens_h9_compose`. Each is $0$ at the origin and $1$ at all $n$ unit vectors, so $s(F,0)=n$, and has degree exactly $13$, $14$ and $16$.
- **Program A** (`prog_a.py`): fast Möbius and Walsh transforms on truth tables. The degree of a composite on disjoint blocks is the maximum over the outer monomials $S$ of $\sum_{i\in S}\deg f_i$. This is exact, because the top parts for different $S$ live on different sets of blocks. Normalised inner and outer functions give $s(F,0)=\sum n_i$.
- **Program B** (`prog_b.py`): coefficients by explicit inclusion–exclusion over submasks; Walsh coefficients by the direct sum. Each composite is built as an evaluation tree and its Boolean value is computed at $0$ and at all unit vectors. Its degree is bounded above by the block bound and certified from below by a nonzero top coefficient of $P(t\,y)$ at random integer $y$. On 60 random Boolean points per function, the polynomial agrees with the tree.
- **Red controls, refused by both programs**: $H_9$ flipped at $1^9$; $H_9$ flipped at $e_0$; claim $B_{13}\ge 61$; coordinates 0 and 4 of $H_9$ swapped, which mixes groups A and C and gives degrees 14, 18 and 19 for the three recipes; $h$ flipped at $1^6$; $h$ flipped at $111000$.
- Extra (program A): over the library $(\deg,s)\in\{(1,1),(2,3),(3,6),(4,9),(5,13),(6,18),(7,22)\}$, the best $g\circ g$ composition gives $57$, $63$ and $81$ at degrees $13$, $14$ and $16$. All three are below the new values. The exponents $\log 60/\log 13=1.59627$, $\log 68/\log 14=1.59887$ and $\log 84/\log 16=1.59808$ are below $\log_3 6=1.63093$, so the table entry is unchanged, as stated.

What we did not check: the Lean proof (not compiled); the weight-polytope statement ($\sum w_i^{\log_3 6}\le1$ at every vertex); the MILP and joint-layer result for $(7,23)$; the ablation against `[R2026]`'s $g_8$ and `outerG9Tree`; and whether $58$, $66$ and $83$ were the best earlier values. None of these affects the three bounds.

Re-run: `sh fetch.sh && PY=python3 sh run_all.sh` (pure Python 3, no packages, a few seconds; outputs in `results/`).

Verdict: **REPLAYED** (full for $H_9$'s stated properties, the inequivalence and the bounds $B_{13}\ge60$, $B_{14}\ge68$, $B_{16}\ge84$, checked exactly by two programs; the side remarks listed above were not replayed).

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c37ap743

Prepared with AI assistance (Claude, Anthropic).
