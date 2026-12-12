# 5b: PR #706 (Iqbal, 11 Dec 2026), $C_{5b} \ge 7/13$: small-case check (partial; not a replay of the proof)

The pinned bundle (abdulrahimiqbal/rsi-library @ `75472ac`) returned HTTP 404 on 12 Dec 2026, so the paper, the Lean
files and `verify_typeIII.py` were not read. Class $\mathcal K$ as in the PR: linear 3-uniform, $F_7$-free, no nonempty
3-regular subhypergraph, where $F_7$ = AG(2,3) minus two points = $\{012, 034, 056, 135, 246\}$ (definition read in
[OPL26] `Lab/HenningYeo/Basic.lean` @ `83a4440`, `F7Free`; the Fano plane is 3-regular, so it is excluded anyway).

| check | prog_a.py (bitmasks, brute-force $\tau$) | prog_b.py (tuples, branching $\tau$, union-find) |
|---|---|---|
| every linear 3-graph with vertex set exactly $[v]$, $v \le 8$ | $v = 3,5,6,7,8$: 1, 15, 160, 4125, 193200 graphs; in $\mathcal K$: 1, 15, 160, 3675, 155400 | identical |
| $13\tau \le 3n + 3m + c$ on $\mathcal K$ | no violation; equality only for 1 edge and 2 disjoint edges; max excess $-1$ at $v = 7, 8$ | identical |
| every $(4,5)$-set $A \subseteq [0,42)$ with $\min A = 0$ | 1,159,028 sets; $H_A \in \mathcal K$ and $m \le n - 2c$ for all; $\min(6n - 5c - 13\tau) = 0$; $\min(13h - 7\lvert A\rvert) = 5$ | identical |
| smallest $h$ for $\lvert A\rvert = 6..9$ | $4, 5, 5, 6$ = the page's $f(6..9)$ | identical |
| random search, not exhaustive: 40 random maximal $\mathcal K$-graphs on 9-13 vertices, every prefix | max excess $0$ | - |

Self-tests: Fano is 3-regular with $\tau = 3$; $F_7$ is found, is not 3-regular, $\tau(F_7) = 3$; $\{0,1,2,3\}$ is not a $(4,5)$-set.
Red controls, refused by both: coefficient 14 (single edge fails); without $+c$ (single edge fails); without the
$F_7$-free condition: the 420 labelled copies of $F_7$ violate ($13 \cdot 3 = 39 > 37$), so the hypothesis is needed.

**Not covered:** the minimal-counterexample proof of $13\tau \le 3n+3m+c$ for all of $\mathcal K$ (Claims 4.1-4.6,
Type-A branch, the 816-graph Type-III table), the Lean 4 formalisation, and the Ma–Tang input for large sets. This is
a falsification test on small cases, consistent with the claim; it proves nothing beyond them.

Re-run: `PY=python3 sh run_all.sh` (about 2 minutes).
