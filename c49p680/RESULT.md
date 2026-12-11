# 49a: the 54-point family of PR #680 (Sparks, 11 December 2026), Roehrig's block with 31 products removed and 30 added

$C_{49} > 1.5678684781350837082$ ([#680](https://github.com/teorth/optimizationproblems/pull/680)): the finite family
and the growth rate replayed by two separately written exact programs that agree on every number.

- `family_a.py` (A, Python): reads Roehrig's `c49.json` (pendant families and 459 products, each a left and a right
  union of boxes $\{m\} \times D_i \times D_j$ on a core block and two 10-point pendant blocks) and Sparks' `delta.json`.
  For every pair of box labels it computes the achievable relations (equal / proper subset / proper superset) per
  block, and for every ordered triple the achievable separation patterns of triples with equal pairwise
  intersections, using that $z$ completes $(x, y)$ exactly when $z \cap (x \cup y) = x \cap y$; blocks are independent
  inside a box and halves inside a product, so relations combine blockwise and patterns by OR. Then every pair and
  every multiset of three products, by bit-plane products over the box labels.
- `family_b.mjs` (B, JavaScript): the same statement, written separately: relations and patterns by brute force over
  every member pair and triple of each block (explicit test $x \cap y = x \cap z = y \cap z$), typed-array loops,
  counts in BigInt.
- `rate_check.py`: from the four port counts, the Perron root $\lambda$ of $M = \begin{pmatrix} b & a \\ d & c\end{pmatrix}$
  (a chain of $k$ blocks glued at opposite port bits has $\mathbf 1^T M^{k-1} v$ members on $52k+2$ points,
  $v = (a+b, c+d)$), checked by exact rationals and by an integer square-root bracket.

Only the README of the source folder and the two data files were read; `verify.cjs` was neither read nor run.

| item | result |
|---|---|
| data | `c49.json` @ AndreRoehrig/optimization-constants-certificates `812a0aa` (SHA-256 `f7b72bce…87b4`); `delta.json` @ zpsparks2026/optimizationproblems `299d5c0` (SHA-256 `9b0d2626…b769`) |
| family | 458 products (327 left and 323 right box labels); every core mask avoids the deleted edges; boxes in a half pairwise disjoint |
| pairs | all 105,111 pairs of products (with repetition): no proper containment, no member in two products |
| triples | all 16,117,020 multisets of three products: no three distinct members with equal pairwise intersections |
| counts | by (left port, right port) = 00, 01, 10, 11: $(4397947596, 7212127346, 7211954490, 11504691990)$, sum $30{,}326{,}721{,}422$, as stated |
| rate | $\lambda^{1/52} \ge 1.567868478135083708215\ldots > 1.5678684781350837082$ (stated) $> 1.567868436047630$ (previous), both methods |

The step from the chain to the capacity (gluing at opposite port bits keeps an antichain without 3-sunflowers, and
products of such families keep the property) is the standard one of Deuber, Erdős, Gunderson, Kostochka and Meyer,
as for the earlier blocks; it is not re-checked by a program.

**Red controls**, each refused by both programs: product 7 repeated; a pendant member added that contains another;
a left box with empty core and empty pendants added to product 0.

Reproduce: `./fetch.sh && ./run_all.sh` (Python 3.9+ with numpy, node 18+; a few minutes). Output: `results/c49p680.txt`.
