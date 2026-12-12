# 89a: the weighted 7680-block step graphon of PR #697 (11 December 2026), $C_{89a} \le 0.0301388301229196$

$c_4(W) = 1347908690412308066654391025445228768846182874475220525538088850924656102407 /
44723324857499088630017415751205910180002103085636290898536363352672413155328 = 0.0301388301229195017\ldots$
for the certificate of [#697](https://github.com/teorth/optimizationproblems/pull/697), the stated fraction digit for
digit, counted by two separately written exact programs that agree on the integer numerator
$N = \sum_{x_1..x_4} w w w w (\prod_6 P + \prod_6 (D-P))$ (denominator $W_{\rm tot}^4 D^6$).

Fine model (from the certificate's schema): vertex $(a,s)$, $a < 192$, $s < 40$, weight `W_q[a][s]`;
$P((a,s),(b,t)) =$ `F_q[a][k][s][t]` if $b =$ `nb[a][k]`, else $D\cdot$`Cc_r[a][b]` (diagonal included), $D = 2^{24}$.
Both programs split $P = K_c + \Phi$ ($K_c$ the coarse value off the 2496 ordered neighbour pairs, $\Phi$ the $F$
blocks on them; disjoint supports), so $\prod_6 P$ is a sum over the 64 edge sets $E$ carried by $\Phi$.

- `prog_a.py` (A, Python/numpy): the 11 isomorphism types of $E$ (multiplicities 1, 6, 12, 4, 3, 12, 4, 3, 12, 6, 1),
  one hand-derived contraction per type (e.g. empty: $\sum_a \omega_a \operatorname{tr}((\operatorname{diag}(\omega\circ K_c[a]) K_c)^3)$;
  4-cycle: Gram matrices of path blocks $F_{ab}W_bF_{bc}$; $K_4$: the 288 coarse $K_4$s, times 24); float64 arithmetic
  modulo 13 primes below $2^{21}$ (CRT) plus 2 check primes; every sum has fewer than $2^{11}$ terms below $2^{42}$.
- `prog_b.c` + `b_check.py` (B, C): finds the $S_4$ orbits of the 64 masks itself, assigns coarse classes by
  depth-first search (neighbour pairs on $E$, zero $K_c$ factors pruned), and does the fine sum by generic variable
  elimination (minimum degree, conditioning at degree 3); no per-type formula; uint64 modulo 10 primes below
  $2^{29}$ (CRT) plus 1 check prime. It checks the schema itself.
- `brute.py`: three random instances of the same schema (nb graphs $C_9(1,2)$, $2K_4$, $K_5$; $m = 27, 24, 20$),
  numerator by brute force over every 4-tuple of fine vertices with no expansion. A and B match all three exactly.

Only the pull request text, the schema description and the certificate were read; the claimant's verifiers
(`verify_stdlib.py`, `verify_engine1_crt.py`, `test_negative_controls.py`) were neither read nor run.

| item | result |
|---|---|
| certificate | `cert_c89a_k4_ub.json.gz` @ math-optimization-problems/c89a-ramsey-multiplicity-constant `7a90379` (SHA-256 `e4d5bdc7…8222`) |
| schema | 192 classes, 13-regular reciprocal neighbour table (288 coarse $K_4$s, 6912 labelled triangles), `Cc_r` symmetric binary with zero diagonal, all 3,993,600 `F_q` entries in $[0, D]$ and transpose-symmetric, $W_{\rm tot} = 503316504$ |
| A | 15/15 residues match the stated fraction; CRT numerator equals it exactly (294 s) |
| B | 11/11 residues match; CRT numerator equals it exactly (292 s) |
| bound | $c_4(W) = 0.03013883012291950\ldots < 0.0301388301229196$, the stated value |

The step $C_{89a} \le c_4(W)$ (random colourings of blow-ups) is the standard one used by every step-graphon row and
is not part of this replay.

**Red controls**, each refused by both programs: one `F_q` entry and its transpose raised by 1 (that is, $2^{-24}$);
one entry raised on one side only (schema); `W_q[0][0]` and `W_q[1][0]` swapped (same $W_{\rm tot}$); the stated
numerator minus 1.

Reproduce: `./fetch.sh && ./run_all.sh` (Python 3.9+ with numpy, a C compiler; about 25 minutes, under 1.5 GB).
Output: `results/c89p697.txt`. The record there was made on 12 December 2026 in pieces with the same commands, because
the one-command run was stopped twice by a memory watchdog on the shared machine; its header says which piece ran which file.
