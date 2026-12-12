# 1a: the 8,388,608-cell step function of PR #692 (11 December 2026)

$C_{1a} \le 1.502664613334429\ldots$ ([#692](https://github.com/teorth/optimizationproblems/pull/692)), replayed by two
separately written exact programs that agree on every number:

- `c1a692_a.py` (A): number-theoretic transform (numpy) modulo four primes $c \cdot 2^m + 1 < 2^{32}$ (Miller-Rabin
  checked at run time), whose product exceeds $2\sum_i w_i^2 \ge 2\max_k \lvert c_k\rvert$ (Cauchy-Schwarz); Garner
  reconstruction; floating point only to shortlist knots, every shortlisted knot then evaluated exactly, and the
  deciding knot summed again term by term in Python integers.
- `c1a692_b.py` (B): a base-10 Kronecker squaring with Python's `decimal` module, block by block (no primes, no transform, no floats
  in the decision); exact maximum over all knots; checks $\sum_k c_k = S^2$ and re-sums the deciding knot directly.

Only `SPEC.md` (definition and witness format) and the witness were read; the source repository's verifiers were
neither read nor run.

Both programs are the second, memory-lean versions of 12 December 2026 (same mathematics: A keeps residues as
uint32 and reconstructs in slices; B squares block by block, $2^{21}$ heights per block, and adds the slot values in
exact base-$10^{18}$ limbs). Before the run they were checked against a brute-force $O(N^2)$ autoconvolution on small
random witnesses (1a and 1d, one and several blocks, both red controls): 16/16. The recorded run was made one piece at
a time (main, control 1, control 2; A then B) and `results/` is assembled in `run_all.sh`'s format; peak memory
of any one program below 3.3 GB.

| item | result |
|---|---|
| witness | math-optimization-problems/c1a-sidon-autocorrelation @ `6e48666`, `upper-bound-exact/certificate/witness_c1a_N8388608.i64le.gz`, SHA-256 `e49b06c9…e006` (raw `1c882723…d53a`) |
| cells | $N = 8{,}388{,}608$ little-endian int64 heights on $[-1/4, 1/4]$, all $\ge 0$; $S = \sum w_i = 367588625116044119002$ |
| maximum | $\max_k c_k = 12102254763192348836874467757729634$, $c_k = \sum_{i+j=k} w_i w_j$, attained at $k = 9384959$ |
| exact value | $2N \max_k c_k / S^2 = 2985913856604513029170466330242143223808/1987079372275053254412196206690446139353 = 1.5026646133344291176\ldots$, the stated fraction |

Why the knots suffice: $f*f$ is piecewise linear with knot values proportional to $c_k$, so its supremum is
$2N\max_k c_k/S^2 \cdot (\int f)^2$.

**Red controls**, each refused by both programs: entry 4692479 plus $10^{15}$ (the bound rises above the claim); the
stated fraction with numerator minus one (a claim just below the exact value).

Reproduce: `./fetch.sh && ./run_all.sh` (Python 3.9+ with numpy; about 10 minutes, under 3.5 GB). Output: `results/c1a692.txt`.
