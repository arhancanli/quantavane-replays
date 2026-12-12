# 1d: the 13,107,200-cell step function of PR #694 (11 December 2026)

$C_{1d} \le 1.451299567137481\ldots$ ([#694](https://github.com/teorth/optimizationproblems/pull/694)), replayed by two
separately written exact programs that agree on every number:

- `c1d694_a.py` (A): number-theoretic transform (numpy) modulo four primes $c \cdot 2^m + 1 < 2^{32}$ (Miller-Rabin
  checked at run time), product above $2\sum_i w_i^2 \ge 2\max_k \lvert c_k\rvert$; Garner reconstruction of signed
  values; floating point only to shortlist knots (11,999,644 shortlisted, since $f*f$ is nearly flat), each evaluated
  exactly; the deciding knot summed again term by term.
- `c1d694_b.py` (B): a base-10 Kronecker squaring with Python's `decimal` module, block by block, signed heights as positive minus
  negative part with an offset per slot so no slot borrows; exact maximum and minimum over all knots; checks
  $\sum_k c_k = S^2$.

Only `SPEC.md` and the witness were read; the source repository's verifiers were neither read nor run.

Both programs are the second, memory-lean versions of 12 December 2026 (same mathematics: A keeps residues as
uint32 and reconstructs in slices; B squares block by block, $2^{21}$ heights per block, and adds the slot values in
exact base-$10^{18}$ limbs). Before the run they were checked against a brute-force $O(N^2)$ autoconvolution on small
random witnesses (1a and 1d, one and several blocks, both red controls): 16/16. The recorded run was made one piece at
a time (main, control 1, control 2; A then B) and `results/` is assembled in `run_all.sh`'s format; peak memory
of any one program below 3.3 GB.

| item | result |
|---|---|
| witness | math-optimization-problems/c1d-signed-autocorrelation @ `c86fb57`, `upper-bound-exact/certificate/witness_c1d_N13107200.i64le.gz`, SHA-256 `57880d6d…21f5` (raw `962f621a…6e75`) |
| cells | $N = 13{,}107{,}200$ little-endian int64 heights on $[-1/4, 1/4]$ (signed); $S = \sum w_i = 224818210567584263225$ |
| maximum | $\max_k \lvert c_k\rvert = 2798208794858941200555684614166915$ at $k = 3817004$, where $c_k > 0$ |
| exact value | $2N \max_k \lvert c_k\rvert / S^2 = 586826917055601825662775509996937412608/404345822422485251895828402885328699205 = 1.4512995671374815453\ldots$, the stated fraction |

**Red controls**, each refused by both programs: entry 1908502 plus $10^{15}$; the stated fraction with numerator minus one.

Reproduce: `./fetch.sh && ./run_all.sh` (Python 3.9+ with numpy; about 20 minutes, under 3.5 GB). Output: `results/c1d694.txt`.
