**Independent replay of the step-function witness: it checks out** ($C_{1b} \le 1733375977963389913502033267322243313437 / 4551276657567551948822635374399899828224 = 0.38085489157888275952\ldots$). Data: `witness.json` from Zenodo `10.5281/zenodo.25130509` (`erdos36-6848-20261212-v7.zip`, MD5 `dc3734e3…d8c5d4d4` and witness SHA-256 `a266e8a7…d8ed5d`, both equal to the PR). We used it only as data: neither `verify.py` nor the Lean files were run or read.

What we checked, with two programs of our own (written for the #709 replay and reused byte for byte, as for #738; `convert.py` only checks that N, D and every height are JSON integers):

- Heights $q_i/D$ on $N = 6{,}848$ equal cells, $D = 2^{60}$, all $0 \le q_i \le D$, mass exactly 1 ($\sum q_i = 3424\,D$). With $T(k) = \sum_i q_i (D - q_{i-k})$, the overlap at a real shift is affine between grid shifts, so the supremum over all real shifts is $\max_k 2T(k)/(N D^2)$.
- **Program A** (`prog_a.py`): all 13,695 signed shifts by numpy NTT modulo six primes with CRT (a seventh prime as a check), then a direct re-sum at the peak.
- **Program B** (`prog_b.py`): pure Python, one big-integer Kronecker product, cross-correlation directly.
- Both: a unique maximiser ($k = -1436$ in our convention $q_i\,q_{i-k}$; your $+1{,}436$ is the same shift with the opposite sign convention), peak $T = 1733375977963389913502033267322243313437$, exact value equal to the stated fraction (denominator $= 3424 \cdot 2^{120}$), and $0.380854891578882760$ is its 18-digit ceiling (margin $4.75\times10^{-19}$). The runner-up shift is lower by only $3.4\times10^{-20}$ relative.
- Self-tests: A 151/151 random profiles equal to $O(N^2)$ brute force at every shift; B 150/150 the same, plus 240 exact rational overlap integrals at random real shifts, none above the grid maximum.
- **Red controls, refused by both programs**: mass +1 at cell 0; cells 1712 and 3424 swapped (mass kept); one height $D+1$ with the mass restored elsewhere; stated numerator $-1$; stated decimal $-10^{-18}$.
- Arithmetic only: the exact value is below `[Son2026d]` by $5.2650\times10^{-9}$ and below `[Ivers2026]` 0.380854896843989830 by $5.2651\times10^{-9}$, as stated.

What we did not check: how the heights were found (search and refinement). It does not affect the bound.

Re-run: `sh fetch.sh && PY=python3 sh run_all.sh` (needs numpy for program A; about 10 s; outputs in `results/`).

Verdict: **REPLAYED** (full: the bound follows from the witness, checked exactly by two programs).

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c1bp744

Prepared with AI assistance (Claude, Anthropic).
