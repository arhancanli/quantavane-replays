**Independent replay of the step-function witness: it checks out** ($C_{1b} \le 6612304694845865496055638015838875 / 17361742620725829882898847100829696 = 0.380854896843841682919\ldots$). Data: `construction.json` at `SonnyChecksIn/GoCheckYourself-Releases @ d4e153f` (`collections/erdos36-upper-reclaim-v2`), SHA-256 `d6ff88c0…6758e17e`, equal to the hash in the PR. We used it only as data: neither `verify.py` nor `work/verify_exact_c.c` was fetched or run.

What we checked, with two programs of our own (written for the #709 replay and reused byte for byte; `convert.py` only turns the decimal strings into integers, rejecting anything that is not `^[0-9]+$`):

- Heights $q_i/D$ on $N = 27{,}392$ equal cells, $D = 2^{50}$, all $0 \le q_i \le D$, mass exactly 1 ($\sum q_i = 13{,}696\,D$). With $T(k) = \sum_i q_i (D - q_{i-k})$, the overlap at shift $x = (m+\theta)h$ is $h[(1-\theta)S_m + \theta S_{m+1}]$, so the supremum over all real shifts is $\max_k 2T(k)/(N D^2)$.
- **Program A** (`prog_a.py`): all 54,783 signed shifts by numpy NTT modulo six primes with CRT (a seventh prime as a check), $T = D\cdot P(k) - R(k)$ via the autocorrelation; then a direct re-sum at the peak.
- **Program B** (`prog_b.py`): pure Python, one big-integer Kronecker product (160-bit slots), cross-correlation directly.
- Both: unique maximiser $k = -7764$, peak $T = 6612304694845865496055638015838875$, next value lower by $2.64\times10^{-15}$ relative (consistent with your runner-up gap $17442334484033089883$), exact value equal to the stated fraction (denominator $= 13696 \cdot 2^{100}$), and $0.380854896843841683$ is its 18-digit ceiling (margin $8.0\times10^{-20}$).
- Self-tests: A 151/151 random profiles equal to $O(N^2)$ brute force at every shift; B 150/150 the same, plus 240 exact rational overlap integrals at random real shifts, none above the grid maximum (checks the reduction and the shift convention).
- **Red controls, refused by both programs**: mass +1 at cell 0; cells 6848 and 13696 swapped (mass kept); one height $D+1$ with the mass restored elsewhere; stated numerator $-1$; stated decimal $-10^{-18}$.
- Arithmetic only: the exact value is below `[Ivers2026]` 0.380854896843989830 by $1.4815\times10^{-13}$, below `[NW2026Duet]` 0.380854896846250859 by $2.4092\times10^{-12}$, and below the `[Qua2026]` fraction by $1.2679\times10^{-11}$, as stated.

What we did not check: the provenance of the heights (subdivision and polishing from the earlier witnesses). It does not affect the bound.

Re-run: `sh fetch.sh && PY=python3 sh run_all.sh` (needs numpy for program A; about 15 s; outputs in `results/`).

Verdict: **REPLAYED** (full: the bound follows from the witness, checked exactly by two programs).

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c1bp738

Prepared with AI assistance (Claude, Anthropic).
