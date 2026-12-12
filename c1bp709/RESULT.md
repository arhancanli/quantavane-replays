# 1b: PR #709 (Devin Wright / NIGHTFALL, 11 Dec 2026), $C_{1b} \le 0.380854896846250859^*$: full replay

Witness: `d3lefts/d3lefts @ 5e8f997`, `research/erdos-minimum-overlap/2026-12-11/construction.json`,
SHA-256 `8effad3e…d7991e8` (= README of the bundle). Data only: the bundle's `verify.py` was never run or imported.

**Claim replayed.** Heights $H_i/D$ on $N = 54{,}784$ equal cells of $[-1,1]$, $D = 2^{64}$; $g = 1-f$ on $[-1,1]$,
both zero outside. Then $\sup_x \int f(t)g(x+t)\,dt = \max_k 2T(k)/(ND^2)$ with $T(k) = \sum_i H_i(D - H_{i-k})$ over valid
pairs (the overlap is affine between grid shifts: for $x = (m+\theta)h$ the integral is $h[(1-\theta)S_m + \theta S_{m+1}]$).

| check | prog_a.py (numpy NTT mod 6 primes + CRT, 7th prime check; $T = D\cdot P(k) - R(k)$ via autocorrelation) | prog_b.py (pure Python, one big-integer product, 160-bit hex slots; cross-correlation directly) |
|---|---|---|
| $0 \le H_i \le D$, mass $2\sum H_i = ND$ | yes, exact | yes, exact |
| all 109,567 signed shifts | computed exactly | computed exactly |
| maximiser | unique, $k = -9944$ (next value lower by $1.1\times10^{-15}$ relative) | unique, $k = -9944$ |
| peak $T$ (direct re-sum too) | 3549954051966237470849502470419086492884483 | same |
| exact value | 3549954051966237470849502470419086492884483 / 9321014594698346391188757246770994848202752 = 0.38085489684625084550… | same fraction |
| stated fraction / stated decimal | equal / 0.380854896846250859 is the 18-digit ceiling | equal / decimal ≥ value (margin 3.1e-19) |

Self-tests: A 151/151 random profiles (N ≤ 60 and N = 2500, D ∈ {1, 7, 2^8, 2^64}) equal to O(N²) brute force at every shift;
B 150/150 the same, plus 240 exact `Fraction` integrals of the overlap at random real shifts $x \in [-4,4]$, none above the
grid maximum and equal to the grid value at grid points (checks the reduction and the shift convention).
Red controls, REFUSED by both: mass +1 at cell 0; cells 100 and 30000 swapped (mass kept); one height $D+1$ (mass restored);
stated numerator −1; stated decimal −1e-18.

Also: improvement over [Qua2026]'s exact fraction 98531018124013948604279905/258710125397530643387121664 is 1.02694e-11 (arithmetic only).
Note: the PR body says "unique maximum at k = −994"; the bundle README, the page text and both programs say k = −9944 (typo in the body).

**Not replayed:** the provenance claim (that the heights come from the Arena JSON a91f3723… by binary64 conversion and one
mass correction at index 5680). It does not affect the bound.

Re-run: `sh fetch.sh && PY=python3 sh run_all.sh` (needs numpy for prog_a; ~15 s; outputs in results/).
