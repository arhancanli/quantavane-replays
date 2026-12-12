# 33a: PR #699 (Iqbal, 11 Dec 2026), $A(2) \ge 49152/154187 = 0.318781739\ldots$: partial replay

The pinned bundle (abdulrahimiqbal/rsi-library @ `36e4d80`, `examples/ihara_33a`) returned HTTP 404 on 12 Dec 2026
(repository not public), so no file of it was read. Checked from the PR text alone:

| check | prog_a.py (poly-basis GF(2^r), direct count) | prog_b.py (log tables, other moduli, trace count) |
|---|---|---|
| base curve $y^2 + (x^3+x+1)y = x^2+x$ over $\mathbb F_2$ | smooth at the roots of $h$; $N_1..N_8 = 6,6,9,10,36,87,90,274$ | $N_1..N_{10} = 6,6,9,10,36,87,90,274,513,1086$ |
| genus-2 $L$-polynomial from $N_1, N_2$ | predicts $N_3..N_{10}$, equal to both counts | - |
| places of degree 1..5 | $6, 0, 1, 1, 6$: maximal ($N_1 = 6$), unique $P_3$, unique $P_4$, six of degree 5 | same |
| conductor histogram $\{(4,0){:}1,(2,2){:}3,(4,2){:}27\}$ | 31 characters, $\sum\deg\mathfrak f_\chi = 594$, $g(k) = 330$ | $2g = 660$ |
| $d = 1-192+1+274$, $A = 84+191+21+36+26\cdot55$ | $84$, $1762$ | same |
| Corollary-5.5 value | $192/(329+357/64+255/32+66495/256) = 49152/154187 = 0.31878173905711893$ | same fraction |
| gain over [Feng2026-33a], [MXX2026] | $+0.000982835265$, $+0.001002161787$ | positive |

Red controls, refused by both: $66494$ for $66495$; 26 characters of type $(4,2)$.
Here $274 = 3\cdot2 + 8\cdot1 + 26\cdot10$ is our reading ($n_\mathfrak p = \deg\mathfrak p\cdot\lceil(\nu-1)/2\rceil$), not checked against [MXX2026].

**Not replayed:** the extension $k$ itself (the $U_i, V_i$ are in the unavailable bundle), the conductor histogram,
$|T_k| = 192$, the witness identity $u^2 + xw^2 = w$ and the valuations, the choice of $S$, $P_G(21/881) \le -1/881$, and
the application of [MXX2026, Thms 3.2, 4.2, Prop. 5.1, Cor. 5.5]; the Lean file. Arithmetic and base-curve facts only.

Re-run: `PY=python3 sh run_all.sh` (seconds).
