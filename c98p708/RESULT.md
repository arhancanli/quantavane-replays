# 98a: PR #708 (Uyar, 12 Dec 2026), $C_{98} \ge 276992615/177209344 = 1.5630813\ldots$: partial replay

Data: aliuyar1234/verified-math-bounds @ `9b09145`, `176-no-three-in-line/verify_r2.py` (SHA-256 `4cd17a6f…7b9d`, the
value stated in the PR), used as DATA: `extract.py` reads its literal tables `BETA` (29 shape integers) and `UPPER`
(52×52 symmetric density, units 1/65536) with `ast.literal_eval`; it is never executed. Read: the PR text,
R2_PROOF.md §§1, 9-10 and the parts of verify_r2.py holding the tables, `validate()` and `lines()`.

| check | prog_a.py (exact fractions) | prog_b.py (numpy float) |
|---|---|---|
| mass | 276992615/177209344 = 1.563081318104761 (the stated fraction) | integer sum 276992615, same |
| max $w$ | 401731/65536 = 6.1299; tail $a \ge 5$: $\le 1.226$ | - |
| line loads (1,0), (1,-1), (2,-1), (1,1) | 6815577/3407872 = 1.999950995812 (stated value), 851947/425984 = 1.999950702, 1.4214997, 1.0702016; all 15 directions with $a \le 4$ checked | 1.999951, 1.999951, 1.421500 (overlap formula, offsets on a 1/4 grid) |
| $303964/10^6 > 3/\pi^2$ | yes | - |
| risk $= 0.303964\, J(p) \le 49999/50000$, clock $r = S^2 + B(r) D^2$ | not checked | **numerical estimate only**: 1399 roots (1200 random + local search), max risk 0.999823 at (0.80972, 0.00914) |

Self-tests: uniform $w = 1$: mass 1, loads 1, 1, 1, 1/2 in both; $J(\text{centre}) = 3.99970$ (exact 4).
Red controls: $w \times 1.0001$ (load 2.00015) refused by both; claim 1.5631 refused by A; $J$ without the clock cut
(max risk 4.25) and limit 0.999 (sampled 0.99950) refused by B.

Not replayed: the exact earlier-risk enclosure over 472,772 dyadic boxes and the lifting proofs (R2_PROOF.md, Appendix A).
The sampled risk comes within 0.02% of the certified limit, so the certificate is tight there; our estimate cannot prove
the bound and found no root above it.

Re-run: `PY=python3 ./fetch.sh CERTS && PY=python3 sh run_all.sh CERTS/pr708` (about 2 minutes).
