# 98a: PR #704 (Prellberg, 11 Dec 2026), $C_{98} > 1.56010135$: partial replay

Data: ThomasPrellberg/no-three-in-line-wavefront-certificate @ `4484667`, `baseline/h.in` (SHA-256 `ab4cb687…0ec5`),
`baseline/t.in` (`004c26ed…2df2`), `baseline/certificate.txt` (`5c732fcf…2a29`). Read: the note Sweep.pdf (Sweep.tex) and
`baseline/lines.py`; `release.cpp` and `verify.py` were neither read nor run.

| check | prog_a.py (exact fractions) | prog_b.py (numpy float + decimal) |
|---|---|---|
| mass $M$ | 12480795587/8000000000 = 1.560099448375 | integer sum 24961591174, same $M$ |
| zero cells, max $H$ | 31, 5.566111 | 31 |
| line loads (1,0), (1,-1), (1,1), (2,-1), (2,1) | 797520093/400000000 = 1.9938002325, 1.993799865, 1.054873555, 1.30027984625, 0.72229886875 (= the note's table) | 1.993800, 1.993800, 1.054874, 1.300280, 0.722299 (sampled lines) |
| $a \ge 3$ | $\le B/3 = 1.8554$; (3,±1), (3,±2) computed: $\le 0.8792$ | - |
| $A < 2$; $2M/A$ > claim | yes; yes | yes |
| $M\pi/\sqrt{3K}$, $K = 3.28986$ | 1.560101376932371 > 1.56010135 (π to 40 digits) | 1.560101376932371170 (π by AGM, 60 digits) |
| $J(p) \le K$ | not checked | **numerical estimate only**: 1864 roots (3×3 in each of the 200 cells with the largest certificate diagnostic + 64 random), max 3.270656 at (0.22083, 0.37083), mean 3.234 |

Self-tests: uniform $H = 1$ gives $M = 1$ and loads 1, 1, 1, 1/2, 1/2 in both, and $J(\text{centre}) = 3.99970$ (exact 4).
Red controls, refused by both: $H \times 1.004$ (load 2.0018); claim 1.5602; $K = 3.2899$ ($M\pi/\sqrt{3K} = 1.5600919$).
Refused by B: $J$ without the clock cut (max 14.79).

Not replayed: the angular enclosure $J(p) \le 3.28986$ for every root (Secs. 3-4 of the note, `release.cpp`), and
Theorem 2 of arXiv:2612.12629 (the ordered-sweep lifting). Our sampled $J$ cannot prove the bound; it found no root
above $K$.

Re-run: `./fetch.sh CERTS && PY=python3 sh run_all.sh CERTS/pr704` (about 4 minutes; output results/c98p704.txt).
