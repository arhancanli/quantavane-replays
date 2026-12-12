# 10c: PR #668 (Lluis Eriksson, 11 Dec 2026), $C_{10c} \le 1423/500 = 2.846$: replay of the computer-assisted part

Source read: the paper and programs in `lluiseriksson/spencer-c10c-coupled-pde @ 2ca392b` (read as text; its verifiers and its
Lean files were NOT run). PR head `f258a5e`.

**What was replayed.** The analytic framework (Lemmas 2.1 and 2.2, the minimiser of Prop. 2.3, the Karamata step) was read and
checked by hand. From it we re-derived the residual of the coupled row potential $H(a,b)$ ourselves (no computer algebra):
$R/(ab) = H_a\varepsilon^+/b + H_b\varepsilon^-/a + H_a p_2^+(Q-c_a)/Q + H_b p_2^-(Q-c_b)/Q + E_2/(ab) - (1-H)(H_{aa}\,a/b\,(p_1^+)^2 + H_{bb}\,b/a\,(p_1^-)^2 - 2H_{ab}p_1^+p_1^-)$,
with $\varepsilon$ = the 1D residual divided by $\varphi$ $= wP/(D^3x^2)$ (the paper's $P_{1D}$, re-derived), and checked the
formulas against finite differences. Two separately written interval programs then certify the sign conditions and the
per-$n$ bounds.

| | prog_a.py (exact `Fraction`s, ~100-bit outward rounding, own exp, adaptive quadtree, Bernstein bounds; 8 workers) | prog_b.py (numpy float64 with `nextafter` outward rounding, libm exp certified by an exact Taylor bound, uniform 1/64 grid + 4-way refinement, Sturm sequences) |
|---|---|---|
| self-tests | 33/33 | 20/20 |
| 1D conditions ($\hat\psi>0$, $P\ge0$, tail) | 9,779 cells, min $\hat\psi$ 0.1181, min $P$ 2.08e-7 | 10,765 cells, 0 unresolved |
| 2D cells | 46,277 + 33 ($H\ge1$) + 524 (region I), 0 fails | 492,852 + 683 ($H\ge1$), 0 unresolved; FT 935/935; TT $\kappa = 0.248$; region I 36,465/36,465 + tail 39/39 |
| $\max_n D_n$ | 2.84552305 at $n=69$ ($9\le n\le1499$; paper 2.845523 at 69) | 2.8455257 at $n=69$ ($9\le n\le2999$) |
| tail bound | 2.8313 | 2.8287 |
| $E$ (all $n$) / $E$ (asymptotic) | 0.3814127 / 1.10717 | 0.3814349 / 1.10719 |
| limsup | 2.79353328 (= paper) | 2.79353 |
| verdict | RESULT A PASS THM2 PASS (158 s) | RESULT B PASS THM2 PASS (294 s) |

THM1 = every $n$ has $D_n \le 1423/500$; THM2 = the asymptotic statement. Note: the first B run had one coarse tail box
(599/935, a design gap in B, not in the paper); B now cuts the tail as pieces 16..64 by 1, dyadic to $2^{30}$, and $[2^{30},\infty)$.

**Red controls, REFUSED by both programs:** target 1422/500; $\gamma \times 1.01$; $c_3 = 1$; $d_1 = 13/25$.
Logs: results/a_red_*.txt, results/b_red_*.txt. B red d1 (d_1 = 13/25): NO VERDICT. B never reached a RESULT line: first run (09:17) ended after 36+ min with an empty log; a foreground rerun (12 Dec 10:0x) was stopped by a 450 s alarm inside the 1D cover stage (the full main run takes 294 s). A refused it.

**Not covered:** Section 2's lemmas are checked by hand only, not formalised; the authors' Lean files and verifiers were not
run; Theorems 3 and 4 were not replayed.

Re-run: `PY=python3 sh run_all.sh` (needs numpy for prog_b; A ~3 min on 8 cores, B ~5 min on one core; outputs in results/).
