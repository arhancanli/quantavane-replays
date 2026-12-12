> Working note of 12 Dec 2026 (statement and proof of Lemma split-levels). Its STATUS line and plan predate the two certified runs; the certified result and its conditions are in README.md.

# BHH 12-l: the neighbour-split gap term (D3 step 46, 12 Dec 2026). STATUS: statement + proof + MODEL gain; NOT certified.

Holder: ozgunbaris v1.2, B5(0.54, -0.08) = 0.665627283866 (exact recombination of their logged doubles), of which the gap term
1/2 E^o[A(o)] enters with coefficient 1 (Theorem B5: B4 = B3 + 1/2 E^o[A(o)], B5 = B4 + Mbar + W). Their certified gap value
Aval = 0.0005335768; simulation of the true value 0.00436 (ours: 0.004379 / 0.004375, two tori n = 10^6).
Every other term of B5 (J, T, T2, T3, Mbar, W) is TAKEN FROM THE PAPER. Of those we reproduced only J2 (exact) and the d3 J
cells (step 45). Our own two programs for the gap sum do not exist yet.

## Intuition
- f(xi) = E^o[(1 - N_xi/2)_+] = P(N_xi = 0) + 1/2 P(N_xi = 1), N_xi = number of points with gap z(o,x) < xi.
- The holder's Lemma levels(c) replaces E[(1 - N/2)_+ ; C] by (P(C) - 1/2 E[N; C])_+ on cells C of (d1, d2, d3)(o). It is exact on a
  cell iff N <= 2 a.s. there or N >= 2 a.s. there. It loses 88 % because in the cells that matter (o isolated, three neighbours at
  nearly equal distance ~1: top cells d1 in [0.94, 1), d2 in [1, 1.06), d3 in [1.06, 1.13)) N is a sum of three Bernoullis, one per
  near neighbour p_k, each decided by d3(p_k), which the cell does not see. N in {0..3} spread out -> Jensen loss.
- Fix: refine each cell, level by level, by the events E_k(xi) = {z(o, p_k) < xi} (p_k = k-th nearest point of o). Lemma
  levels(c) allows ANY finite disjoint family, also one that depends on xi. On the atom where the decided neighbours are
  known, N = (number of decided-small) + N_rest, and N_rest is again <= 2 almost surely in the useful atoms.
- Extremal example: three neighbours at distance 1 with d3(p_k) straddling the threshold (1 - c - xi)/kappa - d3(o). Without
  the split the cell mean is N ~ 1.5 and the cell gives 0.25 P(C); with it the atom "no p_k small" gives P(atom) exactly.
- Units: f is a probability, the level integral has units of length; gain measured in the same units as B5.
- Hypothesis doing the work: the pairs (o, p_k) are where the gap is decided; d3(p_k) is the missing coordinate.

## Statement (Lemma split-levels; proof = Lemma levels(c) of the paper applied to a refined family)
Let 0 < kappa < 1, c < 0, xi > 0. For a holder cell C and S subset {1,2,3}, for every sign vector e in {0,1}^S let
C^e = C intersect { 1{z(o,p_k) < xi} = e_k for k in S } and |e| = sum e_k. Then
  f(xi) >= sum_C sum_{e : |e| <= 1} (P^o(C^e) - 1/2 E^o[N_xi ; C^e])_+ ,
and, writing N_xi = |e| + N^S_xi on C^e (N^S = points other than p_k, k in S, with gap < xi),
  P^o(C^e) - 1/2 E^o[N_xi ; C^e] = (1 - |e|/2) P^o(C^e) - 1/2 E^o[N^S_xi ; C^e].
Proof. The events C^e (all C, all e) are pairwise disjoint, so Lemma levels(c) applies; atoms with |e| >= 2 have N_xi >= 2 and are
dropped (each term (.)_+ >= 0, and Lemma levels(c) holds for any subfamily). The identity is N_xi = |e| + N^S_xi on C^e. QED.
Then 1/2 E^o[A(o)] >= sum_j (xi_j - xi_{j-1}) [that right side at xi_j] (Lemma levels(b)), and any lower bounds
P_low(C^e) <= P(C^e), upper bounds Nbar(C^e) >= E[N^S; C^e] keep the inequality.

Using their certified total without recomputing all 5,876 cells (valid because Aval is a sum of nonnegative cell terms each at most
the true (P(C) - 1/2 E[N;C])_+, and a cell they skipped contributed 0):
  1/2 E[A] >= Aval - sum_j dxi_j sum_{C in R} (P_up(C) - 1/2 N_low(C))_+ + sum_j dxi_j sum_{C in R} sum_{|e|<=1} new_C^e ,
for any set R of refined cells (P_up, N_low: our own two-point upper/lower bounds; N_low by the displacement of Prop gapcells
in the opposite direction).

## Palm formulas needed (Mecke, eq. (mecke) of the paper)
S = {1}: (i) P(C^e) = int_{a<|p|<=a'} P^{o,p}(B(o,|p|) empty of P, d2/d3 ring conditions of C, d3(o) + d3(p) >< (|p|-c-xi)/kappa) dp:
TWO centres (o-rings and B(p,t)), the holder's Lemma Gform with u -> p and r1 = |p| forced; per sigma-bin of d3(o) the threshold
t = (|p|-c-xi)/kappa - sigma brackets the event both ways.
(ii) E[N^{1}; C^e] = int dp int du P^{o,p,u}(p nearest of o, C, 1{z(o,p)<xi} = e, z(o,u) < xi): THREE centres. Poisson counts in the
atoms of {B(o,r), B(o,r2), B(o,r3)} x B(p,t) x B(u,tau) (16 atoms); constraints: #B(o,r) = 0; d2, d3 ring counts include p (r <= r_k) and
u (rho <= r_k); d3(p) > t iff #(P u {o,u}) in B(p,t) <= 2 (o in iff r <= t, u in iff |u-p| <= t); d3(u) > tau iff
#(P u {o,p}) in B(u,tau) <= 2. Areas: triple intersections B(o,R) n B(p,t) n B(u,tau) (circular-arc polygon). "d3(p) <= t" =
complement, so P(X, d3(p) <= t) = P(X) - P(X, d3(p) > t) keeps nonnegative polynomials in the areas (directed rounding as in the
paper's Gform remark). Bins: p radius bin h, u in (rho, phi)-bins; displacement delta = h + rho dphi moves d3(u), d3(p), |u-p| by <= delta;
straddled memberships of u in B(p,t) and of p in B(u,tau) take the worst case for the direction of the bound.

## MODEL (Monte Carlo; not a bound) okb_model/gapsplit_mc.py, logs gapsplit_mc_s46.log (n = 10^6, seed 11), _small.log (2e5, seed 7)
split-sample (signs chosen on the other torus: biased DOWN) / in-sample (biased UP), holder levels:
  H (holder cells)            0.000526 / 0.000625   (their certified 0.0005336; their MC 0.00048-0.00056)
  S1   = H x E1               0.001145 / 0.001264   gain +0.00062 -> B5 ~ 0.66625 (MODEL)
  S12  = H x E1 x E2          0.003074 / 0.003252   gain +0.00255 -> B5 ~ 0.66817 (MODEL)
  S123 = H x E1 x E2 x E3     0.003839 / 0.004004   gain +0.00331 -> B5 ~ 0.66894 (MODEL)
  exact right-Riemann sum of the true f on their levels 0.004311 (level loss only 1.5 %).
  Gain by level band (S1, S12): xi <= 1/32: +0.00025, +0.00129; 1/32..1/8: +0.00031, +0.00113; > 1/8: +0.00005, +0.00013.
  Gain concentration: S1 90 % in 164 of 5,866 cells (99 %: 301); S12 90 % in 830 cells.
  Step 45's binned "+d3(p1)" scheme (0.000500 split) was the wrong refinement: the cut must sit at the xi-dependent threshold.

## Plan to certify (next steps, in order)
1. Two-point programs (A: C directed rounding; B: Python fractions / mpmath intervals) for (i) and for the holder cell values
   P_up(C), N_low(C), on the top-301 cells; reproduce their per-level H values for those cells vs MC.
2. Three-point program A for (ii) with S = {1}, top 164 cells, levels <= 1/8 at step 2^-8 (coarser than theirs: model loss to be
   measured), sigma-bins 1/64; float prototype first, timed; then B (separate code, exact rational areas or interval arcs).
3. S = {1,2} (four centres) only after S = {1} is certified: it is the big lever (+0.0025 MODEL).
Any certified gain > 0 gives B5 > 0.665627 (gap term is additive with coefficient 1).

## D3 step 47 (2026-12-12 19:1x +0400): programs A and B BUILT (okb_cert/split/), matched-grid A=B, reds caught; A-only gain on 9 cells
- Exact-reference refinement (the key repair of s47): one-sided reference points make the radial bin slack FREE because 1/kappa > 1
  (paper's Prop gapcells trick): P0 lower bound with p-hat at the bin BOTTOM, threshold t(l, xi, sigma_i); N_low with u-hat at the
  bin TOP, tau(l+h, xi, sigma_{i-1}); 3-point upper bound with p-hat at the TOP (Dp radius t(l+h3, xi_lo, sigma_{i-1}), NO u slack:
  u's membership in Dp is decided by dmin(bins)), u-hat at radius m (Du radius tau(m, xi_hi, sigma_i) - (m+hu) dphi/2, NO p slack:
  p's membership in Du by dmax(bins)). u radial bins aligned with the sigma bins inside B(o, s'). First version (central points,
  Lipschitz slack 0.2) gave Nup 6.5x the MC value and gain 0; repaired version Nup 1.2-1.4x MC.
- Pair-wise replacement (valid by Lemma levels(b),(c): each cell's f_C is nonincreasing, so cells and levels can be replaced one
  pair (C, j) at a time): 1/2 E[A] >= Aval + sum over chosen (C,j) of dxi_j (P0low - Nup/2 - U), U = (P(C) - N_low/2)_+ >= holder h_Cj.
- Checks: P(C) = 1.5505497408e-03 in A, B and the s46 closed form; P0low A 3.1406e-4 / float formula 3.166e-4 (99.2 %) at xi = 1/64.
  Matched grid (hp 2^-9, h3 2^-8, hs 2^-6, nphi 8, gw 2^-6): A vs B P0low 3.117314e-4 / 3.117579e-4, Nup 1.075341e-3 / 1.075249e-3
  (rel 8.5e-5; A is the more conservative in both directions, from its a-priori area widening). Reds (m_a1/m_a2 vs m_b0):
  red 1 (level shifted one bin) P0 +0.87 % / +2.1 %, red 2 (sigma_i -> sigma_(i-1), flipped inequality) +0.94 % / +1.1 %: both
  outside the 3e-4 A-B tolerance, caught; B with red 1 reproduces A red 1 (3.144810e-4 vs 3.144543e-4).
- A-only (ONE program, NOT a result): program A (C, outward rounding) certifies a split gain >= 3.36e-5 on the top 9 MC cells (cell 15/16/17: 5.25e-6; cells 2-9: 2.837114e-5, combine_a.py), i.e. G >= 0.000567 and B5 >= 0.665661 IF B agrees and a referee passes. MODEL selection select_mc.py (n 1e6, seed 23): T0-only pairwise gain 0.000648, 90 % in 169 cells; A recovers 35-50 % per cell.
- NOT certified: B (arb, uniform sectors, different p/sigma/u grids) has not run at the fine grid; no referee; claim file not written.
- PENDING (coordinator, > 10 min): run_split_a.zsh (164 cells, 8 chunks, ~2.3 CPU-h; RESULT combine_a line) and run_split_b.zsh
  (top 2 cells, levels <= 1/8, ~8 h wall; RESULT run_split_b lines). When both pass: claim 2026-12-12-bhh-gap-split.md with the
  smaller certified total, the holder's other B5 terms named as theirs (J, T, T2, T3, Mbar, W from ozgunbaris v1.2).
