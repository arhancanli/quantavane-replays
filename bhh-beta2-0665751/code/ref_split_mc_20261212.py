"""Referee third check (12 Dec 2026), written fresh: Monte Carlo of the TRUE quantities of Lemma split-levels on one holder cell,
to compare against program A's certified enclosures (det_ch_aa.txt).  Conditional on C exactly: arrival times
Gamma_k = pi d_k(o)^2 of a unit Poisson process have density e^{-Gamma_3} on 0<G1<G2<G3, so on a box cell with disjoint ordered
ranges G1, G2 are uniform and G3 is a truncated exponential; P(C) = |I1| |I2| (e^{-lo3} - e^{-hi3}) exactly.
Gap z(o,x) = (|x| - kappa (d3(o) + d3(x)) - c)_+ ; N_xi = #{x in P : z(o,x) < xi}; p1 = nearest point of o.
usage: ref_split_mc_20261212.py i1 i2 i3 nsamples seed"""
import sys, math
import numpy as np
from scipy.spatial import cKDTree
KAP, CC, R = 0.54, -0.08, 5.0
i1, i2, i3, n, seed = map(int, sys.argv[1:6]); rng = np.random.default_rng(seed)
a, a1, b, b1, s, s1 = i1 / 16, (i1 + 1) / 16, i2 / 16, (i2 + 1) / 16, i3 / 16, (i3 + 1) / 16
assert a1 <= b and b1 <= s, "this script needs disjoint ordered ranges"
I1, I2 = math.pi * (a1**2 - a**2), math.pi * (b1**2 - b**2); lo3, hi3 = math.pi * s**2, math.pi * s1**2
PC = I1 * I2 * (math.exp(-lo3) - math.exp(-hi3))
XI = [2.0**-8, 2.0**-6, 2.0**-4, 2.0**-3, 2.0**-2]
S_z1 = np.zeros(len(XI)); S_n0 = np.zeros(len(XI)); S_n = np.zeros(len(XI)); S_n0sq = np.zeros(len(XI)); S_z1sq = np.zeros(len(XI))
B = 2000; done = 0
while done < n:
    m = min(B, n - done)
    g1 = rng.uniform(math.pi * a**2, math.pi * a1**2, m); g2 = rng.uniform(math.pi * b**2, math.pi * b1**2, m)
    u = rng.uniform(0, 1, m); g3 = lo3 - np.log1p(-u * (1 - math.exp(-(hi3 - lo3))))
    pts, owner = [], []
    for k in range(m):
        d3 = math.sqrt(g3[k] / math.pi)
        cnt = rng.poisson(math.pi * (R * R - d3 * d3))
        rr = np.sqrt(rng.uniform(d3 * d3, R * R, cnt))
        rad = np.concatenate(([0.0, math.sqrt(g1[k] / math.pi), math.sqrt(g2[k] / math.pi), d3], rr))
        ang = rng.uniform(0, 2 * math.pi, rad.size)
        x = rad * np.cos(ang) + 30.0 * k; y = rad * np.sin(ang)       # samples 30 apart: one tree for the batch
        pts.append(np.stack([x, y], 1)); owner.append(np.full(rad.size, k))
    P = np.concatenate(pts); own = np.concatenate(owner)
    d, _ = cKDTree(P).query(P, k=4); d3all = d[:, 3]
    starts = np.concatenate(([0], np.cumsum([p.shape[0] for p in pts])[:-1]))
    for k in range(m):
        st = starts[k]; en = st + pts[k].shape[0]
        rads = np.hypot(P[st:en, 0] - 30.0 * k, P[st:en, 1])
        d3o = d3all[st]; z = np.maximum(rads[1:] - KAP * (d3o + d3all[st + 1:en]) - CC, 0.0)
        inner = rads[1:] < R - 1.5        # gaps of points near the edge are huge; ignore edge effects there
        z = z[inner]; z1 = z[0]
        for t, xi in enumerate(XI):
            N = int(np.sum(z < xi)); c0 = 1.0 if z1 >= xi else 0.0
            S_z1[t] += c0; S_z1sq[t] += c0; S_n0[t] += N * c0; S_n0sq[t] += (N * c0)**2; S_n[t] += N
    done += m
print("PC_exact=%.10e samples=%d" % (PC, n))
for t, xi in enumerate(XI):
    m1 = S_z1[t] / n; se1 = math.sqrt(max(S_z1sq[t] / n - m1 * m1, 0) / n)
    m2 = S_n0[t] / n; se2 = math.sqrt(max(S_n0sq[t] / n - m2 * m2, 0) / n)
    print("xi=%.10f P0_true=%.6e (se %.1e)  EN0_true=%.6e (se %.1e)  EN_true=%.6e" % (xi, PC * m1, PC * se1, PC * m2, PC * se2, PC * S_n[t] / n))
