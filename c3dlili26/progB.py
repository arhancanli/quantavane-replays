#!/usr/bin/env python3
"""Program B (numpy + mpmath interval arithmetic; written apart from progA, other methods): replay of [LiLi26]
Lin & Li, arXiv:2607.27199 (row 3d, lower bound 2), from the paper's TEXT only.
Methods: Y_j by numpy outer sums; t_j by chunked outer differences (j<=5) and by FFT autocorrelation (j=6); t_j for
j<=9000 by a carry-SET dynamic program over all subsets of {-2..2} built from scratch (not the paper's 3x3 table);
closed form (2.4) in 80-digit mpmath; outer basis by numpy for K=2..8; explicit A by filtering range(q) (no CRT
formula) and sumsets by outer sums; the final bound log(sigma_lb)/log(delta_ub) > 2K/(K+3) by mpmath intervals.
usage: python3 -I progB.py [--red W|rec|H|d21|target]"""
import sys
import numpy as np
import mpmath
from mpmath import iv, mp
RED = sys.argv[sys.argv.index("--red")+1] if "--red" in sys.argv else None
KMAX = 400
W = np.array([0,1,2,4,5,8] if RED == "W" else [0,1,2,4,5,9], dtype=np.int64)
fails = []
def need(c, msg):
    if not c: fails.append(msg); print("FAIL", msg)
need(np.unique(np.add.outer(W, W) % 12).size == 12, "seed sum")
dm = np.unique(np.subtract.outer(W, W) % 12); need(dm.size == 11 and 6 not in dm, "seed diff misses only 6")
Delta = set(np.unique(np.subtract.outer(W, W)).tolist())
def Y(j):
    y = np.zeros(1, dtype=np.int64)
    for i in range(j): y = np.add.outer(W * 12**i, y).ravel()
    return np.unique(y)
def tbrute(j):
    n = 12**j; y = Y(j); mark = np.zeros(n, bool)
    for c in range(0, y.size, 512): mark[(np.subtract.outer(y[c:c+512], y) % n).ravel()] = True
    return int(mark.sum())
def fft_counts(j, sign):
    n = 12**j; y = Y(j); f = np.zeros(n); f[y] = 1.0; Ff = np.fft.rfft(f)
    g = np.fft.irfft(Ff * (np.conj(Ff) if sign < 0 else Ff), n)
    return int((g > 0.5).sum())
for j in range(1, 7):
    need(Y(j).size == 6**j, f"|Y_{j}|")
    need(fft_counts(j, +1) == 12**j, f"Lemma 2.1 (FFT) j={j}")
# carry-set DP from scratch: residue r = sum eps_i 12^i, eps in [-6,5]; r in (Y-Y) mod 12^j iff exists delta_i in Delta
# with sum delta_i 12^i = r + c 12^j; carries tracked as the set of reachable c_i in [-2,2] (wider than needed).
def step(S, e):
    return frozenset(c2 for c2 in range(-2, 3) for c in S if e + c - 12*c2 in Delta)
J = 22*(KMAX+2) + 10
cnt = {frozenset([0]): 1}; tdp = [1]
trans = {}
for j in range(J):
    new = {}
    for S, v in cnt.items():
        for e in range(-6, 6):
            key = (S, e)
            if key not in trans: trans[key] = step(S, e)
            S2 = trans[key]
            if S2: new[S2] = new.get(S2, 0) + v
    cnt = new; tdp.append(sum(cnt.values()))
print("carry sets reached:", sorted(sorted(S) for S in cnt))
for j in range(1, 6): need(tbrute(j) == tdp[j], f"t_{j} brute = DP")
need(fft_counts(6, -1) == tdp[6], "t_6 FFT = DP")
c13 = 12 if RED == "rec" else 13
need(tdp[0] == 1 and tdp[1] == 11 and all(tdp[j+2] == c13*tdp[j+1] - 16*tdp[j] for j in range(J-2)), "recurrence (2.3) on DP values")
mp.dps = 80; r = mpmath.sqrt(105); lam = (13 + r)/2; mu = (13 - r)/2
need(all(abs((r+9)/(2*r)*lam**j + (r-9)/(2*r)*mu**j - tdp[j]) < mpmath.mpf(10)**(-40) * tdp[j] for j in range(1, 80)), "closed form (2.4)")
lamI = (13 + iv.sqrt(iv.mpf(105)))/2
need((lamI/12).b < iv.mpf(31)/32, "lambda/12 < 31/32 (interval)")
E22 = 21 if RED == "d21" else 22
need((iv.mpf(31)/32)**E22 < iv.mpf(1)/2, f"(31/32)^{E22} < 1/2 (interval)")
def outer(K):
    s = 2**K + 1; Q = s*s; m = (s-1)//2
    H = np.arange(-m, m+1) % Q
    if RED == "H": H = H[H != m]
    V = (np.arange(s) * s) % Q; I = np.union1d(H, V); B = I[I != 0]
    return s, Q, I, B
for K in (2, 4, 6, 8):
    s, Q, I, B = outer(K)
    need(I.size == 2*s - 1 and np.array_equal(np.unique((-I) % Q), I), f"K={K} |I|, I=-I")
    need(np.unique(np.add.outer(I, I) % Q).size == Q, f"K={K} I+I = Z_Q")
    out = np.setdiff1d(np.arange(Q), I)
    need(np.isin(out, np.add.outer(B, B) % Q).all() and np.isin(out, np.subtract.outer(B, B) % Q).all(), f"K={K} outside I in B+B, B-B")
def card_outer(A, op, mod=None, size=None):
    mark = np.zeros(size, bool)
    for c in range(0, A.size, 256):
        v = op(A[c:c+256], A).ravel()
        mark[(v % mod) if mod else (v - v.min() if False else v + (size//2 if op is np.subtract.outer else 0))] = True
    return int(mark.sum())
for K, d in [(2,1),(2,2),(2,3),(4,1),(4,2),(6,1),(8,1)]:
    s, Q, I, B = outer(K); n = 12**d; q = Q*n; y = Y(d); rho = I.size
    x = np.arange(q, dtype=np.int64)
    R = x[(x % Q == 0) | (np.isin(x % Q, B) & np.isin(x % n, y))]
    A = np.concatenate([R, R + q])
    need(A.size == 2*(n + (rho-1)*6**d), f"(K,d)=({K},{d}) |A|")
    ms = card_outer(R, np.add.outer, q, q); md = card_outer(R, np.subtract.outer, q, q)
    need(ms == q, f"(K,d)=({K},{d}) Lemma 2.5")
    need(md == rho*n + (Q-rho)*tdp[d], f"(K,d)=({K},{d}) Lemma 2.6 {md} vs {rho*n + (Q-rho)*tdp[d]}")
    SA = card_outer(A, np.add.outer, None, 4*q); DA = card_outer(A, np.subtract.outer, None, 4*q + 2)
    need(SA >= 3*ms and DA <= 4*md, f"(K,d)=({K},{d}) Lemma 2.7")
    print(f"instance K={K} d={d} |A|={A.size} |A+A|={SA} |A-A|={DA} C(A)={mpmath.nstr(mpmath.log(mpmath.mpf(SA)/A.size)/mpmath.log(mpmath.mpf(DA)/A.size), 8)}")
# final bound, directly: C(A_K) >= log(sigma_lb)/log(delta_ub), sigma_lb = 3Q/(2(1+alpha)), delta_ub = 2(rho+(Q-rho)beta)/(1+alpha)
iv.dps = 50; minm = None
for K in range(2, KMAX+1, 2):
    s = 2**K + 1; Q = s*s; rho = 2*s - 1; d = E22*(K+2); n = 12**d; t = tdp[d]
    need(t * 32**d < 31**d * 12**d, f"K={K} beta < (31/32)^d (exact)") if K <= 10 or K % 50 == 0 else None
    chain = (iv.mpf(31)/32)**d < iv.mpf(2)**(-(K+2))
    if not chain: need(False, f"K={K} chain (2.15): (31/32)^d < 2^-(K+2)"); break
    alpha = iv.mpf(2)**(-(21*K+43)) if E22 == 22 else iv.mpf((rho-1)) * (iv.mpf(6)/12)**d
    P = 2*K + 128; bhi = iv.mpf([0, (t * 2**P) // n + 1]) / iv.mpf(2)**P   # beta in [0, ceil(t 2^P/n)/2^P]
    sig = 3*iv.mpf(Q)/(2*(1+alpha)); dl = 2*(rho + (Q-rho)*bhi)/(1+alpha)
    L = iv.log(sig)/iv.log(dl.b if False else iv.mpf(dl.b))
    tg = iv.mpf(2*K)/(K+1) if RED == "target" else iv.mpf(2*K)/(K+3)
    mg = L.a - tg.b
    if minm is None or mg < minm[0]: minm = (mg, K)
    if not (L.a > tg.b): need(False, f"K={K} C lower bound {mpmath.nstr(L.a, 10)} not > target {mpmath.nstr(tg.b, 10)}"); break
if minm: print("min margin over even K <= %d: %s at K=%d" % (KMAX, mpmath.nstr(minm[0], 6), minm[1]))
print(f"RESULT progB {'PASS' if not fails else 'FAIL'} red={RED} fails={len(fails)}")
