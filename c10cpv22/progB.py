#!/usr/bin/env python3
"""c10cpv22 progB (independent of progA: mpmath interval arithmetic, interval Newton, Hurwitz zeta, the DEFINITION of f
integrated piecewise in alpha, numpy eigenvalues). Same claims as progA, different methods.
Usage: progB.py [red]   red in {v1, v2, q, gamma, sum}."""
import sys
import mpmath as mp
from mpmath import iv
import numpy as np

RED = sys.argv[1] if len(sys.argv) > 1 else ''
iv.prec = 200; mp.mp.prec = 200
bad = []
def check(name, cond, info=''):
    print(('PASS ' if cond else 'FAIL ') + name + ((' : ' + info) if info else ''))
    if not cond: bad.append(name)
def lo(x): return mp.make_mpf(x._mpi_[0])
def hi(x): return mp.make_mpf(x._mpi_[1])
def md(x): return (lo(x) + hi(x)) / 2
def wd(x): return hi(x) - lo(x)
def s(x, d=10):
    return mp.nstr(md(x) if hasattr(x, '_mpi_') else x, d)

# ---------- generic: global min of D(q) = 2/sqrt(c^q q^2 (1-q)) over (0,1), via interval grid + interval Newton
def Dq(q, c):  # q interval
    return 2 / iv.sqrt(iv.mpf(c) ** q * q * q * (1 - q))
def hp(q, c):   # derivative of log(c^q q^2 (1-q))
    return iv.log(iv.mpf(c)) + 2 / q - 1 / (1 - q)
def hpp(q):
    return -2 / (q * q) - 1 / ((1 - q) * (1 - q))
def newton(c, X):
    for _ in range(40):
        m = iv.mpf(md(X))
        N = m - hp(m, c) / hpp(X)
        a, b = max(lo(X), lo(N)), min(hi(X), hi(N))
        assert a <= b
        X = iv.mpf([a, b])
    return X
def global_min(c):
    # grid: outside [0.02, 0.98] D >= 2/sqrt(max(c,1)*0.02) huge; on the grid keep subintervals whose lower bound beats best upper
    G = 2000; best = None; keep = []
    cells = [iv.mpf([mp.mpf(0.02) + mp.mpf(0.96) * j / G, mp.mpf(0.02) + mp.mpf(0.96) * (j + 1) / G]) for j in range(G)]
    for X in cells:
        u = hi(Dq(iv.mpf(md(X)), c))
        best = u if best is None or u < best else best
    for X in cells:
        if lo(Dq(X, c)) <= best: keep.append(X)
    hull = iv.mpf([min(lo(X) for X in keep), max(hi(X) for X in keep)])
    qs = newton(c, hull)
    return qs, Dq(qs, c), 2 / mp.sqrt(max(c, 1) * mp.mpf('0.0201'))

# ---------- v1 (c = 1, i.e. no doubling): the factor 2 of b = n^q/(2q(1-q)) appears as c^q q^2(1-q) * 2 -> use D1 = D(q;1)/sqrt2
qs1, D1, edge1 = global_min(1)
D1 = D1 / iv.sqrt(2)
check('v1 argmin q* = 2/3', lo(qs1) <= mp.mpf(2) / 3 <= hi(qs1) and wd(qs1) < 1e-40, s(qs1, 20))
check('v1 min = 3 sqrt(3/2) (enclosure contains it, width < 1e-40)', lo(D1) <= 3 * mp.sqrt(1.5) <= hi(D1) and wd(D1) < 1e-40, s(D1, 15))
claim1 = mp.mpf('3.67') if RED == 'v1' else mp.mpf('3.674235')
check('v1 table value %s agrees to 6 dp' % claim1, abs(claim1 - md(D1)) < 1e-6)
check('v1 edges (q<0.02 or q>0.98) cannot beat the min', edge1 / mp.sqrt(2) > hi(D1))

# ---------- v2 (c = 2 from (2n)^{1-q}): D2 = 2/sqrt(2^q q^2 (1-q)) ; here 4ab = 4 * 2^{1-q}/(2 q^2 (1-q))
qs2, D2, edge2 = global_min(2)
check('v2 argmin q* ~ 0.71', 0.70 < lo(qs2) and hi(qs2) < 0.72 and wd(qs2) < 1e-40, s(qs2, 15))
target = mp.mpf('4.08') if RED == 'v2' else mp.mpf('4.1')
check('v2 min_q D2 <= %s' % target, hi(D2) <= target, 'min D2 in [' + mp.nstr(lo(D2), 15) + ', ' + mp.nstr(hi(D2), 15) + ']')
check('v2 edges cannot beat the min', edge2 > hi(D2))
qr = mp.mpf('0.60') if RED == 'q' else mp.mpf('0.71')
Dr = Dq(iv.mpf(qr), 2)
check('v2 bound 4.1 holds at the printed q = %s' % qr, hi(Dr) <= mp.mpf('4.1'), 'D2(q) in [' + mp.nstr(lo(Dr), 10) + ', ' + mp.nstr(hi(Dr), 10) + ']')
# eta optimisation identity, symbolic check at random q: min_eta (a/eta + b eta) = 2 sqrt(ab)
q = mp.mpf('0.7139'); a = 2 ** (1 - q) / q; b = 1 / (2 * q * (1 - q))
eta = mp.findroot(lambda e: -a / e ** 2 + b, 1)
check('eta optimum: a/eta + b eta = 2 sqrt(ab) = D2(q)', abs(a / eta + b * eta - 2 / mp.sqrt(2 ** q * q * q * (1 - q))) < 1e-40)

# ---------- summation by parts: sum_{k<=n} k^{q-1} = zeta(1-q) - zeta(1-q, n+1)  <= n^q/q
fac = mp.mpf('0.9') if RED == 'sum' else 1
worst = mp.inf
for qq in ['0.1', '0.3', '0.5', '0.71', '0.9', '0.99']:
    qq = mp.mpf(qq)
    for n in [1, 2, 10, 10 ** 3, 10 ** 4, 10 ** 6, 10 ** 12]:
        S = mp.zeta(1 - qq) - mp.zeta(1 - qq, n + 1)
        if n == 10 ** 4: S_direct = mp.fsum(mp.mpf(k) ** (qq - 1) for k in range(1, n + 1)); assert abs(S - S_direct) < 1e-30
        worst = min(worst, fac * n ** qq / qq - S)
check('sum_{k<=n} k^{q-1} <= %s n^q/q (6 q, n up to 1e12, Hurwitz zeta, direct sum at 1e4)' % fac, worst > 0, 'least margin ' + s(worst, 6))

# ---------- Lemma 4.6: f by its DEFINITION f = E_{alpha~U(1/2,1)} sum_{i >= floor(alpha k)} grad_i^{2-q}, integrated piecewise
def f_def_ratio(l, k, q):  # f(z_l) / k^{q-1}, z_l = uniform on l rows; exact piecewise integral, interval powers
    tot = iv.mpf(0)
    j0 = k // 2
    for j in range(j0, k + 1):  # floor(alpha k) = j on alpha in [j/k, (j+1)/k) intersect (1/2, 1)
        a_ = iv.mpf(j) / k if 2 * j >= k else iv.mpf(1) / 2
        b_ = iv.mpf(j + 1) / k if j + 1 <= k else iv.mpf(1)
        if j + 1 > k and j >= k: continue
        if 2 * (j + 1) <= k: continue
        cnt = max(0, l - max(j, 1) + 1)
        tot += 2 * (b_ - a_) * cnt
    return tot * iv.mpf(l) ** (iv.mpf(q) - 2) / iv.mpf(k) ** (iv.mpf(q) - 1)
qv = mp.mpf('0.71'); k = 1000
rk = f_def_ratio(k, k, qv)
check('l = k: f(z_k)/k^{q-1} = 1/4 + O(1/k)', abs(md(rk) - mp.mpf(0.25)) < 2.0 / k, s(rk, 8))
mx = max(hi(f_def_ratio(l, k, qv)) for l in range(k // 2, k + 1, 25))
gm = mp.mpf('0.24') if RED == 'gamma' else mp.mpf('0.25') + mp.mpf(2) / k
check('max over k/2 <= l <= k of f(z_l)/k^{q-1} <= %s' % s(gm, 4), mx <= gm, s(mx, 8))
r2 = f_def_ratio(2 * k, k, qv)
lmax = max(range(k, 8 * k, 50), key=lambda l: md(f_def_ratio(l, k, qv)))
print('FINDING Lemma 4.6: for l > k (more rows than active coordinates) f(z_l)/k^{q-1} exceeds 1/4: l=2k -> [%s, %s]; max over l in [k,8k] ~ %s at l/k = %s'
      % (mp.nstr(lo(r2), 6), mp.nstr(hi(r2), 6), s(f_def_ratio(lmax, k, qv), 6), lmax / k))
# does the LEMMA's conclusion (some 2-dim S with ||P M P|| <= k^{q-2}) still hold on such instances? (numerical, info)
rng = np.random.default_rng(1); kk = 12; q = 0.71; worst_ratio = 0
for t in range(3000):
    L = int(rng.integers(kk, 4 * kk)); g = np.ones(L) / L if t % 2 == 0 else np.sort(rng.dirichlet(np.ones(L) * 0.5))[::-1]
    U = rng.normal(size=(L, kk)) if t % 3 else np.vstack([np.eye(kk)] * 4)[:L]
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    M = (U.T * g ** (2 - q)) @ U
    worst_ratio = max(worst_ratio, np.linalg.eigvalsh(M)[1] / kk ** (q - 2))
print('INFO lemma conclusion on 3000 instances (k=12, l in [k,4k], incl. z_l and repeated bases): max lambda_2nd-smallest / k^{q-2} = %.12f (<= 1 up to rounding; equality at l = k with orthonormal u: statement holds there)' % worst_ratio)
print('RESULT progB ' + ('PASS (all checks)' if not bad else 'REFUSED: ' + ', '.join(bad)) + (' [red=%s]' % RED if RED else ''))
sys.exit(0 if not bad else 1)
