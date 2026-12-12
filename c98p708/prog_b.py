"""Program B (numpy float64) for PR #708 (98a), written separately from prog_a.py.
Usage: prog_b.py DIR [--scale-h F] [--noclock 1] [--uniform 1] [--roots N] [--ntheta N] [--dt D] [--limit L]
 1. mass by integer sum; line loads by a float overlap formula on an offset grid of 1/4 mesh unit;
 2. risk(p) = (303964/10^6) * J(p), J(p) = int_0^pi (int_R w(p+t e) 1{q earlier than p} dt)^2 dtheta, where q is
    earlier than p iff r(q) >= r(p) for the clock r = S^2 + B(r) D^2 (S = x+y, D = x-y, B piecewise linear in r at
    r = (j/14)^2 through beta_j/262144, constant beyond), i.e. iff S_q^2 + B(r_p) D_q^2 >= r_p; r_p by bisection.
    Midpoint rule at N random roots in positive cells plus a local search around the 20 largest values.
    A NUMERICAL ESTIMATE, NOT AN ENCLOSURE: it can expose a violation, it cannot prove risk <= 49999/50000.
--uniform 1: w = 1 everywhere, no clock cut (self-test: J(centre) = 4).  --noclock 1: drop the clock cut (red)."""
import sys
import numpy as np
args = sys.argv[1:]; d = args[0]
opt = {args[i]: args[i + 1] for i in range(1, len(args) - 1, 2)}
scale = float(opt.get('--scale-h', '1')); noclock = opt.get('--noclock') == '1'; uniform = opt.get('--uniform') == '1'
nroots = int(opt.get('--roots', '1200')); nth = int(opt.get('--ntheta', '512')); dt = float(opt.get('--dt', '0.0005'))
limit = float(opt.get('--limit', str(49999 / 50000))); coeff = 303964e-6
w = np.loadtxt(d + '/w.in', dtype=np.int64); beta = np.loadtxt(d + '/beta.txt', dtype=np.int64)
if uniform:
    w = np.full(w.shape, 65536, dtype=np.int64); noclock = True
n = w.shape[0]; Hf = w / 65536.0 * scale; m = (len(beta) - 1) // 2
rk = (np.arange(2 * m + 1) / m) ** 2; bk = beta / 262144.0
def Bfun(r):
    return np.interp(r, rk, bk)          # linear between knots, constant beyond the last knot
def rclock(x, y):
    S, D = x + y, x - y; lo, hi = 0.0, 4.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if S * S + Bfun(mid) * D * D - mid >= 0: lo = mid
        else: hi = mid
    return lo
def dens(x, y):
    inside = (x > 0) & (x < 1) & (y > 0) & (y < 1)
    X, Y = np.clip(x, 0, 1 - 1e-15) * n, np.clip(y, 0, 1 - 1e-15) * n
    i, j = np.floor(X).astype(np.int64), np.floor(Y).astype(np.int64)
    return np.where(inside & (X != i) & (Y != j), Hf[i, j], 0.0)
def J(px, py):
    th = (np.arange(nth) + 0.5) * np.pi / nth
    t = (np.arange(int(3 / dt)) + 0.5) * dt - 1.5
    x = px + np.outer(np.cos(th), t); y = py + np.outer(np.sin(th), t)
    h = dens(x, y)
    if not noclock:
        rp = rclock(px, py); Bp = float(Bfun(rp))
        h = np.where((x + y) ** 2 + Bp * (x - y) ** 2 >= rp, h, 0.0)
    return float(((h.sum(axis=1) * dt) ** 2).sum() * np.pi / nth)
def max_load(a, b):
    """Float overlap formula (no sampling): the line a*Y - b*X = s meets cell (i, j) for X in the intersection of
    [i, i+1] with the X-range where j < Y < j+1; parameter length = overlap / (n a). Offsets on a 1/4-unit grid."""
    best = (0.0, None); I, Jc = np.meshgrid(np.arange(n), np.arange(n), indexing='ij')
    for s in np.arange(min(0, -n * b) - 1, n * a + max(0, -n * b) + 1 + 1e-9, 0.25):
        if b == 0:
            L = Hf[:, int(np.floor(s / a))].sum() / n if (s / a) % 1 and 0 < s / a < n else 0.0
        else:
            e1, e2 = (a * Jc - s) / b, (a * (Jc + 1) - s) / b
            lo, hi = np.maximum(I, np.minimum(e1, e2)), np.minimum(I + 1, np.maximum(e1, e2))
            L = float((Hf * np.clip(hi - lo, 0, None)).sum()) / (n * a)
        if L > best[0]: best = (L, s)
    return best
print('B_PROG n =', n, '| mass numerator', int(w.sum()), '| M =', f'{w.sum() / (65536 * n * n) * scale:.15f}')
loads = {dd: max_load(*dd) for dd in [(1, 0), (1, 1), (1, -1), (2, 1), (2, -1), (3, 1), (3, -1), (3, 2), (3, -2)]}
for dd in [(1, 0), (1, -1), (2, -1)]:
    print('B_PROG load', dd, f'{loads[dd][0]:.6f}', 'at s =', loads[dd][1])
A = max(max(v for v, s in loads.values()), float(Hf.max()) / 4)
rng = np.random.default_rng(708)
roots = [(0.5, 0.5)] if uniform else []
while len(roots) < (1 if uniform else nroots):
    x, y = rng.random(2)
    if Hf[int(n * x), int(n * y)] > 0: roots.append((x, y))
vals = [(J(x, y), x, y) for x, y in roots]
if not uniform:
    for v, x, y in sorted(vals, reverse=True)[:20]:
        for _ in range(10):
            xx, yy = x + rng.normal(0, 0.004), y + rng.normal(0, 0.004)
            if 0 < xx < 1 and 0 < yy < 1 and Hf[int(n * xx), int(n * yy)] > 0: vals.append((J(xx, yy), xx, yy))
jm = max(vals)
print('B_PROG A ~', f'{A:.6f}', '| A < 2:', A < 2 - 1e-5)
print('B_PROG J sampled at', len(vals), 'roots: max', f'{jm[0]:.6f}', 'at', f'({jm[1]:.5f}, {jm[2]:.5f})', '| risk = coeff*J max',
      f'{coeff * jm[0]:.6f}', '| limit', f'{limit:.6f}', '| risk <= limit:', coeff * jm[0] <= limit)
print('B_PROG RESULT', 'PASS' if (A < 2 - 1e-5 and coeff * jm[0] <= limit) else 'REFUSE')
