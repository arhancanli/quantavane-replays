"""Program B (numpy float64 + decimal): PR #704 (98a), written separately from prog_a.py.

Usage: prog_b.py DIR [--claim C] [--K K] [--scale-h F] [--noclock 1] [--uniform 1] [--cells N] [--ntheta N] [--dt D]
 1. mass by integer sum; line loads by sampling lines on an offset grid of step 1/4 mesh unit (float);
 2. final arithmetic M*pi/sqrt(3K) in decimal (60 digits, pi by the Gauss-Legendre AGM);
 3. J(p) = int_0^pi (int_R H(p+t e) 1{T(p+t e) <= T(p)} dt)^2 dtheta, T = sqrt x + sqrt y + Phi (Phi affine on the
    two triangles of each mesh square split by the rising diagonal), by a midpoint rule at sampled roots p:
    a 3x3 grid inside each of the N cells with the largest diagnostic in certificate.txt, plus 64 random roots.
    THIS IS A NUMERICAL ESTIMATE, NOT AN ENCLOSURE: it can only expose a violation, it cannot prove J <= K.
--uniform 1: H = 1 on the whole square and no clock cut (self-test: J(centre) = 4 exactly; loads 1, 1, 1/2).
--noclock 1: drop the clock cut (all mass counts as earlier) - a red control for the J test.
"""
import sys
import numpy as np
from decimal import Decimal as D, getcontext

args = sys.argv[1:]
d = args[0]
opt = {args[i]: args[i + 1] for i in range(1, len(args) - 1, 2)}
claim = D(opt.get('--claim', '1.56010135'))
K = float(opt.get('--K', '3.28986'))
Kd = D(opt.get('--K', '3.28986'))
scale = float(opt.get('--scale-h', '1'))
noclock = opt.get('--noclock') == '1'
uniform = opt.get('--uniform') == '1'
ncells = int(opt.get('--cells', '30'))
nth = int(opt.get('--ntheta', '512'))
dt = float(opt.get('--dt', '0.0005'))

hi = np.loadtxt(d + '/h.in', dtype=np.int64)
ti = np.loadtxt(d + '/t.in', dtype=np.int64)
if uniform:
    hi = np.full((40, 40), 10**7, dtype=np.int64)
    noclock = True
assert hi.shape == (40, 40) and ti.shape == (41, 41)
Hf = hi.astype(np.float64) / 1e7 * scale
Pf = ti.astype(np.float64) / 1e8
mass_num = int(hi.sum())  # M = mass_num / (1600*10^7)


def field(x, y):
    """H and T at points (x, y) (arrays); outside the open square H = 0."""
    inside = (x > 0) & (x < 1) & (y > 0) & (y < 1)
    X, Y = np.clip(x, 0, 1 - 1e-15) * 40, np.clip(y, 0, 1 - 1e-15) * 40
    i, j = np.floor(X).astype(np.int64), np.floor(Y).astype(np.int64)
    u, v = X - i, Y - j
    on_line = (u == 0) | (v == 0)
    h = np.where(inside & ~on_line, Hf[i, j], 0.0)
    phi = ((1 - np.maximum(u, v)) * Pf[i, j] + np.maximum(u - v, 0) * Pf[i + 1, j]
           + np.maximum(v - u, 0) * Pf[i, j + 1] + np.minimum(u, v) * Pf[i + 1, j + 1])
    T = np.sqrt(np.clip(x, 0, 1)) + np.sqrt(np.clip(y, 0, 1)) + phi
    return h, T


def J(px, py):
    th = (np.arange(nth) + 0.5) * np.pi / nth
    t = (np.arange(int(3 / dt)) + 0.5) * dt - 1.5
    x = px + np.outer(np.cos(th), t)
    y = py + np.outer(np.sin(th), t)
    h, T = field(x, y)
    if not noclock:
        _, Tp = field(np.array([px]), np.array([py]))
        h = np.where(T <= Tp[0], h, 0.0)
    chord = h.sum(axis=1) * dt
    return float((chord ** 2).sum() * np.pi / nth)


def max_load(a, b):
    # lines through offsets on a grid of 1/4 mesh unit; parameter t with q = q0 + t (a, b)
    best = (0.0, None)
    nrm = np.hypot(a, b)
    nx, ny = -b / nrm, a / nrm          # unit normal
    step = 1e-4                         # t-step
    tt = (np.arange(int(3.0 / step)) + 0.5) * step - 1.5
    smin, smax = min(0, -40 * b) - 1, 40 * a + max(0, -40 * b) + 1
    for s in np.arange(smin, smax + 1e-9, 0.25):
        # a*Y - b*X = s with X = 40x, Y = 40y: point (x0, y0) = s/40 * (n / (a*ny - b*nx))
        c = s / 40 / (a * ny - b * nx)
        x = c * nx + tt * a
        y = c * ny + tt * b
        h, _ = field(x, y)
        L = h.sum() * step
        if L > best[0]:
            best = (L, s)
    return best


getcontext().prec = 60


def pi_agm():
    a, b, t, p = D(1), D(1) / D(2).sqrt(), D(1) / 4, D(1)
    for _ in range(8):
        an = (a + b) / 2
        b = (a * b).sqrt()
        t -= p * (a - an) ** 2
        a, p = an, 2 * p
    return (a + b) ** 2 / (4 * t)


M = D(mass_num) / D(1600 * 10**7) * D(opt.get('--scale-h', '1'))
val = M * pi_agm() / (3 * Kd).sqrt()
print('B_PROG mass numerator', mass_num, '| M =', M, '| zero cells', int((hi == 0).sum()))
loads = {}
for dd in [(1, 0), (1, 1), (1, -1), (2, 1), (2, -1)]:
    loads[dd] = max_load(*dd)
    print('B_PROG load', dd, f'{loads[dd][0]:.6f}', 'at s =', loads[dd][1])
A = max(max(v for v, s in loads.values()), float(Hf.max()) / 3)
line_ok = A < 2 - 1e-4
val_ok = val > claim and D(2) * M / D(str(float(A) + 1e-6)) > claim
print('B_PROG A ~', f'{A:.6f}', '| A < 2:', line_ok, '| M*pi/sqrt(3K) =', f'{val:.18f}', '> claim', claim, ':', val_ok)
rng = np.random.default_rng(704)
roots = []
if uniform:
    roots = [(0.5, 0.5)]
else:
    rows = [ln.split() for ln in open(d + '/certificate.txt') if ln.strip()]
    rows.sort(key=lambda r: -float(r[5]))
    for r in rows[:ncells]:
        i, j = int(r[0]) // 65536, int(r[1]) // 65536
        for fx in (1 / 6, 1 / 2, 5 / 6):
            for fy in (1 / 6, 1 / 2, 5 / 6):
                roots.append(((i + fx) / 40, (j + fy) / 40))
    while len(roots) < 9 * ncells + 64:
        x, y = rng.random(2)
        if Hf[int(40 * x), int(40 * y)] > 0:
            roots.append((x, y))
vals = [(J(x, y), x, y) for x, y in roots]
jm = max(vals)
print('B_PROG J sampled at', len(vals), 'roots: max', f'{jm[0]:.6f}', 'at', f'({jm[1]:.5f}, {jm[2]:.5f})',
      '| mean', f'{np.mean([v[0] for v in vals]):.4f}', '| K =', K, '| max <= K:', jm[0] <= K)
print('B_PROG RESULT', 'PASS' if (line_ok and val_ok and jm[0] <= K) else 'REFUSE')
