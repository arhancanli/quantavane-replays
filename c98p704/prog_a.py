"""Program A (exact, fractions): mass, primitive line loads, final arithmetic for PR #704 (98a).

Usage: prog_a.py DIR [--claim 1.56010135] [--K 3.28986] [--scale-h NUM/DEN]
Reads DIR/h.in (40x40, denominator 10^7). Written from the pull request's note (Sweep.pdf Secs. 1-2) only.
Line loads by direct clipping of each line against each mesh cell (Liang-Barsky in exact rationals); the load
as a function of the offset s (line a*Y - b*X = s in mesh units) is piecewise affine with knots where the line
meets a mesh vertex (integer s), so integer and half-integer s cover every maximum (half-integers catch the
open rows/columns of the axis directions, where H = 0 on the mesh line itself).
"""
import sys
from fractions import Fraction as Fr
from math import gcd

args = sys.argv[1:]
d = args[0]
opt = {args[i]: args[i + 1] for i in range(1, len(args) - 1, 2)}
claim = Fr(opt.get('--claim', '1.56010135'))
K = Fr(opt.get('--K', '3.28986'))
scale = Fr(opt.get('--scale-h', '1'))
H = [[int(x) for x in r.split()] for r in open(d + '/h.in').read().split('\n') if r.strip()]
n = len(H)
assert n == 40 and all(len(r) == 40 for r in H), 'shape'
assert all(H[i][j] == H[j][i] for i in range(n) for j in range(n)), 'symmetry'
assert all(v >= 0 for r in H for v in r), 'nonnegative'
h = [[Fr(v, 10**7) * scale for v in r] for r in H]  # h[i][j] on cell x in (i,i+1)/40, y in (j,j+1)/40
M = sum(sum(r) for r in h) / (n * n)
B = max(max(r) for r in h)
zeros = sum(1 for r in H for v in r if v == 0)


def clip(lo, hi, p0, dp, cmin, cmax):
    """tau-interval where cmin < p0 + tau*dp < cmax intersected with (lo,hi)."""
    if dp == 0:
        return (lo, hi) if cmin < p0 < cmax else (lo, lo)
    t1, t2 = (cmin - p0) / dp, (cmax - p0) / dp
    if t1 > t2:
        t1, t2 = t2, t1
    return max(lo, t1), min(hi, t2)


def load(a, b, s):
    # line a*Y - b*X = s in mesh units; point Q0 on it, direction (a,b); Q = 40 q so t = tau/40
    Q0 = (Fr(-s, b), Fr(0)) if b != 0 else (Fr(0), Fr(s, a))
    tot = Fr(0)
    for i in range(n):
        lo, hi = clip(Fr(-10**6), Fr(10**6), Q0[0], a, i, i + 1)
        if lo >= hi:
            continue
        ys = sorted([Q0[1] + lo * b, Q0[1] + hi * b])
        for j in range(max(0, int(ys[0]) - 1), min(n, int(ys[1]) + 2)):
            l2, h2 = clip(lo, hi, Q0[1], b, j, j + 1)
            if h2 > l2:
                tot += h[i][j] * (h2 - l2)
    return tot / 40


dirs = [(1, 0), (1, 1), (1, -1), (2, 1), (2, -1), (3, 1), (3, -1), (3, 2), (3, -2)]
loads = {}
for (a, b) in dirs:
    lo = min(0, -b * 40) - 2
    hi = a * 40 + max(0, -b * 40) + 2
    best = (Fr(-1), None)
    for s2 in range(2 * lo, 2 * hi + 1):
        v = load(a, b, Fr(s2, 2))
        if v > best[0]:
            best = (v, Fr(s2, 2))
    loads[(a, b)] = best
A = max(B / 3, max(v for (a, b), (v, s) in loads.items() if a <= 2))
# pi to 40 digits (a known constant), bounds +-1e-39
PI = Fr('3.141592653589793238462643383279502884197')
pl, pu = PI - Fr(1, 10**39), PI + Fr(1, 10**39)
ok_line = A < 2
ok_scale = 2 * M > claim * A               # line factor: M*2/A > claim (the other factor of the minimum)
ok_bound = pl**2 * M**2 > 3 * K * claim**2  # M*pi/sqrt(3K) > claim
# exact value to 15 digits via integer square root
from math import isqrt
num = PI**2 * M**2 / (3 * K)
val = Fr(isqrt(num.numerator * 10**40 // num.denominator), 10**20)
print('A_PROG mass M =', M, '=', f'{float(M):.15f}', '| B = max H =', B, '| zero cells', zeros)
for k, (v, s) in loads.items():
    print('A_PROG load', k, '=', v, f'= {float(v):.12f}', 'at s =', s)
print('A_PROG A =', A, f'= {float(A):.10f}', '| A < 2:', ok_line, '| M*2/A > claim:', ok_scale, '| angular factor binds:', pu**2 * A**2 < 12 * K)
print('A_PROG M*pi/sqrt(3K) =', f'{float(val):.15f}', '(K =', K, ') > claim', claim, ':', ok_bound)
print('A_PROG RESULT', 'PASS' if (ok_line and ok_scale and ok_bound) else 'REFUSE')
