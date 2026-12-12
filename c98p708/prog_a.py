"""Program A (exact, fractions) for PR #708 (98a): mass, primitive line loads, coefficient check.
Usage: prog_a.py DIR [--claim 1.5630813] [--scale-h NUM/DEN]. Reads DIR/w.in (n x n, units 1/65536).
Written from the pull request text and R2_PROOF.md Secs. 1 and 10 only. Lines a*Y - b*X = s in mesh units (Y = n y),
clipped against every mesh cell exactly; loads are piecewise affine in s with integer knots, so integer and
half-integer s cover every maximum. Directions (a, b) with a >= |b|, a <= 4 (others by symmetry and reversal);
for a >= 5 the load is at most max H / 5 (the line spends parameter length at most 1/a in the square)."""
import sys
from fractions import Fraction as Fr
from math import gcd
args = sys.argv[1:]; d = args[0]
opt = {args[i]: args[i + 1] for i in range(1, len(args) - 1, 2)}
claim = Fr(opt.get('--claim', '1.5630813')); scale = Fr(opt.get('--scale-h', '1'))
W = [[int(x) for x in r.split()] for r in open(d + '/w.in') if r.strip()]
n = len(W)
assert all(len(r) == n for r in W) and all(W[i][j] == W[j][i] for i in range(n) for j in range(n))
h = [[Fr(v, 65536) * scale for v in r] for r in W]
M = sum(map(sum, h)) / (n * n); B = max(map(max, h))
def clip(lo, hi, p0, dp, cmin, cmax):
    if dp == 0:
        return (lo, hi) if cmin < p0 < cmax else (lo, lo)
    t1, t2 = sorted(((cmin - p0) / dp, (cmax - p0) / dp))
    return max(lo, t1), min(hi, t2)
def load(a, b, s):
    Q0 = (Fr(-s, b), Fr(0)) if b else (Fr(0), Fr(s, a))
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
    return tot / n
dirs = [(1, 0)] + [(a, b) for a in range(1, 5) for b in range(-a, a + 1) if b and gcd(a, abs(b)) == 1]
loads = {}
for (a, b) in dirs:
    lo, hi = min(0, -b * n) - 2, a * n + max(0, -b * n) + 2
    loads[(a, b)] = max((load(a, b, Fr(s2, 2)), Fr(s2, 2)) for s2 in range(2 * lo, 2 * hi + 1))
A = max(B / 5, max(v for v, s in loads.values()))
PI = Fr('3.141592653589793238462643383279502884197'); pl = PI - Fr(1, 10**39)
coeff_ok = Fr(303964, 10**6) * pl**2 > 3          # 303964/10^6 > 3/pi^2 = 1/(2 zeta(2))
print('A_PROG n =', n, '| mass M =', M, f'= {float(M):.15f}', '| max H =', B, f'= {float(B):.6f}')
for k in sorted(loads, key=lambda k: -loads[k][0])[:6]:
    print('A_PROG load', k, '=', loads[k][0], f'= {float(loads[k][0]):.12f}', 'at s =', loads[k][1])
print('A_PROG A =', A, f'= {float(A):.12f}', '| A < 2:', A < 2, '| tail max H/5 =', f'{float(B / 5):.6f}',
      '| 303964/10^6 > 3/pi^2:', coeff_ok, '| M > claim', claim, ':', M > claim)
print('A_PROG RESULT', 'PASS' if (A < 2 and coeff_ok and M > claim and M == Fr(opt.get('--mass', '276992615/177209344')) * scale) else 'REFUSE')
