"""101a replay, identities, program A: own sparse polynomial class over Fractions (no sympy, no grid);
each identity of PROOF.md is expanded symbolically from the TEXT and both sides are compared coefficient by
coefficient. usage: idA_symbolic.py [red]   red in: slope cut"""
import sys
from fractions import Fraction as Fr

class P:
    def __init__(s, t=None): s.t = {k: v for k, v in (t or {}).items() if v != 0}
    @staticmethod
    def c(x): return P({(): Fr(x)})
    @staticmethod
    def v(name): return P({((name, 1),): Fr(1)})
    def _w(o): return o if isinstance(o, P) else P.c(o)
    def __add__(s, o):
        o = P._w(o); t = dict(s.t)
        for k, v in o.t.items(): t[k] = t.get(k, 0) + v
        return P(t)
    __radd__ = __add__
    def __neg__(s): return P({k: -v for k, v in s.t.items()})
    def __sub__(s, o): return s + (-P._w(o))
    def __rsub__(s, o): return P._w(o) - s
    def __mul__(s, o):
        o = P._w(o); t = {}
        for k1, v1 in s.t.items():
            for k2, v2 in o.t.items():
                d = dict(k1)
                for n, e in k2: d[n] = d.get(n, 0) + e
                k = tuple(sorted(d.items())); t[k] = t.get(k, 0) + v1 * v2
        return P(t)
    __rmul__ = __mul__
    def __pow__(s, n):
        out = P.c(1)
        for _ in range(n): out = out * s
        return out
    def __eq__(s, o): return (s - P._w(o)).t == {}

red = sys.argv[1] if len(sys.argv) > 1 else None
V = {n: P.v(n) for n in "p d n Q r e x m h H v l P0 Z S2 w iL ds eta g d0 z a".split()}
p, d, n, Q, r, e, x, m, h, H, v, l, P0, Z, S2, w, iL, ds, eta, g, d0, z, a = V.values()
pairs = lambda y: y * (y - 1) * Fr(1, 2)
res = []
def ident(name, L, R): res.append((name, L == R))
# (1): sum m_i(m_i-1) with sum m_i = n, sum m_i^2 = Q, p parts
ident("(1) greedy partition", Q - n, p * d * (d - 1) + (2 * d - 1) * (n - p * d) + (Q - 2 * d * n + p * d * d))
ident("(1) slope 2d", p * d * (d - 1) + (2 * d - 1) * (n - p * d) + (n - p * d), p * d * (d - 1) + 2 * d * (n - p * d))
ident("(1) slope 2(d-1)", p * d * (d - 1) + (2 * d - 1) * (n - p * d) - (n - p * d), p * d * (d - 1) + 2 * (d - 1) * (n - p * d))
ident("(2) one clique", pairs(r - d + n) - pairs(r - d) - (r - 1) * (n - d) + n * d, (r - 1) * d + n * (n + 1) * Fr(1, 2))
ident("two cliques cut", pairs(2 * r - d - e) - pairs(r - d) - pairs(r - e) - (r - 1) * (r - d - e),
      r - d - e + (0 if red == "cut" else d * e))
# (4), multiplied by (1-x) r^2: d = x r, n = m r high arrivals
ident("(4) row charge", (r - 1) * (x * r) + (m * r) * (m * r + 1) * Fr(1, 2) - (m * r) * (x * r),
      (1 - x) * r * r * x + r * r * (m * m * Fr(1, 2) - m * x + x * x) + r * (m * Fr(1, 2) - x))
ident("clique pairs", (r - x * r) * (r - x * r - 1), r * (r - 1) - (2 * r - 1) * (x * r) + r * r * x * x)
for neg in (False, True):
    N = H * r - l
    slope = 2 * H if neg else 2 * (H - 1)
    if red == "slope" and not neg: slope = 2 * H
    others = (r - 1) * (r * H * (H - 1) - slope * l)
    Wb = h * r * (r - 1) - (2 * r - 1) * v + r * r * Z - 2 * P0
    Cl = (H - h) * r * (r - 1) - (2 * r - 1) * (l - v) + r * r * S2
    last = 2 * (r - H) * l if neg else -2 * (H - 1) * l
    ident("(7) signed count l%s0" % ("<" if neg else ">="), N * (N - 1) - others - Wb - Cl,
          2 * P0 + r * H * (H - 1) + l * l - r * r * S2 + last - r * r * Z)
mm = a - iL - g * g * Fr(1, 2); jj = 2 * e * iL + g * d0; k0 = eta + ds + e * e * iL + (d0 * d0 + z * z) * Fr(1, 2)
ident("(10) from (6)+(9)", (w + e) ** 2 * iL + ds + eta + (g * w + d0) ** 2 * Fr(1, 2) + z * z * Fr(1, 2) - a * w * w,
      -mm * w * w + jj * w + k0)
bad = [nm for nm, ok in res if not ok]
for nm in bad: print("FAILED:", nm)
print("RESULT A-ident %s red=%s %d identities, %d failed" % ("FAIL" if bad else "PASS", red, len(res), len(bad)))
sys.exit(1 if bad else 0)
