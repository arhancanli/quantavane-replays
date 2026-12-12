"""101a replay, identities, program B (written separately): exact integer/Fraction evaluation on a full grid.
Every side below has degree <= 2 in each variable (each variable sits in at most two linear factors of any
product), so two polynomials that agree on a grid of 3 distinct nodes per variable are equal; we use 4 nodes
(5, 6, 8, 13) where <= 8 variables and 3 nodes (2, 7, 9) for the 9-variable (10). usage: idB_grid.py [red]"""
import sys
from fractions import Fraction as Fr
from itertools import product
red = sys.argv[1] if len(sys.argv) > 1 else None
def grid(name, nv, fn, nodes=(5, 6, 8, 13)):
    for pt in product(nodes, repeat=nv):
        lhs, rhs = fn(*pt)
        if lhs != rhs: return (name, False, len(nodes)**nv)
    return (name, True, len(nodes)**nv)
C2 = lambda y: Fr(y * (y - 1), 2)
out = []
out.append(grid("(1)", 4, lambda p, d, n, Q: (Q - n, p*d*d - p*d + (2*d - 1)*(n - p*d) + Q - 2*d*n + p*d*d)))
out.append(grid("(2)", 3, lambda r, d, n: (C2(r - d + n) - C2(r - d) - (r - 1)*(n - d) + n*d, (r - 1)*d + Fr(n*(n + 1), 2))))
out.append(grid("cut", 3, lambda r, d, e: (C2(2*r - d - e) - C2(r - d) - C2(r - e) - (r - 1)*(r - d - e),
                                          r - d - e + (0 if red == "cut" else d*e))))
out.append(grid("(4)", 3, lambda r, x, m: ((r - 1)*x*r + Fr(m*r*(m*r + 1), 2) - m*x*r*r,
                                          (1 - x)*x*r*r + r*r*(Fr(m*m, 2) - m*x + x*x) + r*(Fr(m, 2) - x))))
def signed(neg):
    def fn(r, h, H, v, l, P0, Z, S2):
        N = H*r - l
        sl = 2*H if (neg or red == "slope") else 2*H - 2
        oth = (r - 1)*(r*H*(H - 1) - sl*l)
        lhs = N*N - N - oth - (h*r*r - h*r - (2*r - 1)*v + r*r*Z - 2*P0) - ((H - h)*(r*r - r) - (2*r - 1)*(l - v) + r*r*S2)
        rhs = 2*P0 + r*H*H - r*H + l*l - r*r*S2 + (2*(r - H)*l if neg else -2*(H - 1)*l) - r*r*Z
        return lhs, rhs
    return fn
out.append(grid("(7) l>=0", 8, signed(False)))
out.append(grid("(7) l<0", 8, signed(True)))
def q10(w, e, iL, ds, eta, g, d0, z, a):
    lhs = (w + e)**2*iL + ds + eta + Fr((g*w + d0)**2, 2) + Fr(z*z, 2) - a*w*w
    rhs = -(a - iL - Fr(g*g, 2))*w*w + (2*e*iL + g*d0)*w + eta + ds + e*e*iL + Fr(d0*d0 + z*z, 2)
    return lhs, rhs
out.append(grid("(10)", 9, q10, nodes=(2, 7, 9)))
bad = [o for o in out if not o[1]]
for o in bad: print("FAILED:", o[0])
print("RESULT B-ident %s red=%s %d identities (%d grid points), %d failed" %
      ("FAIL" if bad else "PASS", red, len(out), sum(o[2] for o in out), len(bad)))
sys.exit(1 if bad else 0)
