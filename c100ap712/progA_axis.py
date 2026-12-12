#!/usr/bin/env python3
"""Program A (frequency part + root) for teorth/optimizationproblems#712 (100a).

Line-by-line Python transcription of C100aNative/Jet.lean (polynomial pieces for J0, residual,
validate, generate) and C100aNative/Radial.lean (rd, goodRadius, setup, horner, sample, slack,
safe, cover, cell, verify) at AndreRoehrig/optimization-constants-certificates@6e758e69, run on
the shells of their certificate.txt; then the bracket of C100a/Spectrum.lean (cutoff between
0.549921200356063 and 0.549921200356064) in exact rationals.
Lean Int '/' is Euclidean division; every divisor below is positive, so it equals Python '//'.
Nat.sqrt = math.isqrt; Int.toNat of a negative number = 0.

usage: progA_axis.py certificate.txt [red]
reds: Araise:<x> = A replaced by A + x (a stronger frequency floor)
      flip = sign of the largest |w| shell weight flipped
"""
import sys, time, math
from fractions import Fraction

K = 3259431439498837553; B = 1774026108646060329; G = 25766807536488664; A = -105841348103372384
# Jet.lean
factor = 10**40; tolerance = 10**15
def derivAux(i, p): return [(i + k) * a for k, a in enumerate(p)]
def diff(p): return derivAux(1, p[1:])
def add(p, q):
    n = max(len(p), len(q)); return [(p[k] if k < len(p) else 0) + (q[k] if k < len(q) else 0) for k in range(n)]
def times(k, p): return [k * a for a in p]
def norm1(p): return sum(abs(a) for a in p)
def initial(p): return p[0] if p else 0
def residual(n, p):
    q = add(diff(diff(p)), p)
    return add(add(times(n, q), [0] + q), diff(p))
def validPiece(n, p):
    r = residual(n, p)
    return (n != 0 or initial(r) == 0) and norm1(r) <= tolerance and norm1(diff(p)) <= 3 * factor and len(p) <= 40
def piece(tbl, i): return tbl[i] if i < len(tbl) else []
def connected(tbl, n):
    p = piece(tbl, n)
    if n == 0: return initial(p) == factor and initial(diff(p)) == 0
    return initial(p) == sum(piece(tbl, n - 1)) and initial(diff(p)) == sum(diff(piece(tbl, n - 1)))
def matchesAtOne(p):
    return 75 * factor <= 100 * sum(p) <= 77 * factor and -45 * factor <= 100 * sum(diff(p)) <= -43 * factor
def validate(tbl):
    return len(tbl) > 0 and matchesAtOne(piece(tbl, 0)) and all(connected(tbl, i) and validPiece(i, piece(tbl, i)) for i in range(len(tbl)))
def generatePiece(n, a, b):
    p = [a, b]
    for k in range(32):
        u, v, z = k + 1, k + 2, n
        if n == 0: r = (-p[k]) // (v * v)
        else: r = (-(z * p[k] + u * u * p[k + 1] + (0 if k == 0 else p[k - 1]))) // (z * u * v)
        p.append(r)
    return p
def generate(size):
    a, b, t = factor, 0, []
    for n in range(size):
        p = generatePiece(n, a, b); a = sum(p); b = sum(diff(p)); t.append(p)
    return t
# Radial.lean
stop = 12288; steps = 65536; rs = 1099511627776; grid = steps * rs; length = 36865
guardBand = 10**12; curvature = 22000000000000000000; rootScale = 10**33
rootFloor = 5744562646538028659850611468218929
def lower(q): return q[0] * rootScale + q[1] * (rootFloor + 1 if q[1] < 0 else rootFloor)
def upper(q): return q[0] * rootScale + q[1] * (rootFloor if q[1] < 0 else rootFloor + 1)
def toNat(x): return x if x > 0 else 0
def rd(sc, q): return math.isqrt(toNat(lower(q) * rs**2 // (sc * rootScale)))
def goodRadius(sc, q):
    r = rd(sc, q)
    return r * r * (sc * rootScale) <= lower(q) * rs**2 and upper(q) * rs**2 <= (r + 1)**2 * (sc * rootScale) \
        and rs <= r * stop and r * stop < length * rs
def tailCost(z): return math.isqrt(abs(z[1])**2 * rs // (z[0] * stop)) + 1
def costOK(z): return abs(z[1])**2 * rs <= tailCost(z)**2 * (z[0] * stop)
def second(z): return abs(z[1]) * (z[0] + 1)**2
def setup(sc, shells, terms, Aval):
    return sc > 0 and all(goodRadius(sc, w[0]) for w in shells) and all(costOK(z) for z in terms) and \
        sum(tailCost(z) for z in terms) <= -Aval and sum(second(z) for z in terms) <= curvature * rs**2 and \
        sum(abs(z[1]) for z in terms) <= 10**19
def horner(z, p):
    acc = 0
    for a in reversed(p): acc = a + (z * acc) // grid     # a + z * horner z p / grid
    return acc
def sample(tbl, z): return horner(z % grid, piece(tbl, z // grid))
def slack(tbl, ws, k, Aval): return sum(t[1] * sample(tbl, t[0] * k) for t in ws) - (Aval + guardBand) * factor
def safe(d, v): return curvature * d * d * factor <= 8 * v * steps**2
def cover(tbl, ws, level, l, r, vl, vr, Aval, stat):
    if safe(r - l, vl) and safe(r - l, vr): return True
    if level == 0: return False
    mid = (l + r) // 2; vm = slack(tbl, ws, mid, Aval); stat[0] += 1
    return cover(tbl, ws, level - 1, l, mid, vl, vm, Aval, stat) and cover(tbl, ws, level - 1, mid, r, vm, vr, Aval, stat)

def main():
    path = sys.argv[1]; red = sys.argv[2] if len(sys.argv) > 2 else ''
    t0 = time.time(); lines = open(path).read().split('\n'); sc = int(lines[0])
    shells = [((int(f[1]), int(f[2])), int(f[3])) for f in (l.split(' ') for l in lines) if f[0] == 'W' and len(f) == 4]
    Aval = A
    if red.startswith('Araise'): Aval = A + int(red.split(':')[1])
    if red == 'flip':
        i = max(range(len(shells)), key=lambda k: abs(shells[k][1])); shells[i] = (shells[i][0], -shells[i][1])
    terms = [(rd(sc, q), w) for q, w in shells]
    su = setup(sc, shells, terms, Aval)
    tbl = generate(length); va = len(tbl) == length and validate(tbl)
    print(f'shells={len(shells)} setup={su} table validate={va} ({time.time()-t0:.0f} s)', flush=True)
    ok = su and va; stat = [0]; minv = None; badcell = None
    for i in range(stop):
        l, r = i * steps, (i + 1) * steps
        vl, vr = slack(tbl, terms, l, Aval), slack(tbl, terms, r, Aval)
        minv = vl if minv is None or vl < minv else minv
        if not cover(tbl, terms, 16, l, r, vl, vr, Aval, stat):
            ok = False; badcell = i; break
    print(f'cells checked={i+1 if badcell is None else badcell} subdivisions={stat[0]} first failing cell={badcell} '
          f'min endpoint slack/factor={minv / factor:.6e}')
    lo, hi = Fraction(549921200356063, 10**15), Fraction(549921200356064, 10**15)
    q = lambda d: (G - A) * d * d + (K + A) * d - B         # cutoff = positive root of q
    br = q(lo) < 0 < q(hi)
    print(f'bracket 0.549921200356063 < cutoff < 0.549921200356064: {br}')
    print(f'RESULT A-axis {"PASS" if ok and br else "FAIL"} red={red or "none"} {time.time()-t0:.0f} s')

if __name__ == '__main__':
    main()
