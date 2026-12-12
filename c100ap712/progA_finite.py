#!/usr/bin/env python3
"""Program A (finite part) for teorth/optimizationproblems#712 (100a, RoeTriangle25).

Line-by-line Python transcription of C100aNative/Cube.lean (Poly: val, bump, plus, timesBit,
mono, check) and C100aNative/Check.lean (Probe.dist, Row.good, Row.insert, Probe.ok, Cert.ok,
Parse.decode) at AndreRoehrig/optimization-constants-certificates@6e758e69, run on their
certificate.txt. Python ints are exact; Lean Int division does not occur in these files.
Poly: const c = Python int, fork p q = Python tuple (p, q).

usage: progA_finite.py certificate.txt [red]
reds: tri    = third vertex of the first triangle row of block 0 replaced by another site
      tight:<b>:<delta> = bound of block b lowered by delta, block 0 raised by delta (sum B kept)
"""
import sys, time
sys.setrecursionlimit(10000)

K = 3259431439498837553
B = 1774026108646060329
G = 25766807536488664
A = -105841348103372384

# ---------------- Cube.lean ----------------
def bump(c, p):
    if isinstance(p, int):
        return c + p
    return (bump(c, p[0]), p[1])

def plus(p, q):
    if isinstance(p, int):
        return q if p == 0 else bump(p, q)
    if isinstance(q, int):
        return p if q == 0 else bump(q, p)
    return (plus(p[0], q[0]), plus(p[1], q[1]))

def timesBit(i, p):
    if i == 0:
        if isinstance(p, int):
            return (0, p)
        return (0, plus(p[0], p[1]))
    if isinstance(p, int):
        return 0 if p == 0 else (timesBit(i - 1, p), 0)
    return (timesBit(i - 1, p[0]), timesBit(i - 1, p[1]))

def mono(c, s):
    p = c
    for i in reversed(s):          # List.foldr (fun i p => p.timesBit i) (const c) s
        p = timesBit(i, p)
    return p

def check(bound, n, p):
    if isinstance(p, int):
        return p <= bound
    if n == 0:
        return False
    return check(bound, n - 1, p[0]) and check(bound, n - 1, plus(p[0], p[1]))

# ---------------- Check.lean ----------------
class Probe:
    def __init__(s, depth, sx, sy, bound):
        s.depth, s.sx, s.sy, s.bound, s.pts, s.rows = depth, sx, sy, bound, [], []
    def pt(s, i):
        return s.pts[i] if i < len(s.pts) else (0, 0, 0, 0)
    def dist(s, i, j):
        x, y = s.pt(i), s.pt(j)
        a, b, c, d = x[0]-y[0], x[1]-y[1], x[2]-y[2], x[3]-y[3]
        return (s.sx*(a*a+33*b*b) + s.sy*(c*c+33*d*d), 2*(s.sx*a*b + s.sy*c*d))

def row_good(P, scale, r):
    if r[0] in ('one', 'two'):
        return True
    if r[0] == 'tri':
        _, w, i, j, k = r
        unit = (scale, 0)
        return P.dist(i, j) == unit and P.dist(j, k) == unit and P.dist(k, i) == unit
    _, w, s, t = r
    ps = list(zip(s, t))
    return len(s) == len(t) and all(P.dist(a[0], b[0]) == P.dist(a[1], b[1]) for a in ps for b in ps)

def row_insert(p, r):
    if r[0] == 'one': return plus(p, mono(r[1], [r[2]]))
    if r[0] == 'two': return plus(p, mono(r[1], [r[2], r[3]]))
    if r[0] == 'tri': return plus(p, mono(r[1], [r[2], r[3], r[4]]))
    return plus(plus(p, mono(r[1], r[2])), mono(-r[1], r[3]))

def row_single(r): return r[1] if r[0] == 'one' else 0
def row_pair(P, r): return (P.dist(r[2], r[3]), r[1]) if r[0] == 'two' else None

def probe_poly(P):
    p = 0
    for r in P.rows:               # foldl Row.insert (const 0)
        p = row_insert(p, r)
    return p

def toInt(s):
    t = s[1:] if s[:1] == '-' else s
    if not t.isdigit(): raise ValueError(s)
    return int(s)

def toNat(s):
    if not s.isdigit(): raise ValueError(s)
    return int(s)

def parse_row(tok):
    if tok[0] == 'S' and len(tok) == 3: return ('one', toInt(tok[1]), toNat(tok[2]))
    if tok[0] == 'S' and len(tok) == 4: return ('two', toInt(tok[1]), toNat(tok[2]), toNat(tok[3]))
    if tok[0] == 'S' and len(tok) == 5: return ('tri', toInt(tok[1]), toNat(tok[2]), toNat(tok[3]), toNat(tok[4]))
    if tok[0] == 'M' and len(tok) == 3:
        ids = [max(ord(c) - 65, 0) for c in tok[2]]
        n = len(ids) // 2
        return ('move', toInt(tok[1]), ids[:n], ids[n:])
    raise ValueError('row')

def decode(text):
    den, *lines = text.split('\n')
    sc = toNat(den)
    probes, weights, active = [], [], None
    for line in lines:
        if line == '': continue
        tok = line.split(' ')
        if tok[0] == 'P' and len(tok) == 5:
            if active is not None: probes.insert(0, active)
            active = Probe(toNat(tok[1]), toNat(tok[2]), toNat(tok[3]), toInt(tok[4]))
        elif tok[0] == 'W' and len(tok) == 4:
            weights.insert(0, ((toInt(tok[1]), toInt(tok[2])), toInt(tok[3])))
        elif tok[0] in ('M', 'S'):
            if active is None: raise ValueError('row before probe')
            active.rows.insert(0, parse_row(tok))
        elif len(tok) == 4:
            if active is None: raise ValueError('point before probe')
            active.pts.append(tuple(toInt(x) for x in tok))
        else:
            raise ValueError('bad line')
    if active is not None: probes.insert(0, active)
    return sc, probes, list(reversed(weights))

def coeffs(ws):
    d = {}
    for q, w in ws: d[q] = d.get(q, 0) + w
    return d

def same_sums(u, v):              # (u++v).all fun w => coeff w.1 u == coeff w.1 v
    cu, cv = coeffs(u), coeffs(v)
    return all(cu.get(q, 0) == cv.get(q, 0) for q, _ in u + v)

def main():
    path = sys.argv[1]; red = sys.argv[2] if len(sys.argv) > 2 else ''
    t0 = time.time()
    sc, blocks, shells = decode(open(path).read())
    order = list(reversed(blocks))  # file order, for naming
    if red == 'tri':
        P = order[0]; i = max(k for k, r in enumerate(P.rows) if r[0] == 'tri'); r = P.rows[i]  # rows are stored reversed: this is the first tri row in the file
        alt = next(x for x in range(len(P.pts)) if x not in r[2:5])
        P.rows[i] = ('tri', r[1], r[2], r[3], alt)
    elif red.startswith('tight'):
        _, b, delta = red.split(':'); b, delta = int(b), int(delta)
        order[b].bound -= delta; order[0].bound += delta
    single = sum(row_single(r) for P in blocks for r in P.rows)
    bound = sum(P.bound for P in blocks)
    total = sum(w for _, w in shells)
    pairs = [x for P in blocks for x in (row_pair(P, r) for r in P.rows) if x is not None]
    ss = same_sums(pairs, shells)
    print(f'decode: scale={sc} blocks={len(blocks)} shells={len(shells)} rows={sum(len(P.rows) for P in blocks)}')
    print(f'single==K {single == K}  bound==B {bound == B}  total==G {total == G}  sameSums {ss}  scale>0 {sc > 0}')
    allok = sc > 0 and single == K and bound == B and total == G and ss
    for bi, P in enumerate(order):
        t1 = time.time()
        good = all(row_good(P, sc, r) for r in P.rows)
        ok = good and check(P.bound, P.depth, probe_poly(P))
        print(f'block {bi}: depth={P.depth} pts={len(P.pts)} rows={len(P.rows)} good={good} check={ok} ({time.time()-t1:.1f} s)', flush=True)
        allok = allok and ok
    print(f'RESULT A-finite {"PASS" if allok else "FAIL"} red={red or "none"} {time.time()-t0:.0f} s')

if __name__ == '__main__':
    main()
