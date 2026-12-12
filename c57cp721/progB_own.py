# progB_own.py: independent check of the c57c cover certificate. Own outward interval arithmetic on integers at 2^-120,
# constants from their DEFINITIONS (t = 24575/24576, M = log(49151)/2 by exact atanh series, q = (t/M)^2, R = 1531/2500),
# functions transcribed from the REAL definitions (centerW26Real, arcUnitReal, polarPHiReal, evalP2Real, evalBEReal),
# own forward-mode derivatives + mean-value form with exact dyadic midpoints, bisection fallback; cover by exact volume
# + pairwise interior-disjointness of the leaf boxes of every shard and of the shard roots. Does not use IntervalCore code.
import sys, json, time
from fractions import Fraction as Fr
F = 120; S = 1 << F
def fr(x):  # outward enclosure of a rational
    x = Fr(x); lo = (x.numerator * S) // x.denominator; return (lo, -((-x.numerator * S) // x.denominator))
def fr2(a, b): return (fr(a)[0], fr(b)[1])
def ad(a, b): return (a[0] + b[0], a[1] + b[1])
def sb(a, b): return (a[0] - b[1], a[1] - b[0])
def ng(a): return (-a[1], -a[0])
def ml(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]); return (min(p) >> F, -((-max(p)) >> F))
def sqi(a):
    if a[0] >= 0: return ((a[0] * a[0]) >> F, -((-a[1] * a[1]) >> F))
    if a[1] <= 0: return ((a[1] * a[1]) >> F, -((-a[0] * a[0]) >> F))
    m = max(-a[0], a[1]); return (0, -((-m * m) >> F))
def iv(a):
    if a[0] > 0: return ((S * S) // a[1], -((-S * S) // a[0]))
    raise ZeroDivisionError
def ln_enc(x, N=70):  # log x for x>1 rational, exact bounds by 2*atanh series
    y = (x - 1) / (x + 1); s = Fr(0); yy = y; y2 = y * y
    for k in range(N): s += yy / (2 * k + 1); yy *= y2
    return 2 * s, 2 * s + 2 * yy / ((2 * N + 1) * (1 - y2))
l2 = ln_enc(Fr(2)); lr = ln_enc(Fr(49151, 32768))
MLO, MHI = (15 * l2[0] + lr[0]) / 2, (15 * l2[1] + lr[1]) / 2
TQ = Fr(24575, 24576); R = Fr(1531, 2500)
M = fr2(MLO, MHI); T = fr(TQ); Q = fr2((TQ / MHI) ** 2, (TQ / MLO) ** 2); QT = fr2(TQ / MHI ** 2, TQ / MLO ** 2)
T2 = fr(TQ ** 2); T3 = fr(TQ ** 3); RR = fr(R); I2R = fr(1 / (2 * R)); I8R3 = fr(1 / (8 * R ** 3))
ONE = fr(1); ZERO = (0, 0)
# jets: (value, [grad...])
def jc(v, n): return (v, [ZERO] * n)
def jA(a, b): return (ad(a[0], b[0]), [ad(x, y) for x, y in zip(a[1], b[1])])
def jS(a, b): return (sb(a[0], b[0]), [sb(x, y) for x, y in zip(a[1], b[1])])
def jN(a): return (ng(a[0]), [ng(x) for x in a[1]])
def jK(a, c): return (ml(a[0], c), [ml(x, c) for x in a[1]])  # times constant interval
def jM(a, b): return (ml(a[0], b[0]), [ad(ml(a[0], y), ml(b[0], x)) for x, y in zip(a[1], b[1])])
def jQ(a): t = (2 * a[0][0], 2 * a[0][1]); return (sqi(a[0]), [ml(t, x) for x in a[1]])
def jI(a): w = iv(a[0]); f = ng(sqi(w)); return (w, [ml(f, x) for x in a[1]])
def jP(a, c): return jA(a, jc(c, len(a[1])))  # plus constant
def center(s, u, v):
    qq = jA(jQ(u), jQ(v)); s2 = jQ(s); n = len(s[1])
    A0 = jS(jS(jc(fr(Fr(2, 5)), n), jK(qq, fr(Fr(1, 3)))), jK(s2, fr(Fr(1, 5))))
    B0 = jS(jS(jc(fr(Fr(25, 24)), n), jK(qq, fr(Fr(3, 2)))), jK(s2, fr(Fr(1, 4))))
    return jM(jM(s, A0), u), jN(jM(jM(s, B0), v))
def arcu(arc, tau):
    n = len(tau[1]); t2 = jQ(tau); idn = jI(jP(t2, ONE)); c0 = jM(jS(jc(ONE, n), t2), idn); s0 = jM(jK(tau, fr(2)), idn)
    return [(c0, s0), (jN(s0), c0), (jN(c0), jN(s0)), (s0, jN(c0))][arc]
def polar(cx, cy, ex, ey):
    h = jA(jM(cx, ex), jM(cy, ey)); tp = jS(jM(cx, ey), jM(cy, ex)); tp2 = jQ(tp)
    return jS(jS(jP(h, RR), jK(tp2, I2R)), jK(jQ(tp2), I8R3))
def p2(s, u, v, ex, ey, rho, az, bz, gz, dz):
    n = len(s[1]); Az = az*az - bz*bz; Bz = az*gz - bz*dz; Cz = gz*gz - dz*dz; Ez = az*dz + bz*gz; Fz = 2*gz*dz
    Nz = az*az + bz*bz + 3*(gz*gz + dz*dz)
    c2 = jS(jQ(ex), jQ(ey)); s2 = jK(jM(ex, ey), fr(2)); c3 = jS(jM(c2, ex), jM(s2, ey)); s3 = jA(jM(c2, ey), jM(s2, ex))
    dr = jS(jM(u, c3), jM(v, s3)); di = jA(jM(u, s3), jM(v, c3))
    V = jc(ad(fr(Nz), ml(fr(3 * Bz), Q)), n)
    V = jA(V, jK(jM(s, jS(jK(c2, fr(Bz)), jK(s2, fr(Ez)))), ml(fr(3), T2)))
    V = jS(V, jK(jS(jK(dr, fr(Cz)), jK(di, fr(Fz))), ml(fr(Fr(9, 2)), T3)))
    r2 = jQ(rho); H = jP(jK(r2, QT), T); H2 = jQ(H)
    P = jK(jM(jM(r2, rho), V), fr(8)); P = jS(P, jK(jM(r2, H), fr(4 * Az))); P = jS(P, jK(jM(rho, H2), fr(6 * Bz)))
    return jS(P, jK(jM(H2, H), fr(3 * Cz)))
def be(s, u, v, e1x, e1y, p1, e2x, e2y, p2_):
    A1 = jA(jK(jI(p1), T), jK(p1, QT)); A2 = jA(jK(jI(p2_), T), jK(p2_, QT))
    a1 = (jM(A1, e1x), jN(jM(A1, e1y))); a2 = (jM(A2, e2x), jN(jM(A2, e2y)))
    g1 = (jK(jS(jQ(e1x), jQ(e1y)), Q), jK(jK(jM(e1x, e1y), fr(-2)), Q)); g2 = (jK(jS(jQ(e2x), jQ(e2y)), Q), jK(jK(jM(e2x, e2y), fr(-2)), Q))
    cA = lambda a, b: (jA(a[0], b[0]), jA(a[1], b[1])); cS = lambda a, b: (jS(a[0], b[0]), jS(a[1], b[1]))
    cM = lambda a, b: (jS(jM(a[0], b[0]), jM(a[1], b[1])), jA(jM(a[0], b[1]), jM(a[1], b[0])))
    cK = lambda a, c: (jK(a[0], c), jK(a[1], c))
    D = cS(a1, a2); Sm = cA(a1, a2); gp = cA(g1, g2); gm = cS(g1, g2)
    den = jA(jQ(D[0]), jQ(D[1]))
    if den[0][0] <= 0: return None
    idn = jI(den); Dc = (D[0], jN(D[1])); num = cM(gm, Dc); r = (jM(num[0], idn), jM(num[1], idn))
    half = fr(Fr(1, 2)); Q1 = cS(cK(Sm, half), r); E = cS(cK(gp, half), cM(r, Q1)); D28 = cK(cM(D, D), fr(Fr(1, 8)))
    n = len(s[1])
    m11 = cA(cS((jK(s, T2), jc(ZERO, n)), D28), E)
    m21 = cA(cS((jN(jK(u, T3)), jN(jK(v, T3))), cM(D28, Q1)), cM(r, E))
    return jP(jA(jA(jQ(m11[0]), jQ(m11[1])), jK(jA(jQ(m21[0]), jQ(m21[1])), fr(2))), ng(ONE))
def zok(az, bz, gz, dz): return az*az - bz*bz >= 0 and az*gz - bz*dz >= 0 and gz*gz - dz*dz >= 0
# leaf functions: box = list of (lo, hi) in 2^-120 units; return (side_ok, value jet) where we need value < 0
def jets(box): n = len(box); return [(b, [ONE if j == i else ZERO for j in range(n)]) for i, b in enumerate(box)]
def ext_f(arc, z):
    def f(X):
        s = jK(X[0], fr(Fr(1, 3))); u = jK(X[1], fr(Fr(2, 3))); v = jK(X[2], fr(Fr(2, 3)))
        cx, cy = center(s, u, v); ex, ey = arcu(arc, X[3]); rho = polar(cx, cy, ex, ey)
        if not (rho[0][0] > 0 and rho[0][1] < M[0]): return None
        return p2(s, u, v, ex, ey, rho, *z)
    return f
def suv(X):
    return jP(jK(X[0], fr(Fr(1, 768))), fr(Fr(255, 768))), jK(X[1], fr(Fr(1, 24))), jK(X[2], fr(Fr(1, 24)))
def aux_f(arc, z, ti, fixed=None):  # ti = index of the tau variable; X[3] = d
    def f(X):
        s, u, v = suv(X); ex, ey = arcu(arc, X[ti])
        if fixed is None: cx, cy = center(s, u, v); rho = polar(jA(cx, X[3]), cy, ex, ey)
        else: rho = jc(fixed, len(X))
        if not (rho[0][0] > 0 and rho[0][1] < M[0]): return None
        return p2(s, u, v, ex, ey, rho, *z)
    return f
def be_f(X):
    s, u, v = suv(X); cx, cy = center(s, u, v); cxd = jA(cx, X[3])
    e1x, e1y = arcu(0, X[4]); e2x, e2y = arcu(2, X[5])
    p1 = polar(cxd, cy, e1x, e1y); p2_ = polar(cxd, cy, e2x, e2y)
    if p1[0][0] <= 0 or p2_[0][0] <= 0: return None
    r = be(s, u, v, e1x, e1y, p1, e2x, e2y, p2_)
    return None if r is None else jN(r)  # need -Psi < 0
def prove(f, box, depth=0, stat=None):
    try:
        val = f(jets(box))
        if val is not None:
            if val[0][1] < 0: return True
            mid = [((a + b) // 2, (a + b) // 2) if (a + b) % 2 == 0 else ((a + b) // 2, (a + b) // 2 + 1) for a, b in box]
            mv = f([(m, [ZERO] * 0) for m in mid])
            if mv is not None:
                bound = mv[0][1]
                for g, (a, b) in zip(val[1], box):
                    bound += -((-max(abs(g[0]), abs(g[1])) * (b - a)) >> (F + 1))  # |g| * radius (both 2^-120 scaled), rounded up
                if bound < 0: return True
    except ZeroDivisionError:
        pass
    if depth >= 5: return False
    if stat is not None: stat['bisect'] = stat.get('bisect', 0) + 1
    k = max(range(len(box)), key=lambda i: box[i][1] - box[i][0])
    a, b = box[k]; m = (a + b) // 2
    return prove(f, box[:k] + [(a, m)] + box[k + 1:], depth + 1, stat) and prove(f, box[:k] + [(m, b)] + box[k + 1:], depth + 1, stat)
def leaves(root, cmds, nsplit):  # own recursive preorder decoding
    it = iter(cmds); out = []
    def rec(box):
        c = next(it)
        if c[0] < nsplit:
            lo, hi = box[c[0]]; m = Fr(lo + hi, 2)
            rec(box[:c[0]] + [(lo, m)] + box[c[0] + 1:]); rec(box[:c[0]] + [(m, hi)] + box[c[0] + 1:])
        else: out.append((box, c))
    rec(root)
    if next(it, None) is not None: raise ValueError('extra commands')
    return out
def tiles(root, boxes):  # exact: inside root, interior-disjoint, total volume = root volume (zero-width dims ignored)
    act = [i for i in range(len(root)) if root[i][1] > root[i][0]]
    vol = lambda b: __import__('math').prod(b[i][1] - b[i][0] for i in act)
    if any(b[i][0] < root[i][0] or b[i][1] > root[i][1] for b in boxes for i in range(len(root))): return False
    if any(b[i] != root[i] for b in boxes for i in range(len(root)) if i not in act): return False
    if sum(vol(b) for b in boxes) != vol(root): return False
    k = act[0]; order = sorted(range(len(boxes)), key=lambda j: boxes[j][k][0]); live = []
    for j in order:
        b = boxes[j]; live = [x for x in live if boxes[x][k][1] > b[k][0]]
        for x in live:
            if all(boxes[x][i][0] < b[i][1] and b[i][0] < boxes[x][i][1] for i in act): return False
        live.append(j)
    return True
U = 2 ** 34
def ext_box(r): return [(Fr(r[i][0], U), Fr(r[i][0] + r[i][1], U)) for i in range(3)] + [(Fr(r[3][0], U) - Fr(1, 2), Fr(r[3][0] + r[3][1], U) - Fr(1, 2))]
def int_box(r): return [(Fr(a, U), Fr(a + w, U)) for a, w in r]
def todyad(box): return [(fr(a)[0], fr(b)[1]) for a, b in box]
if __name__ == '__main__':
    t0 = time.time(); Cj = json.load(open(sys.argv[1])); red = sys.argv[2] if len(sys.argv) > 2 else ''
    sh = Cj['shards']; fails = 0; st = {}; cnt = {}
    if red == 'drop1': sh['ext01_0_ok']['cmds'] = sh['ext01_0_ok']['cmds'][:7] + sh['ext01_0_ok']['cmds'][8:]
    if red == 'badz':
        for nm, s in sh.items():
            if s['kind'] == 'aux': s['cmds'] = [[c[0], c[1], c[2], c[3] // 2, c[4]] if c[0] == 5 else c for c in s['cmds']]
    Rq = lambda x: Fr(x)
    for nm, s in sorted(sh.items()):
        kind = s['kind']; root = ext_box(s['root']) if kind == 'ext' else int_box(s['root'])
        try: L = leaves(root, s['cmds'], {'ext': 4, 'aux': 5, 'slide': 6}[kind])
        except (StopIteration, ValueError): fails += 1; print('FAIL decode', nm); continue
        if not tiles(root, [b for b, c in L]): fails += 1; print('FAIL tiling', nm)
        for box, c in L:
            tag = c[0]; key = (kind, tag); cnt[key] = cnt.get(key, 0) + 1; ok = False
            if kind == 'ext' and tag == 4:  # (2/3 - s^2/2)^2 < u^2 + v^2 on the box (s, u, v >= 0, s <= 1/3)
                s0 = box[0][0] / 3; ok = (Fr(2, 3) - s0 * s0 / 2) ** 2 < (2 * box[1][0] / 3) ** 2 + (2 * box[2][0] / 3) ** 2
            elif kind == 'ext' and tag == 5: ok = box[0][0] >= Fr(255, 256) and box[1][1] <= Fr(1, 16) and box[2][1] <= Fr(1, 16)
            elif kind == 'ext' and tag == 6: ok = zok(*c[1:]) and prove(ext_f(s['arc'], c[1:]), todyad(box), 0, st)
            elif kind == 'aux' and tag == 5: ok = zok(*c[1:]) and prove(aux_f(s['arc'], c[1:], 4), todyad(box), 0, st)
            elif kind == 'slide' and tag == 6: ok = zok(*c[1:]) and prove(aux_f(0, c[1:], 4), todyad(box), 0, st)
            elif kind == 'slide' and tag == 7: ok = zok(*c[1:]) and prove(aux_f(2, c[1:], 5), todyad(box), 0, st)
            elif kind == 'slide' and tag == 8: ok = prove(be_f, todyad(box), 0, st)
            if not ok: fails += 1; print('FAIL leaf', nm, tag, [float(x[0]) for x in box][:6]) if fails < 20 else None
    # shard roots tile the stated domains
    half = Fr(1, 2); dl = Fr(1, 4096); tc = Fr(1, 32); u3 = [(Fr(0), Fr(1))] * 3
    for a in range(4):
        rs = [ext_box(s['root']) for s in sh.values() if s['kind'] == 'ext' and s['arc'] == a]
        if not tiles(u3 + [(-half, half)], rs): fails += 1; print('FAIL ext roots', a)
    rs = [int_box(s['root']) for s in sh.values() if s['kind'] == 'slide']
    if not tiles(u3 + [(-dl, dl), (-tc, tc), (-tc, tc)], rs): fails += 1; print('FAIL slide roots')
    need = [(1, u3 + [(-dl, dl), (-half, half)]), (3, u3 + [(-dl, dl), (-half, half)]), (0, u3 + [(-dl, -dl), (-half, half)]),
            (2, u3 + [(dl, dl), (-half, half)]), (0, u3 + [(-dl, dl), (-half, -tc)]), (0, u3 + [(-dl, dl), (tc, half)]),
            (2, u3 + [(-dl, dl), (-half, -tc)]), (2, u3 + [(-dl, dl), (tc, half)])]
    have = [(s['arc'], int_box(s['root'])) for s in sh.values() if s['kind'] == 'aux']
    for w in need:
        if w not in have: fails += 1; print('FAIL aux domain', w[0])
    # single-box checks: C1 (arcs 1,3, rho = 16/25), M1 (arcs 0,2, rho = 3/5), M2 (dPsi/drho_i < 0)
    sb_ = todyad(u3 + [(Fr(0), Fr(0)), (-tc, tc)])
    singles = [prove(aux_f(1, (256, -1, 126, 2), 4, fr(Fr(16, 25))), sb_, 0, st), prove(aux_f(3, (256, 1, 121, -2), 4, fr(Fr(16, 25))), sb_, 0, st),
               prove(aux_f(0, (256, 1, 104, -2), 4, fr(Fr(3, 5))), sb_, 0, st), prove(aux_f(2, (256, -1, 95, 2), 4, fr(Fr(3, 5))), sb_, 0, st)]
    def m2(box, depth=0):  # box: s,u,v,tau1,tau2,rho1,rho2 ; jets in rho1, rho2 only
        s0, u0, v0, t1, t2, r1, r2 = box
        sJ, uJ, vJ = (s0, [ZERO] * 2), (u0, [ZERO] * 2), (v0, [ZERO] * 2)
        e1x, e1y = arcu(0, (t1, [ZERO] * 2)); e2x, e2y = arcu(2, (t2, [ZERO] * 2))
        try:
            r = be(sJ, uJ, vJ, e1x, e1y, (r1, [ONE, ZERO]), e2x, e2y, (r2, [ZERO, ONE]))
            if r is not None and r[1][0][1] < 0 and r[1][1][1] < 0: return True
        except ZeroDivisionError: pass
        if depth >= 9: return False
        k = max(range(7), key=lambda i: box[i][1] - box[i][0]); a, b = box[k]; m = (a + b) // 2
        return m2(box[:k] + [(a, m)] + box[k + 1:], depth + 1) and m2(box[:k] + [(m, b)] + box[k + 1:], depth + 1)
    singles.append(m2(todyad([(Fr(255, 768), Fr(256, 768)), (Fr(0), Fr(1, 24)), (Fr(0), Fr(1, 24)), (-tc, tc), (-tc, tc), (Fr(3, 5), Fr(5, 8)), (Fr(3, 5), Fr(5, 8))])))
    if not all(singles): fails += 1; print('FAIL singles', singles)
    print('M in [%.15f, %.15f]' % (float(MLO), float(MHI)), 'leaves', sorted(cnt.items()), 'bisections', st, 'singles', singles)
    print('RESULT B %s %d failures %.0f s' % ('PASS' if fails == 0 else 'FAIL', fails, time.time() - t0))
