"""Program B for 42a (#726), written apart from program A: our own outward-rounded interval class at binary
precision 2^-120 (not the certificate's 10^-12 decimal fixed point), constants re-derived from their
definitions (q = 12583/25000, r = 1/sqrt2, xi = q^2 - 1/4, ...), exact integer square roots, the leaf
inequalities of each rule evaluated on the exact dyadic box, and the COVER proved geometrically (guillotine
tiling of the unit 7-cube by the leaves of each slab + exact volume 1), not by replaying the merge stack.
Input cert42a.json. Prints RESULT B ..."""
import json, os, sys, math, collections
from fractions import Fraction as F
sys.setrecursionlimit(10000)
P = 120; ONE = 1 << P
def fl(n, d): return n // d
def ce(n, d): return -((-n) // d)
class I:
    __slots__ = ('a', 'b')
    def __init__(s, a, b): assert a <= b; s.a, s.b = a, b
    @staticmethod
    def q(n, d=1): return I(fl(n*ONE, d), ce(n*ONE, d))
    @staticmethod
    def p(x): return I(x, x)
    def __add__(s, o): return I(s.a+o.a, s.b+o.b)
    def __sub__(s, o): return I(s.a-o.b, s.b-o.a)
    def __neg__(s): return I(-s.b, -s.a)
    def __mul__(s, o):
        c = (s.a*o.a, s.a*o.b, s.b*o.a, s.b*o.b); return I(min(c) >> P, -((-max(c)) >> P))
    def __truediv__(s, o):
        if not (o.a > 0 or o.b < 0): raise ZeroDivisionError
        c = [(x*ONE, y) for x in (s.a, s.b) for y in (o.a, o.b)]
        return I(min(fl(n, d) if d > 0 else fl(-n, -d) for n, d in c), max(ce(n, d) if d > 0 else ce(-n, -d) for n, d in c))
    def sq(s):
        if s.a >= 0: lo, hi = s.a*s.a, s.b*s.b
        elif s.b <= 0: lo, hi = s.b*s.b, s.a*s.a
        else: lo, hi = 0, max(s.a*s.a, s.b*s.b)
        return I(lo >> P, -((-hi) >> P))
    def sqrt(s):  # sqrt of max(x,0)
        lo = math.isqrt(s.a*ONE) if s.a > 0 else 0
        hi = 0
        if s.b > 0:
            n = s.b*ONE; hi = math.isqrt(n); hi += hi*hi < n
        return I(lo, hi)
    def clamp(s): return I(max(0, s.a), max(0, s.b))
    def H(s): return I(s.b, s.b)   # an upper bound used as a point
def dec12(n): return I.q(n, 10**12)
one = I.q(1); two = I.q(2); half = I.q(1, 2)
q = I.q(12583, 25000); q2 = q.sq()
r = I.q(1, 2).sqrt()                      # 1/sqrt2 enclosure
xi = q2 - I.q(1, 4); cI = I.q(9653, 10000); omc = one - cI; ym = I.q(44, 100)
denV = r + one / r; m3 = I.q(1371142, 10**6)
c0Hi = ((r + I.q(15, 100)) / I.q(2, 3)).b + max((one / (one - r)).b, 2*ONE)
def dy(i, s): return I((i << P) >> s, ((i+1) << P) >> s)
def m2a(cn, cdn, sHi, q0Hi, wSubLo, tTermHi, gamM, vM):
    cSh = I.q(cn, cdn); coeff = I.q(cdn*cdn - 3*cn*cdn + 3*cn*cn, 3*cdn*cdn)
    b2r = (cSh * ((gamM - r) * vM)).b + (I.p(sHi) * (coeff * I.p(q0Hi))).sqrt().b
    return ((one - I.p(wSubLo) + I.p(4*b2r) + I.p(tTermHi)) / I.q(5)).b
def m2hi(mode, sHi, q0Hi, remVarHi, vHi, wSubLo, tTermHi, mNorm, gamM, vM):
    if mode == 1:
        rg = r * gamM
        if not rg.a > 0: return mNorm.b
        b2g = ((I.p(sHi) * (I.p(remVarHi) * I.p(vHi))) / I.q(12)).sqrt().b
        cg = two / rg
        return ((one - I.p(wSubLo) + I.p(tTermHi) + cg * I.p(b2g)) / (one + cg)).b
    sh = {2: (0, 1), 3: (1, 5), 4: (2, 5), 5: (1, 2)}.get(mode)
    return m2a(*sh, sHi, q0Hi, wSubLo, tTermHi, gamM, vM) if sh else mNorm.b
def leaf(t, iHi, vLo, vHi, b, rule, mode, er, ei, mr, mi):
    v = vLo + dy(b[0], b[1]) * (vHi - vLo); invK = dy(b[2], b[3]) * iHi; th = dy(b[4], b[5]); z = dy(b[6], b[7])
    uRe = two * dy(b[8], b[9]) - one; h = cI + dy(b[10], b[11]) * omc; yIm = two * ym * dy(b[12], b[13]) - ym
    yRe = (one - yIm.sq()).sqrt(); s = r + t; vM = v - s * invK; mNorm = one - v / r + (th * t) / r
    if not (vM.a > 0 and mNorm.a > 0 and v.a > 0): return False
    gam = mNorm / v; gamM = mNorm / vM
    if not (gam.a > 0 and gamM.a > 0): return False
    thDiffLo = max(0, (th - invK).a)
    subTh = (two * q2) * ((one + r) * (I.p(thDiffLo) * I.p(t.a)))
    q0Raw = two * (xi * vM) + two * ((one - invK) * t) - I.p(subTh.a)
    remNum = q0Raw - (gamM - r).sq() * vM
    if rule == 0: return remNum.b < 0
    q0Hi = max(0, q0Raw.b); remVarHi = max(0, (remNum / v).b); scaleV = vM / v
    kHi = ((scaleV * I.p(remVarHi).sqrt().H()) / gam).b
    pIv = (q2 - s.sq() / two).clamp(); zP = z * pIv; uSq = uRe * (two * zP).sqrt()
    reMu = (s + uSq) / (two * r)
    imMu = ((s - uSq).sq() / two + two * ((one - uRe.sq()).clamp() * zP)).sqrt()
    rV = s / v; tauK = invK / v; srRe = s - r * reMu; srIm = -(r * imMu)
    w0Re = (two * h - rV * yRe) - tauK * (yRe * srRe - yIm * srIm)
    w0Im = -(rV * yIm) - tauK * (yIm * srRe + yRe * srIm)
    w0Sq = w0Re.sq() + w0Im.sq()
    if rule == 1: return w0Sq.a - q2.b > 0
    wSubLo = (I.p(max(0, ((v - th * t) / r).a)) * I.p(invK.a)).a
    tTermHi = ((two * (I.p(min(th.b, half.b)) * I.p(t.b))) / r).b
    M2 = m2hi(mode, s.b, q0Hi, remVarHi, v.b, wSubLo, tTermHi, mNorm, gamM, vM)
    rhyRe = rV - h * yRe; rhyIm = -(h * yIm)
    dSqLo = max(0, (rhyRe.sq() + rhyIm.sq()).a); sig2Hi = max(0, ((one - z) * pIv).b)
    radArgHi = max(0, M2 - (I.p(v.a).sq() * I.p(dSqLo)).a); bUHi = (tauK * (s * q)).b
    gamV = gam * v
    if not gamV.a > 0: return False
    bHi = ((scaleV * (I.p(sig2Hi) * I.p(radArgHi)).sqrt().H()) / gamV).b + bUHi
    fac1 = (scaleV * r) / gam
    c1Re = fac1 * (reMu * rhyRe - imMu * rhyIm); c1Im = fac1 * (reMu * rhyIm + imMu * rhyRe)
    c2Re = h * w0Re; c2Im = h * w0Im
    r2Hi = ((one - h.sq()) * (q2 - w0Sq)).clamp().sqrt().b
    if rule == 2:
        distLo = ((c1Re - c2Re).sq() + (c1Im - c2Im).sq()).sqrt().a; c2AbsLo = (c2Re.sq() + c2Im.sq()).sqrt().a
        mLb = max(0, c2AbsLo - r2Hi); remQHi = max(0, q2.b - I.p(mLb).sq().a)
        return distLo - r2Hi - bHi - (I.p(kHi) * I.p(remQHi).sqrt().H()).b > 0
    if rule == 3:
        eR, eI = I.q(er, 10000), I.q(ei, 10000); en = (eR.sq() + eI.sq()).sqrt()
        if not en.a > 0: return False
        eRe, eIm = eR / en, eI / en; m0R, m0I = I.q(mr, 10000), I.q(mi, 10000)
        s0 = (q2 - (m0R.sq() + m0I.sq())).sqrt()
        if not s0.a > 0: return False
        ks = I.p(kHi) / s0; wRe = eRe - ks * m0R; wIm = eIm - ks * m0I
        wAbsHi = (wRe.sq() + wIm.sq()).sqrt().b
        t1 = c1Re * eRe + c1Im * eIm; t2 = c2Re * wRe + c2Im * wIm
        return t1.a - t2.b - (ks * q2).b - (I.p(r2Hi) * I.p(wAbsHi)).b - bHi > 0
    return False
def decode(w):  # field widths low->high: i0 12, s0 4, i6 8, s6 4, i5 8, s5 4, i1 4, s1 4, i4 4, s4 4, i2 4, s2 4, i3 4, s3 4
    f = {}
    for name, wd in (('i0', 12), ('s0', 4), ('i6', 8), ('s6', 4), ('i5', 8), ('s5', 4), ('i1', 4), ('s1', 4), ('i4', 4), ('s4', 4), ('i2', 4), ('s2', 4), ('i3', 4), ('s3', 4)):
        f[name] = w & ((1 << wd) - 1); w >>= wd
    return tuple(f[k] for d in range(7) for k in ('i%d' % d, 's%d' % d))
def tiles(R, bs):
    if len(bs) == 1 and bs[0] == R: return True
    for d in range(7):
        rs, ri = R[2*d+1], R[2*d]
        if all(b[2*d+1] > rs for b in bs):
            L, Rt = [], []
            for b in bs:
                k = b[2*d] >> (b[2*d+1] - rs - 1)
                if k >> 1 != ri: return False
                (Rt if k & 1 else L).append(b)
            if not L or not Rt: return False
            Rl = list(R); Rl[2*d] = 2*ri; Rl[2*d+1] = rs+1; Rr = list(Rl); Rr[2*d] += 1
            return tiles(tuple(Rl), L) and tiles(tuple(Rr), Rt)
    return False
def tI(S): return I.q(S['tLo'], 10**6) if False else I(fl(S['tLo']*ONE, 10**6), ce(S['tHi']*ONE, 10**6))
def pre(S):
    t = tI(S); tHi = I.q(S['tHi'], 10**6); iHi = dec12(S['iHi']); vLo, vHi = dec12(S['vLo']), dec12(S['vHi'])
    u = I.p(c0Hi) * tHi; ok = (u * u * u * m3).sqrt().b <= iHi.a
    chain = [(r + tHi).b] + [dec12(x).b for x in S['vChain']]; nxt = [dec12(x).a for x in S['vChain'] + [S['vHi']]]
    for a, bnext in zip(chain, nxt):
        A = I.p(a); dv = (A * (two * (xi * A) + two * tHi)).sqrt().b
        ok = ok and ((one + I.p(dv) + tHi / r + r * ((r + tHi).H() * iHi)) / denV).b <= bnext
    A = I.p(vHi.b); dv = (A * (two * (xi * A) + two * tHi)).sqrt().b
    ok = ok and 0 < vLo.a and vLo.b <= ((one - I.p(dv)) / denV).a
    s = r + t; rV = s / I(vLo.a, vHi.b)
    baseLo = (I.q(19, 100) * rV.sq()).sqrt().a; shiftHi = ((iHi * (s + q)) / vLo).b
    return ok and baseLo - shiftHi - q.b > 0
if __name__ == '__main__':
    D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert42a.json')))
    redmode = sys.argv[1] if len(sys.argv) > 1 else ''
    if redmode == 'red2':  # false claim q = 101/100 (R_n <= 1 always): must FAIL
        q = I.q(101, 100); q2 = q.sq(); xi = q2 - I.q(1, 4)
    bad = []; n = 0; cur = D['start']; worst = None
    rq = F(12583, 25000)  # exact: t < (q - 1/2)/r = (q-1/2)*sqrt2 < 4697e-6  <=>  2 (q-1/2)^2 < (4697e-6)^2
    tb = 2 * (rq - F(1, 2))**2 < F(4697, 10**6)**2
    for S in D['slabs']:
        if S['tLo'] != cur: bad.append(('gap', S['n']))
        cur = S['tHi']
        if not pre(S): bad.append(('pre', S['n']))
        t = tI(S); iHi = dec12(S['iHi']); vLo, vHi = dec12(S['vLo']), dec12(S['vHi'])
        boxes = []
        for a, bb in S['cellparts']:
            for cells, _ in D['parts']['%d_%d' % (a, bb)]['ps']:
                for code, er, ei, mr, mi, ms in cells:
                    b = decode(code >> 5); rule = (code >> 3) & 3; mode = code & 7; n += 1
                    if redmode == 'red1' and n == 1000: continue  # drop one cell: tiling must FAIL
                    if not all(b[2*d] < (1 << b[2*d+1]) for d in range(7)): bad.append(('outside', S['n'])); continue
                    boxes.append(b)
                    if not leaf(t, iHi, vLo, vHi, b, rule, mode, er, ei, mr, mi): bad.append(('leaf', S['n'], code, rule))
        vol = sum(F(1, 2**sum(b[1::2])) for b in boxes)
        if vol != 1 or not tiles((0,)*14, boxes): bad.append(('tiling', S['n'], str(vol)))
    if not (cur >= D['target'] and tb): bad.append(('trange', cur, tb))
    print('first bad', bad[:4])
    print('RESULT B %s%s slabs=%d leaves=%d failures=%d t in [%d,%d]e-6 covers (q-1/2)/r<4697e-6:%s precision 2^-%d' % (
        'PASS' if not bad else 'FAIL', ' (RED %s: must FAIL)' % redmode if redmode else '', len(D['slabs']), n, len(bad), D['start'], cur, tb, P))
