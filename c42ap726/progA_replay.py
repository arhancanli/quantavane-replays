"""Program A for 42a (#726): a line-by-line Python transcription of the certificate's integer checker
(FixedPointCore, IntervalChecksAndMem, CoverCertOps at 10^-12 fixed point, Lean Int.ediv semantics),
run on every one of the 78,523 cells, with the stack/merge cover, the per-part stacks, slab preconditions
and contiguity 0 -> 4697. Input cert42a.json (parse42a.py). Prints RESULT A ..."""
import json, os, sys, collections
SC = 10**12
def ediv(a, b):
    if b == 0: return 0
    return a // b if b > 0 else -(a // (-b))
fd = ediv
def cd(a, b): return -ediv(-a, b)
def C(n, d): return (fd(n*SC, d), cd(n*SC, d))
def pt(x): return (x, x)
def add(a, b): return (a[0]+b[0], a[1]+b[1])
def sub(a, b): return (a[0]-b[1], a[1]-b[0])
def neg(a): return (-a[1], -a[0])
def mul(a, b):
    p = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]); return (fd(min(p), SC), cd(max(p), SC))
def sq(a):
    if 0 <= a[0]: return (fd(a[0]*a[0], SC), cd(a[1]*a[1], SC))
    if a[1] <= 0: return (fd(a[1]*a[1], SC), cd(a[0]*a[0], SC))
    m = max(-a[0], a[1]); return (0, cd(m*m, SC))
def divpos(a, b):
    lo = fd(a[0]*SC, b[1]) if 0 <= a[0] else fd(a[0]*SC, b[0])
    hi = cd(a[1]*SC, b[0]) if 0 <= a[1] else cd(a[1]*SC, b[1])
    return (lo, hi)
def nstep(m, x): return 0 if x == 0 else (x + m//x)//2
def niter(fuel, m, x):
    for _ in range(fuel):
        y = nstep(m, x)
        if y < x: x = y
        else: return x
    return x
def init(m):
    for k in range(1, 14):
        if m < 10**(2*k): return 10**k
    return m
def isf(n):
    if 0 < n:
        r = niter(12, n, init(n)); return r if r*r <= n else 0
    return 0
def isc(n):
    if 0 < n:
        r = niter(12, n, init(n))
        if n <= r*r: return r
        if n <= (r+1)*(r+1): return r+1
        return n+1
    return 0
def sqlo(a): return isf(a[0]*SC) if 0 < a[0] else 0
def sqhi(a): return isc(a[1]*SC) if 0 < a[1] else 0
def sqrtnn(a): return (sqlo(a), sqhi(a))
def clamp(a): return (max(0, a[0]), max(0, a[1]))
def dy(i, s): return (fd(i*SC, 2**s), cd((i+1)*SC, 2**s))
q = (503320000000,)*2; q2 = (253331022400,)*2; r = (707106781186, 707106781187); one = (SC, SC); two = (2*SC, 2*SC)
xi = (3331022400,)*2; cI = (965300000000,)*2; omc = (34700000000,)*2; ym = (440000000000,)*2; tym = (880000000000,)*2
tq2 = (506662044800,)*2; opr = (1707106781186, 1707106781187); tr = (1414213562372, 1414213562374)
denV = add(r, divpos(one, r)); m3 = (1371142000000,)*2
_t1 = divpos(add(r, C(15, 100)), C(2, 3)); c0Hi = _t1[1] + max(divpos(one, sub(one, r))[1], C(2, 1)[1])
def bx(w):
    i0 = w % 4096; w //= 4096; s0 = w % 16; w //= 16; i6 = w % 256; w //= 256; s6 = w % 16; w //= 16
    i5 = w % 256; w //= 256; s5 = w % 16; w //= 16; i1 = w % 16; w //= 16; s1 = w % 16; w //= 16
    i4 = w % 16; w //= 16; s4 = w % 16; w //= 16; i2 = w % 16; w //= 16; s2 = w % 16; w //= 16
    i3 = w % 16; s3 = w // 16 % 16
    return (i0, s0, i1, s1, i2, s2, i3, s3, i4, s4, i5, s5, i6, s6)
U = (0,)*14
def B(x): return U if x == 'U' else bx(x)
def split(b, d, right):
    b = list(b); b[2*d] = b[2*d]*2 + right; b[2*d+1] += 1; return tuple(b)
def unsplit(b, d):
    b = list(b); b[2*d] //= 2; b[2*d+1] = max(0, b[2*d+1]-1); return tuple(b)
def m2aCand(cn, cdn, sHi, q0Hi, wSubLo, tTermHi, gamM, vM):
    cSh = C(cn, cdn); coeff = C(cdn*cdn - 3*cn*cdn + 3*cn*cn, 3*cdn*cdn)
    b2r = mul(cSh, mul(sub(gamM, r), vM))[1] + sqhi(mul(pt(sHi), mul(coeff, pt(q0Hi))))
    return cd(SC - wSubLo + 4*b2r + tTermHi, 5)
def selM2(mode, sHi, q0Hi, remVarHi, vHi, wSubLo, tTermHi, mNorm, gamM, vM):
    if mode == 0: return mNorm[1]
    if mode == 1:
        rg = mul(r, gamM)
        if not (0 < rg[0]): return mNorm[1]
        b2g = sqhi(divpos(mul(pt(sHi), mul(pt(remVarHi), pt(vHi))), (12*SC, 12*SC)))
        cg = divpos(two, rg); num = add(pt(SC - wSubLo + tTermHi), mul(cg, pt(b2g)))
        return divpos(num, add(one, cg))[1]
    if mode in (2, 3, 4, 5): return m2aCand(*{2: (0, 1), 3: (1, 5), 4: (2, 5), 5: (1, 2)}[mode], sHi, q0Hi, wSubLo, tTermHi, gamM, vM)
    return mNorm[1]
def rule2(c1Re, c1Im, c2Re, c2Im, kHi, r2Hi, bHi):
    distLo = sqlo(add(sq(sub(c1Re, c2Re)), sq(sub(c1Im, c2Im)))); c2AbsLo = sqlo(add(sq(c2Re), sq(c2Im)))
    mLb = max(0, c2AbsLo - r2Hi); remQHi = max(0, q2[1] - sq(pt(mLb))[0])
    return 0 < distLo - r2Hi - bHi - mul(pt(kHi), pt(sqhi(pt(remQHi))))[1]
def rule3(c1Re, c1Im, c2Re, c2Im, kHi, r2Hi, bHi, er, ei, mr, mi):
    eRR = C(er, 10000); eRI = C(ei, 10000); enSq = add(sq(eRR), sq(eRI))
    if not 0 < enSq[0]: return False
    en = sqrtnn(enSq)
    if not 0 < en[0]: return False
    eRe = divpos(eRR, en); eIm = divpos(eRI, en); m0Re = C(mr, 10000); m0Im = C(mi, 10000)
    s0Sq = sub(q2, add(sq(m0Re), sq(m0Im)))
    if not 0 < s0Sq[0]: return False
    s0 = sqrtnn(s0Sq)
    if not 0 < s0[0]: return False
    ks = divpos(pt(kHi), s0); wRe = sub(eRe, mul(ks, m0Re)); wIm = sub(eIm, mul(ks, m0Im))
    wAbsHi = sqhi(add(sq(wRe), sq(wIm)))
    t1 = add(mul(c1Re, eRe), mul(c1Im, eIm)); t2 = add(mul(c2Re, wRe), mul(c2Im, wIm))
    return 0 < t1[0] - t2[1] - mul(ks, q2)[1] - mul(pt(r2Hi), pt(wAbsHi))[1] - bHi
def stage2(tIv, s, v, invK, th, z, h, yIm, yRe, vM, mNorm, gam, gamM, reMu, imMu, rV, tauK, w0Re, w0Im, w0Sq, pIv, scaleV,
           q0Hi, remVarHi, kHi, rule, mode, er, ei, mr, mi):
    wSubBase = max(0, divpos(sub(v, mul(th, tIv)), r)[0]); wSubLo = mul(pt(wSubBase), pt(invK[0]))[0]
    minHtHi = min(th[1], SC // 2); tTermHi = divpos(mul(two, mul(pt(minHtHi), pt(tIv[1]))), r)[1]
    m2Hi = selM2(mode, s[1], q0Hi, remVarHi, v[1], wSubLo, tTermHi, mNorm, gamM, vM)
    rhyRe = sub(rV, mul(h, yRe)); rhyIm = neg(mul(h, yIm))
    dSqLo = max(0, add(sq(rhyRe), sq(rhyIm))[0]); sig2Hi = max(0, mul(sub(one, z), pIv)[1])
    radArgHi = max(0, m2Hi - mul(sq(pt(v[0])), pt(dSqLo))[0]); bUHi = mul(tauK, mul(s, q))[1]
    gamV = mul(gam, v)
    if not 0 < gamV[0]: return False
    bHi = divpos(mul(scaleV, pt(sqhi(mul(pt(sig2Hi), pt(radArgHi))))), gamV)[1] + bUHi
    fac1 = divpos(mul(scaleV, r), gam)
    c1Re = mul(fac1, sub(mul(reMu, rhyRe), mul(imMu, rhyIm))); c1Im = mul(fac1, add(mul(reMu, rhyIm), mul(imMu, rhyRe)))
    c2Re = mul(h, w0Re); c2Im = mul(h, w0Im)
    r2Hi = sqhi(clamp(mul(sub(one, sq(h)), sub(q2, w0Sq))))
    if rule == 2: return rule2(c1Re, c1Im, c2Re, c2Im, kHi, r2Hi, bHi)
    if rule == 3: return rule3(c1Re, c1Im, c2Re, c2Im, kHi, r2Hi, bHi, er, ei, mr, mi)
    return False
def leafS2(tIv, s, v, invK, th, z, uRe, h, yIm, yRe, vM, mNorm, gam, gamM, rule, mode, er, ei, mr, mi):
    thDiffLo = max(0, sub(th, invK)[0]); subThLo = mul(tq2, mul(opr, mul(pt(thDiffLo), pt(tIv[0]))))[0]
    q0Raw = sub(add(mul(two, mul(xi, vM)), mul(two, mul(sub(one, invK), tIv))), pt(subThLo))
    remNum = sub(q0Raw, mul(sq(sub(gamM, r)), vM))
    if rule == 0: return remNum[1] < 0
    q0Hi = max(0, q0Raw[1]); remVarHi = max(0, divpos(remNum, v)[1]); scaleV = divpos(vM, v)
    kHi = divpos(mul(scaleV, pt(sqhi(pt(remVarHi)))), gam)[1]
    pIv = clamp(sub(q2, divpos(sq(s), two))); zP = mul(z, pIv); sq2zP = sqrtnn(mul(two, zP)); uSq = mul(uRe, sq2zP)
    reMu = divpos(add(s, uSq), tr)
    imMu = sqrtnn(add(divpos(sq(sub(s, uSq)), two), mul(two, mul(clamp(sub(one, sq(uRe))), zP))))
    rV = divpos(s, v); tauK = divpos(invK, v); srRe = sub(s, mul(r, reMu)); srIm = neg(mul(r, imMu))
    w0Re = sub(sub(mul(two, h), mul(rV, yRe)), mul(tauK, sub(mul(yRe, srRe), mul(yIm, srIm))))
    w0Im = sub(neg(mul(rV, yIm)), mul(tauK, add(mul(yIm, srRe), mul(yRe, srIm))))
    w0Sq = add(sq(w0Re), sq(w0Im))
    if rule == 1: return 0 < w0Sq[0] - q2[1]
    return stage2(tIv, s, v, invK, th, z, h, yIm, yRe, vM, mNorm, gam, gamM, reMu, imMu, rV, tauK, w0Re, w0Im, w0Sq, pIv, scaleV,
                  q0Hi, remVarHi, kHi, rule, mode, er, ei, mr, mi)
def leaf(tIv, iHi, vLo, vHi, b, rule, mode, er, ei, mr, mi):
    v = add(pt(vLo), mul(dy(b[0], b[1]), pt(vHi - vLo))); invK = mul(dy(b[2], b[3]), pt(iHi)); th = dy(b[4], b[5]); z = dy(b[6], b[7])
    uRe = sub(mul(two, dy(b[8], b[9])), one); h = add(cI, mul(dy(b[10], b[11]), omc)); yIm = sub(mul(tym, dy(b[12], b[13])), ym)
    yRe = sqrtnn(sub(one, sq(yIm))); s = add(r, tIv); vM = sub(v, mul(s, invK))
    mNorm = add(sub(one, divpos(v, r)), divpos(mul(th, tIv), r))
    if rule == -1: return vM[1] <= 0 or mNorm[1] <= 0
    if not (0 < vM[0] and 0 < mNorm[0] and 0 < v[0]): return False
    gam = divpos(mNorm, v); gamM = divpos(mNorm, vM)
    if not (0 < gam[0] and 0 < gamM[0]): return False
    return leafS2(tIv, s, v, invK, th, z, uRe, h, yIm, yRe, vM, mNorm, gam, gamM, rule, mode, er, ei, mr, mi)
def applyMerges(stk, ms):
    for d in ms:
        if len(stk) < 2 or not d < 7: return None
        rr, l = stk[0], stk[1]; p = unsplit(l, d)
        if not (l == split(p, d, 0) and rr == split(p, d, 1)): return None
        stk = [p] + stk[2:]
    return stk
def computeIHi(tHi):
    u = mul(pt(c0Hi), tHi); u3 = mul(mul(u, u), u); return sqrtnn(mul(u3, m3))[1]
def vUp(tHi, iHi, a, bnext):
    sHi = r[1] + tHi[1]; inner = mul(pt(a), add(mul(two, mul(xi, pt(a))), mul(two, tHi))); dv = sqrtnn(inner)[1]
    numHi = SC + dv + divpos(tHi, r)[1] + mul(r, mul(pt(sHi), pt(iHi)))[1]
    return divpos(pt(numHi), denV)[1] <= bnext
def vLowOk(tHi, vh, vLo):
    inner = mul(pt(vh), add(mul(two, mul(xi, pt(vh))), mul(two, tHi))); dv = sqrtnn(inner)[1]
    return 0 < vLo and vLo <= divpos(pt(SC - dv), denV)[0]
def pre(S):
    tHi = C(S['tHi'], 10**6); ok = 0 <= S['tLo'] <= S['tHi'] and computeIHi(tHi) <= S['iHi']
    chain = [r[1] + tHi[1]] + S['vChain'] + [S['vHi']]
    ok = ok and all(vUp(tHi, S['iHi'], chain[k], chain[k+1]) for k in range(len(chain)-1)) and vLowOk(tHi, chain[-1], S['vLo'])
    tIv = (fd(S['tLo']*SC, 10**6), cd(S['tHi']*SC, 10**6)); sIv = add(r, tIv); rV = divpos(sIv, (S['vLo'], S['vHi']))
    baseLo = isf(mul(C(19, 100), sq(rV))[0]*SC); shiftHi = divpos(mul(pt(S['iHi']), add(sIv, q)), pt(S['vLo']))[1]
    return ok and 0 < baseLo - shiftHi - q[1]
if __name__ == '__main__':
    D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert42a.json')))
    mode_red = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode_red == 'red2':  # false claim q = 101/100 (R_n <= 1 always): must FAIL
        q = (1010000000000,)*2; q2 = (1020100000000,)*2; xi = (q2[0] - SC//4,)*2; tq2 = (2*q2[0],)*2
    cur = D['start']; bad = []; nleaf = 0; rules = collections.Counter(); premin = []
    for S in D['slabs']:
        tIv = (fd(S['tLo']*SC, 10**6), cd(S['tHi']*SC, 10**6))
        if S['tLo'] != cur: bad.append(('gap', S['n']))
        cur = S['tHi']
        if list(tIv) != S['thmT']: bad.append(('thmT', S['n']))
        if not pre(S): bad.append(('pre', S['n']))
        stk = []
        for (a, bb) in S['cellparts']:
            P = D['parts']['%d_%d' % (a, bb)]
            if [P['iHi'], P['vLo'], P['vHi']] != [S['iHi'], S['vLo'], S['vHi']] or P['t'] != list(tIv): bad.append(('partparams', a, bb))
            if [B(x) for x in P['stk']] != stk: bad.append(('partstk', a, bb))
            for cells, nxt in P['ps']:
                for code, er, ei, mr, mi, ms in cells:
                    if mode_red == 'red1' and nleaf == 999: nleaf += 1; continue  # drop one cell: cover must FAIL
                    box = bx(code // 32); rule = (code // 8) % 4; mode = code % 8; nleaf += 1; rules[rule] += 1
                    if not leaf(tIv, S['iHi'], S['vLo'], S['vHi'], box, rule, mode, er, ei, mr, mi): bad.append(('leaf', S['n'], code)); stk = [box] + stk; continue
                    st = applyMerges([box] + stk, ms)
                    if st is None: bad.append(('merge', S['n'], code)); st = [box] + stk
                    stk = st
                if stk != [B(x) for x in nxt]: bad.append(('nxt', a, bb))
            if stk != [B(x) for x in P['tgt']]: bad.append(('tgt', a, bb))
        if stk != [U]: bad.append(('cover', S['n']))
    if not cur >= D['target']: bad.append(('target', cur))
    print('rules', dict(rules), 'first bad', bad[:5])
    print('RESULT A %s%s slabs=%d leaves=%d failures=%d t-range [%d,%d]/1e6 target %d' % ('PASS' if not bad else 'FAIL', ' (RED %s: must FAIL)' % mode_red if mode_red else '', len(D['slabs']), nleaf, len(bad), D['start'], cur, D['target']))
