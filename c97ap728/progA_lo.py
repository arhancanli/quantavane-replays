# Program A, part Lo, for teorth/optimizationproblems #728 (C_97a >= 10^10/11750175505).
# A line-by-line Python transcription of the authors' kernel-decided checker `checkLoBlock4 b` (CertLoCore.lean l.1013)
# and everything it calls (CertLoCore, CertLoTables, CellCore, DyadicFFT, StripeFFT, SiMarchDefs/Full/Core), run over
# THEIR literal tables, which are read from the .lean sources as text (never built or run). Exact integer arithmetic;
# Lean's Int `/` and Int.ediv are Euclidean division (ediv below). Cell m covers x in [m/32, (m+1)/32]; blocks b < 80
# give cells m < 320, i.e. x in [0, 10] (theorem abs_hTotal_le_B_on_0_10 in CertLo.lean).
# Usage: python3 -I progA_lo.py <repo>/lower-bound-lean/C97a [red] [blocks e.g. 0-79]
#   red in {none, lowB (B48_lo_lit - 2^22), drop_a (a_13 := 0 in every a-table), bump_mid (stripe mid s=5,n=3,idx=0 += 2^90 = 2^-18 units)}
import sys, re, glob, os, time
D = sys.argv[1]; RED = sys.argv[2] if len(sys.argv) > 2 else 'none'
BL = sys.argv[3] if len(sys.argv) > 3 else '0-79'

# ---------- literal loader: def NAME ... := <literal> from the .lean text ----------
SRC = {}
for f in sorted(glob.glob(os.path.join(D, '*.lean'))):
    txt = open(f).read()
    for m in re.finditer(r'^(?:private |protected |@\[[^\]]*\] )*def\s+([\w.]+)\b', txt, re.M):
        SRC.setdefault(m.group(1), (txt, m.end(), os.path.basename(f)))
def body_of(name):
    txt, pos, fn = SRC[name]
    j = txt.index(':=', pos) + 2
    depth, out, i = 0, [], j
    while i < len(txt):
        c = txt[i]
        if txt.startswith('--', i):
            i = txt.index('\n', i); continue
        if c in '[(⟨': depth += 1
        elif c in '])⟩': depth -= 1
        elif c == '\n' and depth == 0 and ''.join(out).strip():
            break
        out.append(c); i += 1
    return ''.join(out)
TOK = re.compile(r'\s*(#\[|\[|\]|\(|\)|⟨|⟩|,|-?\d+|[A-Za-z_][\w.]*)')
CACHE = {}
def lit(name):
    if name in CACHE: return CACHE[name]
    s = body_of(name); toks = []; i = 0
    while i < len(s):
        m = TOK.match(s, i)
        if not m:
            if s[i:].strip() == '': break
            raise ValueError(f'{name}: cannot parse near {s[i:i+40]!r}')
        toks.append(m.group(1)); i = m.end()
    pos = [0]
    def parse():
        t = toks[pos[0]]; pos[0] += 1
        if t in ('#[', '['):
            xs = []
            while toks[pos[0]] != ']':
                xs.append(parse())
                if toks[pos[0]] == ',': pos[0] += 1
            pos[0] += 1; return xs
        if t in ('(', '⟨'):
            close = ')' if t == '(' else '⟩'; xs = []
            while toks[pos[0]] != close:
                xs.append(parse())
                if toks[pos[0]] == ',': pos[0] += 1
            pos[0] += 1; return xs[0] if (t == '(' and len(xs) == 1) else tuple(xs)
        if re.fullmatch(r'-?\d+', t): return int(t)
        return lit(t.split('.')[-1] if t not in SRC else t)
    v = parse(); assert pos[0] == len(toks), (name, toks[pos[0]:pos[0]+5]); CACHE[name] = v; return v

# ---------- Lean Int primitives ----------
def ediv(a, b):
    if b == 0: return 0
    return a // b if b > 0 else -(a // (-b))
def ile(a, b): return b - a >= 0
def imin(a, b): return a if ile(a, b) else b
def imax(a, b): return b if ile(a, b) else a
def iabs(x): return x if 0 <= x else -x
def getD(arr, i, d): return arr[i] if 0 <= i < len(arr) else d
# DIv = (lo, hi); CBall = (re, im, rad); CIv = (DIv, DIv)
def fadd(A, B): return (A[0] + B[0], A[1] + B[1])
def fsub(A, B): return (A[0] - B[1], A[1] - B[0])
def fneg(A): return (-A[1], -A[0])
def fscale(c, A): return (c * A[0], c * A[1]) if ile(0, c) else (c * A[1], c * A[0])
def fdivNat(A, q): return (ediv(A[0], q), -ediv(-A[1], q))
def fmul(S, A, B):
    p1, p2, p3, p4 = A[0] * B[0], A[0] * B[1], A[1] * B[0], A[1] * B[1]
    mn = imin(imin(p1, p2), imin(p3, p4)); mx = imax(imax(p1, p2), imax(p3, p4))
    return (ediv(mn, S), -ediv(-mx, S))
def fsq(S, A):
    if ile(0, A[0]): return (ediv(A[0] * A[0], S), -ediv(-(A[1] * A[1]), S))
    if ile(A[1], 0): return (ediv(A[1] * A[1], S), -ediv(-(A[0] * A[0]), S))
    mx = imax(A[0] * A[0], A[1] * A[1]); return (0, -ediv(-mx, S))
def fdivPos(S, A, B):
    p1, p2 = A[0] * S, A[1] * S
    lo = ediv(p1, B[1]) if ile(0, A[0]) else ediv(p1, B[0])
    hi = -ediv(-p2, B[0]) if ile(0, A[1]) else -ediv(-p2, B[1])
    return (lo, hi)
def fmulPos(S, A, B):
    mn = A[0] * B[0] if ile(0, A[0]) else A[0] * B[1]
    mx = A[1] * B[1] if ile(0, A[1]) else A[1] * B[0]
    return (ediv(mn, S), -ediv(-mx, S))
def fwiden(A, r): return (A[0] - r, A[1] + r)
def fabsHi(A): return imax(iabs(A[0]), iabs(A[1]))
def cdivPos(a, S): return -ediv(-a, S)
def ofRat(S, p, q):
    n = p * S; lo = ediv(n, q); return (lo, lo if n - q * lo == 0 else lo + 1)
def cbMulUnit(S, z, tw):
    re_ = ediv(z[0] * tw[0] - z[1] * tw[1], S); im = ediv(z[0] * tw[1] + z[1] * tw[0], S)
    rad = 2 * z[2] + ediv((iabs(z[0]) + iabs(z[1])) * tw[2], S) + 2
    return (re_, im, rad)
def extractMod4(n, z):
    r = n % 4
    return (z[0], z[2]) if r == 0 else (-z[1], z[2]) if r == 1 else (-z[0], z[2]) if r == 2 else (z[1], z[2])
def cballToCIvLo(z): return ((z[0] - z[2], z[0] + z[2]), (z[1] - z[2], z[1] + z[2]))
def rotN(cs, r):
    r %= 4
    if r == 0: return cs
    if r == 1: return (cs[1], fneg(cs[0]))          # rotP3Pi2
    if r == 2: return (fneg(cs[0]), fneg(cs[1]))
    return (fneg(cs[1]), cs[0])                      # rotM3Pi2

# ---------- constants and tables (theirs) ----------
S108 = lit('scale108'); S48 = lit('S48'); SH60 = lit('SH60'); B48_lo_lit = lit('B48_lo_lit')
piIv108 = (lit('pi108_lo'), lit('pi108_hi'))
certDP = lit('certDP'); certDP64 = lit('certDP64'); certK = lit('certK')
twoPiR108 = lit('twoPiR108Lit'); pM_108 = lit('pM_108Lit'); oneMinusP0_108 = lit('oneMinusP0_108Lit')
rem20_108Hi = lit('rem20_108HiLit'); siRemOne108Hi = lit('siRemOne108Hi'); siJumpRem108Hi = lit('siJumpRem108HiLit')
Delta108 = lit('Delta108Lit'); dPowFac108 = lit('dPowFac108Lit')
loDegData108 = lit('loDegData108'); e64_108 = lit('e64_108')
loMidsArr = lit('loMidsArr'); loRadsArr = lit('loRadsArr')
jumpMkArr = lit('jumpMkArr'); vMkCosSinArr = lit('vMkCosSinArr'); siRArr = lit('siRArr')
siPlusBdyArr = lit('siPlusBdyArr'); siMinusBdyArr = lit('siMinusBdyArr'); yNumArr = lit('yNumArr')
ngInit108 = lit('ngInit108'); ngPow2_108 = lit('ngPow2_108'); ngStepPowGrid108 = lit('ngStepPowGrid108')
a108List = lit('a108ListLit'); aDivPi108List = lit('aDivPi108ListLit'); aDivPiAbs108List = lit('aDivPiAbs108ListLit')
a108Arr = lit('a108ArrLit'); aDivPi108Arr = lit('aDivPi108ArrLit')
if RED == 'lowB': B48_lo_lit -= 2 ** 22
if RED == 'drop_a':
    for L in (a108List, aDivPi108List, a108Arr, aDivPi108Arr): L[13] = (0, 0)
    aDivPiAbs108List[13] = 0
if RED == 'bump_mid':
    row = loMidsArr[5][3]; row[0] = row[0] + 2 ** 90
assert len(jumpMkArr) == certK == 14 and len(a108List) == certK

# ---------- CertLoTables / CertLoCore transcription ----------
def chunkGetCB(arr, i): return getD(getD(arr, i // 64, []), i % 64, (0, 0, 0))
def ngEvalOneAscStrict108(S, ngPow2, stride, i, rem, b, mm, z):
    while rem > 0:
        if mm % 2 == 1: z = cbMulUnit(S, z, chunkGetCB(ngPow2, i * stride + b))
        rem -= 1; b += 1; mm //= 2
    return z
def ngEvalRow108(m, lo, rem):
    return [ngEvalOneAscStrict108(S108, ngPow2_108, 9, lo + r, 9, 0, m, getD(ngInit108, lo + r, (0, 0, 0))) for r in range(rem)]
def ngEvalGrid108(m): return [ngEvalRow108(m, 10 * r, 10) for r in range(6)]
def ngStepGrid108(Z, P): return [[cbMulUnit(S108, z, p) for z, p in zip(zr, pr)] for zr, pr in zip(Z, P)]
def ngSumZip108(n, wGrid, csGrid):
    acc = err = 0
    for wr, zr in zip(wGrid, csGrid):   # rows/leaves: zip == the [] / (_::_, []) => (0,0) cases when lengths agree
        for w, z in zip(wr, zr):
            vr = extractMod4(n, z); acc += w[0] * vr[0]; err += 2 * S108 + w[1] * vr[1]
    val = ediv(acc, S108); rad = ediv(err, S108) + 2
    return (val - rad, val + rad)
def buildCellPolyLo(m, ngCS):
    s, idx = m % 32, m // 32
    w0 = fdivNat(fscale(2 * m + 1, piIv108), 32); w02 = fsq(S108, w0)
    rc = ofRat(S108, 1, 2 * m + 1); rc2 = fsq(S108, rc)
    c1, s1 = cballToCIvLo(getD(e64_108, 2 * s + 1, (0, 0, 0)))
    cT, sT = cballToCIvLo(getD(e64_108, (24 * (2 * s + 1)) % 64, (0, 0, 0)))
    prevN1 = prevA1 = prevA2 = (0, 0); acc = []
    for n, (c1v, cTv, outv, wT) in enumerate(loDegData108):
        r = n % 4
        sn1 = s1 if r == 0 else c1 if r == 1 else fneg(s1) if r == 2 else fneg(c1)
        snT = sT if r == 0 else cT if r == 1 else fneg(sT) if r == 2 else fneg(cT)
        p1b = fmul(S108, fmul(S108, oneMinusP0_108, sn1), c1v)
        pTb = fmul(S108, fmul(S108, pM_108, snT), cTv)
        n1 = fadd(p1b, pTb)
        gm = getD(getD(getD(loMidsArr, s, []), n, []), idx, 0); gr = getD(getD(loRadsArr, s, []), n, 0)
        sum_g = fadd((gm - gr, gm + gr), ngSumZip108(n, wT, ngCS))
        Bn0 = fadd(fmul(S108, w0, n1), fmul(S108, outv, sum_g))
        Bn = Bn0 if n == 0 else fadd(Bn0, fmul(S108, twoPiR108, prevN1))
        An0 = fdivPos(S108, Bn, w02)
        An1 = An0 if n == 0 else fsub(An0, fscale(2, fmul(S108, rc, prevA1)))
        An = An1 if n < 2 else fsub(An1, fmul(S108, rc2, prevA2))
        prevN1, prevA2, prevA1 = n1, prevA1, An
        acc.append(An)
    return acc
def polySubScaledStrict(S, c, A, B):
    out = []
    for i in range(max(len(A), len(B))):
        if i >= len(B): out.extend(A[i:]); break
        mm = fmul(S, c, B[i]); out.append(fneg(mm) if i >= len(A) else fsub(A[i], mm))
    return out
def polyAddConst(c, P): return [c] if not P else [fadd(P[0], c)] + P[1:]
def sumAbsHi(L): return sum(fabsHi(a) for a in L)
def altNeg(L, n): return [fneg(a) if (n + i) % 2 == 1 else a for i, a in enumerate(L)]
def v0Plus108(k, m): return fdivNat(fscale(48 * (getD(yNumArr, k, 0) + (2 * m + 1) * certDP64), piIv108), certDP)
def v0Minus108(k, m): return fdivNat(fscale(48 * (getD(yNumArr, k, 0) - (2 * m + 1) * certDP64), piIv108), certDP)
def siTaylorLoopStrict(invAbs, sv0, cv0, pos, dpfs):
    prevD = (0, 0); acc = []
    for j, dpf in enumerate(dpfs):
        r = j % 4; tr = sv0 if r == 0 else cv0 if r == 1 else fneg(sv0) if r == 2 else fneg(cv0)
        Sj = fmulPos(S108, tr, dpf)
        num = Sj if j == 0 else fsub(Sj, fmulPos(S108, prevD, Delta108))
        Dj0 = fmulPos(S108, num, invAbs); Dj = Dj0 if pos else fneg(Dj0)
        Cj = fdivNat(fmulPos(S108, Dj, Delta108), j + 1)
        prevD = Dj; acc.append(Cj)
    return acc
def sumPm1(Cs):
    sp = sm = (0, 0)
    for idx, c in enumerate(Cs):
        sp, sm = fadd(sp, c), fadd(sm, fneg(c) if idx % 2 == 0 else c)
    return sp, sm
def siStepFull(v0, cs, curSi, up):
    cv, sv = cs; pos = ile(1, v0[0])
    invAbs = fdivPos(S108, (S108, S108), v0 if pos else fneg(v0))
    Cs = siTaylorLoopStrict(invAbs, sv, cv, pos, dPowFac108)
    sp, sm = sumPm1(Cs)
    if up:   # siStepUpFullStrict
        s0 = fwiden(fsub(curSi, sm), siRemOne108Hi); nx = fwiden(fadd(s0, sp), siRemOne108Hi)
    else:    # siStepDownFullStrict
        s0 = fwiden(fsub(curSi, sp), siRemOne108Hi); nx = fwiden(fadd(s0, sm), siRemOne108Hi)
    return nx, s0, Cs
def stepSiPlus(k, m, curP):
    mk = getD(jumpMkArr, k, 0); v0 = v0Plus108(k, m)
    nz = ile(1, v0[0]) or ile(v0[1], -1)
    cs = rotN(getD(vMkCosSinArr, k, ((0, 0), (0, 0))), (m + mk + 1) % 4)
    nextP, s0, Cs = siStepFull(v0, cs, curP, True)
    return nz, nextP, [s0] + Cs[:20], siRemOne108Hi + sumAbsHi(Cs[20:])
def stepSiMinus(k, m, curM):
    mk = getD(jumpMkArr, k, 0); v0 = v0Minus108(k, m)
    nz = ile(1, v0[0]) or ile(v0[1], -1)
    rIdx = (mk - m) % 4 if m < mk else (4 - (m - mk) % 4) % 4
    cs = rotN(getD(vMkCosSinArr, k, ((0, 0), (0, 0))), rIdx)
    nextM, s0, Cs = siStepFull(v0, cs, curM, False)
    return nz, nextM, [s0] + altNeg(Cs[:20], 1), siRemOne108Hi + sumAbsHi(Cs[20:])
def addSiLoopState(m, siState, poly, rem):
    ok = True; jk = None; nxt = []
    if not (len(siState) == len(a108List) == len(aDivPi108List) == len(aDivPiAbs108List)): return (False, poly, rem, jk, [])
    for k, ((curP, curM), a, aDP, aDPAbs) in enumerate(zip(siState, a108List, aDivPi108List, aDivPiAbs108List)):
        mk = getD(jumpMkArr, k, 0)
        okP, nextP, polyP, remP = stepSiPlus(k, m, curP)
        poly = polySubScaledStrict(S108, aDP, poly, polyP)
        rem = rem + fmul(S108, (0, aDPAbs), (0, remP))[1]
        if m == mk:
            nextM = getD(siRArr, k, (0, 0)); jk = k; ok = ok and okP   # later k overwrite jk only if they also hit m == mk
        else:
            okM, nextM, polyM, remM = stepSiMinus(k, m, curM)
            poly = polySubScaledStrict(S108, aDP, poly, polyM)
            rem = rem + fmul(S108, (0, aDPAbs), (0, remM))[1]
            if m < mk: poly = polyAddConst(a, poly)
            ok = ok and okP and okM
        nxt.append((nextP, nextM))
    return ok, poly, rem, jk, nxt
# NOTE on jk: Lean passes (some k) down the recursion and returns jkOut from the rest, so the LAST k with m == mk wins;
# the loop above reproduces that (jk is reassigned at each hit, never reset).
def downDIv60(I): return (ediv(I[0], SH60), cdivPos(I[1], SH60))
def downPoly60(P): return [downDIv60(c) for c in P]
def polyDeriv(P): return [fscale(k, c) for k, c in enumerate(P[1:], start=1)]
def fmulPt(S, a, B):
    return (ediv(a * B[0], S), cdivPos(a * B[1], S)) if ile(0, a) else (ediv(a * B[1], S), cdivPos(a * B[0], S))
def fevalPolyPt(S, mid, P):
    acc = (0, 0)
    for c in reversed(P): acc = fadd(c, fmulPt(S, mid, acc))
    return acc
def fevalPolyStrictLo(S, u, P):
    acc = (0, 0)
    for c in reversed(P): acc = fadd(c, fmul(S, u, acc))
    return acc
def calcUbPos(v0, v2, v1abs, lin, h2):
    if ile(v2[1], -1):
        M = -v2[1]; return v0[1] + imin(lin, cdivPos(v1abs * v1abs, 2 * M))
    qUp = 0 if ile(v2[1], 0) else cdivPos(v2[1] * h2, 2 * S48)
    return v0[1] + lin + qUp
def calcUbNeg(v0, v2, v1abs, lin, h2):
    if ile(1, v2[0]):
        M = v2[0]; return -v0[0] + imin(lin, cdivPos(v1abs * v1abs, 2 * M))
    qDn = 0 if ile(0, v2[0]) else cdivPos((-v2[0]) * h2, 2 * S48)
    return -v0[0] + lin + qDn
STATS = {'evals': 0}
def checkPolySubFast48(margin, poly, dpoly, ddpoly, loU, hiU, dep):
    if dep == 0: return False
    STATS['evals'] += 1
    mid = ediv(loU + hiU, 2); h = imax(mid - loU, hiU - mid)
    v0 = fevalPolyPt(S48, mid, poly); v1 = fevalPolyPt(S48, mid, dpoly); v2 = fevalPolyStrictLo(S48, (loU, hiU), ddpoly)
    v1abs = fabsHi(v1); lin = cdivPos(v1abs * h, S48); h2 = cdivPos(h * h, S48)
    ub = imax(calcUbPos(v0, v2, v1abs, lin, h2), calcUbNeg(v0, v2, v1abs, lin, h2)) + margin
    if ile(ub, B48_lo_lit): return True
    return (checkPolySubFast48(margin, poly, dpoly, ddpoly, loU, mid, dep - 1) and
            checkPolySubFast48(margin, poly, dpoly, ddpoly, mid, hiU, dep - 1))
def polyMulQuad(S, q0, q1, q2, P):
    z0 = (0, 0)
    a0 = [fmul(S, c, q0) for c in P] + [z0, z0]; a1 = [z0] + [fmul(S, c, q1) for c in P] + [z0]
    a2 = [z0, z0] + [fmul(S, c, q2) for c in P]
    return [fadd(fadd(x, y), z) for x, y, z in zip(a0, a1, a2)]
def polyAddPad(A, B):
    n = max(len(A), len(B))
    return [fadd(A[i], B[i]) if i < len(A) and i < len(B) else (A[i] if i < len(A) else B[i]) for i in range(n)]
def siMaclaurinPolyUStrict(S, Delta, vMk, terms):
    q0 = fsq(S, vMk); q1 = fneg(fscale(2, fmul(S, vMk, Delta))); q2 = fsq(S, Delta)
    tPoly = acc = [vMk, fneg(Delta)]; j = 1
    for _ in range(terms - 1):
        denom = (2 * j) * (2 * j + 1)
        tPoly = [fdivNat(fneg(c), denom) for c in polyMulQuad(S, q0, q1, q2, tPoly)]
        acc = polyAddPad(acc, [fdivNat(c, 2 * j + 1) for c in tPoly]); j += 1
    return acc
def checkLoCellAux(m, okSi, poly1, rem1, jkOpt):
    if not okSi: return False
    if jkOpt is None:
        p1 = downPoly60(poly1); r1 = cdivPos(rem1, SH60); dp1 = polyDeriv(p1); ddp1 = polyDeriv(dp1)
        return checkPolySubFast48(r1, p1, dp1, ddp1, -S48, S48, 16)
    kj = jkOpt
    aDP = getD(aDivPi108Arr, kj, (0, 0))
    siPoly = siMaclaurinPolyUStrict(S108, Delta108, v0Minus108(kj, m), 24)
    polyR = polySubScaledStrict(S108, aDP, poly1, siPoly)
    remR = rem1 + fmul(S108, (0, fabsHi(aDP)), (0, siJumpRem108Hi))[1]
    polyL = polyAddConst(getD(a108Arr, kj, (0, 0)), polyR)
    uj48 = downDIv60(ofRat(S108, 64 * getD(yNumArr, kj, 0) - (2 * m + 1) * certDP, certDP))
    remR48 = cdivPos(remR, SH60); pL48 = downPoly60(polyL); pR48 = downPoly60(polyR)
    if not (ile(-S48, uj48[0]) and ile(uj48[1], S48)): return False
    dpL = polyDeriv(pL48); ddpL = polyDeriv(dpL)
    if not checkPolySubFast48(remR48, pL48, dpL, ddpL, -S48, uj48[1], 16): return False
    dpR = polyDeriv(pR48); ddpR = polyDeriv(dpR)
    return checkPolySubFast48(remR48, pR48, dpR, ddpR, uj48[0], S48, 16)
def checkLoBlock4(b):
    ngCS = ngEvalGrid108(4 * b)
    siState = [(getD(getD(siPlusBdyArr, k, []), b, (0, 0)), getD(getD(siMinusBdyArr, k, []), b, (0, 0))) for k in range(certK)]
    m = 4 * b
    for cnt in range(3, -1, -1):   # checkLoStepsState 4: cells 4b .. 4b+3
        poly0 = buildCellPolyLo(m, ngCS)
        okSi, poly1, rem1, jk, nextSt = addSiLoopState(m, siState, poly0, rem20_108Hi)
        if not checkLoCellAux(m, okSi, poly1, rem1, jk): return False, m
        if cnt == 0: break
        ngCS = ngStepGrid108(ngCS, ngStepPowGrid108); siState = nextSt; m += 1
    return True, None

if __name__ == '__main__':
    t0 = time.time(); a, b_ = map(int, BL.split('-'))
    print('START progA_lo red', RED, 'blocks', BL, 'tables: loMids', len(loMidsArr), 'e64', len(e64_108), 'ngInit', len(ngInit108), 'deg', len(loDegData108), flush=True)
    fails = []
    for b in range(a, b_ + 1):
        ok, m = checkLoBlock4(b)
        if not ok: fails.append((b, m))
    print(f'blocks {a}-{b_} evals {STATS["evals"]} time {time.time()-t0:.0f} s fails {fails[:6]}')
    print(f'RESULT A-lo {"PASS" if not fails else "FAIL"} {len(fails)} failing blocks red={RED}')
