# Program A, part Hi, for #728: line-by-line transcription of `checkHiChunk m0` (CertHiCore.lean l.1581) and its
# callees, over the authors' tables (read as text). Cells m in [320, 2048) of width 1/32 cover x in [10, 64]
# (abs_hTotal_le_B_on_10_64 in CertHi.lean). The chunk starts m0 are read from the `checkHiChunk N = true` lemmas in
# CertHi0..7.lean and their union is checked to be exactly [320, 2048) in steps of 8.
# Shared Lean primitives (ediv, fmul, fsq, fdivPos, cbMulUnit, literal loader, ...) come from progA_lo.py (same folder).
# Usage: python3 -I progA_hi.py <repo>/lower-bound-lean/C97a [red]   red in {none, lowB (B below a point value of |h| at cell 387), bump_mid (stripe mid of cell 387, n=0, +2000)}
import sys, os, re, glob, runpy, time
D = sys.argv[1]; RED = sys.argv[2] if len(sys.argv) > 2 else 'none'
argv = sys.argv; sys.argv = [argv[0], D, 'none']
G = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'progA_lo.py'), run_name='progA_lo')
sys.argv = argv
lit, getD, ediv, ile = G['lit'], G['getD'], G['ediv'], G['ile']
fadd, fsub, fneg, fscale, fdivNat, fmul, fsq, fdivPos, fabsHi = (G[k] for k in
    'fadd fsub fneg fscale fdivNat fmul fsq fdivPos fabsHi'.split())
ofRat, cbMulUnit, extractMod4, cballToCIv, chunkGetCB = G['ofRat'], G['cbMulUnit'], G['extractMod4'], G['cballToCIvLo'], G['chunkGetCB']

S48 = lit('S48'); B48_lo = lit('B48_loLit'); marginHi48 = lit('marginHi48Lit')
piIv48 = lit('piIv48'); e64_48 = lit('e64_48')
oneMinusP0_48 = lit('oneMinusP0_48Lit'); pM_48 = lit('pM_48Lit'); twoPiR48 = lit('twoPiR48Lit')
hiMidsArr = lit('hiMidsArr'); hiRadsArr = lit('hiRadsArr'); hiDegData48 = lit('hiDegData48')
ngInit48 = lit('ngInit48'); ngPow2_48 = lit('ngPow2_48'); ngStepPowGrid48 = lit('ngStepPowGrid48')
if RED == 'lowB': B48_lo = 251155431076843 - 1 - marginHi48   # just below |h(12 + 1/16 + 4/(16*64))| found by hi_stats at cell 387
if RED == 'bump_mid':
    row = hiMidsArr[3][0]; row[2] = row[2] + 2000 * S48   # cell s=3, n=0, idx=2 -> m = 387: stripe value -3044.5 -> -1044.5 (A_0 moves by ~0.7)

def ngEvalOneAscStrict(S, ngPow2, stride, i, rem, b, mm, z):
    while rem > 0:
        if mm % 2 == 1: z = cbMulUnit(S, z, chunkGetCB(ngPow2, i * stride + b))
        rem -= 1; b += 1; mm //= 2
    return z
def ngEvalGrid48(m):
    return [[ngEvalOneAscStrict(S48, ngPow2_48, 11, lo, 11, 0, m, getD(ngInit48, lo, (0, 0, 0)))
             for lo in range(10 * r, 10 * r + 10)] for r in range(6)]
def ngStepGrid48(Z, P): return [[cbMulUnit(S48, z, p) for z, p in zip(zr, pr)] for zr, pr in zip(Z, P)]
def ngSumZip48(n, wGrid, csGrid):
    acc = err = 0
    for wr, zr in zip(wGrid, csGrid):
        for w, z in zip(wr, zr):
            vr = extractMod4(n, z); acc += w[0] * vr[0]; err += 2 * S48 + w[1] * vr[1]
    val = ediv(acc, S48); rad = ediv(err, S48) + 2
    return (val - rad, val + rad)
def buildCellPolyHi(m, ngCS):
    s, idx = m % 32, m // 32 - 10
    w0 = fdivNat(fscale(2 * m + 1, piIv48), 32); w02 = fsq(S48, w0)
    rc = ofRat(S48, 1, 2 * m + 1); rc2 = fsq(S48, rc)
    c1, s1 = cballToCIv(getD(e64_48, 2 * s + 1, (0, 0, 0)))
    cT, sT = cballToCIv(getD(e64_48, (24 * (2 * s + 1)) % 64, (0, 0, 0)))
    prevN1 = prevA1 = prevA2 = (0, 0); acc = []
    for n, (c1v, cTv, outv, wT) in enumerate(hiDegData48):
        r = n % 4
        sn1 = s1 if r == 0 else c1 if r == 1 else fneg(s1) if r == 2 else fneg(c1)
        snT = sT if r == 0 else cT if r == 1 else fneg(sT) if r == 2 else fneg(cT)
        n1 = fadd(fmul(S48, fmul(S48, oneMinusP0_48, sn1), c1v), fmul(S48, fmul(S48, pM_48, snT), cTv))
        gm = getD(getD(getD(hiMidsArr, s, []), n, []), idx, 0); gr = getD(getD(hiRadsArr, s, []), n, 0)
        n2 = fmul(S48, outv, fadd((gm - gr, gm + gr), ngSumZip48(n, wT, ngCS)))
        Bn0 = fadd(fmul(S48, w0, n1), n2)
        Bn = Bn0 if n == 0 else fadd(Bn0, fmul(S48, twoPiR48, prevN1))
        An0 = fdivPos(S48, Bn, w02)
        An1 = An0 if n == 0 else fsub(An0, fscale(2, fmul(S48, rc, prevA1)))
        An = An1 if n < 2 else fsub(An1, fmul(S48, rc2, prevA2))
        prevN1, prevA2, prevA1 = n1, prevA1, An
        acc.append(An)
    return acc
def fevalPolyStrict(S, u, P):
    acc = (0, 0)
    for c in reversed(P): acc = fadd(c, fmul(S, u, acc))
    return acc
CNT = {'evals': 0}
def checkPolySubStrict(S, B_lo, margin, poly, loU, hiU, dep):
    if dep == 0: return False
    CNT['evals'] += 1
    ub = fabsHi(fevalPolyStrict(S, (loU, hiU), poly)) + margin
    if ile(ub, B_lo): return True
    mid = ediv(loU + hiU, 2)
    return checkPolySubStrict(S, B_lo, margin, poly, loU, mid, dep - 1) and checkPolySubStrict(S, B_lo, margin, poly, mid, hiU, dep - 1)
def checkHiChunk(m0):
    ngCS = ngEvalGrid48(m0); m = m0
    for cnt in range(7, -1, -1):   # checkHiSteps 8
        if not checkPolySubStrict(S48, B48_lo, marginHi48, buildCellPolyHi(m, ngCS), -S48, S48, 12): return False, m
        if cnt == 0: break
        ngCS = ngStepGrid48(ngCS, ngStepPowGrid48); m += 1
    return True, None

if __name__ == '__main__':
    t0 = time.time()
    m0s = sorted(int(v) for f in glob.glob(os.path.join(D, 'CertHi[0-9]*.lean'))
                 for v in re.findall(r'checkHiChunk (\d+) = true := by decide', open(f).read()))
    cover = m0s == list(range(320, 2048, 8))
    print('START progA_hi red', RED, 'chunks', len(m0s), 'cover [320,2048) step 8:', cover, 'hiMids', len(hiMidsArr), 'deg', len(hiDegData48), flush=True)
    fails = []
    for m0 in m0s:
        ok, m = checkHiChunk(m0)
        if not ok: fails.append((m0, m))
    print(f'chunks {len(m0s)} evals {CNT["evals"]} time {time.time()-t0:.0f} s fails {fails[:6]}')
    print(f'RESULT A-hi {"PASS" if (not fails and cover) else "FAIL"} {len(fails)} failing chunks cover={cover} red={RED}')
