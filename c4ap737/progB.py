# progB (Quantavane, own code, 12 Dec 2026): #737 4a independent BACKWARD pass.
# Different from progA in formulation and arithmetic:
#  - stage literals parsed from Solution.lean (and compared field by field with certificate.json);
#  - rows and Lean score literals transcribed by hand (classScore tables of Gadget28Sync.lean, test 2 in the Lean's
#    negated sign: rejected iff total > 0), row-level synchronisation check over all 19,683 ordered triples;
#  - (A.1) rows and step weights in mpmath interval arithmetic (512 bits), then outward rounding to a 2^-96 integer grid;
#  - backward DP over the 28 steps, one row at a time (no class grouping, no matrix powers);
#  - Perron: vector-free test by the characteristic polynomial for K (lower) and the tilted K-, K+ (upper), plus the
#    supplied vectors checked by cross-multiplied integer inequalities.
# Usage: progB.py SOLUTION.lean CERT.json [--red NAME]
import sys, re, json
from fractions import Fraction as F
import mpmath
from mpmath import mp, iv

sol_path, cert_path = sys.argv[1], sys.argv[2]
red = sys.argv[sys.argv.index('--red') + 1] if '--red' in sys.argv else None
mp.prec = 640; iv.prec = 512
G = 1 << 96

txt = open(sol_path).read()
FIELDS = ['zn', 'zd', 'sn', 'sd', 'vn', 'vd', 'pn', 'pd', 'qn', 'qd', 'v00', 'v01', 'vm0', 'vm1', 'vp0', 'vp1', 'tn', 'td']
stages = []
for k in range(1, 5):
    body = re.search(r'def stage%d : StepCert :=\s*\{(.*?)\}' % k, txt, re.S).group(1)
    d = dict((a, int(b)) for a, b in re.findall(r'(\w+) := (\d+)', body))
    assert sorted(d) == sorted(FIELDS); stages.append(d)
js = json.load(open(cert_path))
LIT_EQ = all(stages[k][f] == js[k][f] for k in range(4) for f in FIELDS)
print('Solution.lean literals == certificate.json:', LIT_EQ)

ROWS = [209, 57, 85, 177, 29, 109, 205, 229, 233, 173, 99, 139, 39, 120,
        75, 135, 180, 216, 116, 236, 226, 18, 156, 198, 170, 46, 78]
BLOCK = 19
ETA = (313235968350, 10 ** 12); BCONST = (288788, 10 ** 6)
S1A = (-8, -8, 6, 2, 16, 16); S1B = (0, 6, 3, 3, 0, -6)
S2A = (0, -6, -7, 1, 0, 6);   S2B = (8, 8, -4, -4, -16, -16)
LHEAD = (2, 2, -4, 3, -3, -3); UHEAD = [-13, -8, -1, -1, 6, 1]

if red == 'tn_plus1': stages[3]['tn'] += 1   # info: +1e-11 (exact margin allows it)
if red == 'tn_plus2': stages[3]['tn'] += 2   # red: +2e-11 at stage 4
if red == 's_up':    stages[0]['sn'] += 10 ** 10
if red == 'v01_one': stages[0]['v01'] = 1
if red == 'vp1_one': stages[0]['vp1'] = 1
if red == 'thr2c5':  UHEAD[5] += 1

gb = lambda r, d: (r >> d) & 1
srcP = lambda isB, r: gb(r, 1) if isB else gb(r, 0)
tgtP = lambda isB, r: 1 - gb(r, 0) if isB else 1 - gb(r, 1)
def cidx(r):
    s, t, h = srcP(False, r), tgtP(False, r), 1 - gb(r, 4)
    if s == 0: return (0 if h == 0 else 1) if t == 0 else 2
    return 3 if t == 0 else (4 if h == 0 else 5)

# ---- row-level synchronisation, Lean sign convention ----
def two_ones(a, b, c): return ((a & b) & (255 ^ c)) | ((a & c) & (255 ^ b)) | ((b & c) & (255 ^ a))
def sync():
    bad = 0; n_locked = 0
    for i in range(27):
        for j in range(27):
            for k in range(27):
                ra, rb, rc = ROWS[i], ROWS[j], ROWS[k]
                if two_ones(ra, rb, rc) & 252: continue
                if not (i == j == k):
                    for isB in (False, True):
                        if not (sum(srcP(isB, x) for x in (ra, rb, rc)) == 2 or sum(tgtP(isB, x) for x in (ra, rb, rc)) == 1):
                            bad += 1
                cs = [cidx(x) for x in (ra, rb, rc)]
                for isB in (False, True):
                    ss = sum(srcP(isB, x) for x in (ra, rb, rc)); ts = sum(tgtP(isB, x) for x in (ra, rb, rc))
                    if ss == 1 and ts == 1:   # test 1
                        n_locked += 1
                        if BLOCK in (i, j, k): bad += 1; continue
                        if sum((S1B if isB else S1A)[c] for c in cs) > 0: bad += 1
                        if not isB and sum(LHEAD[c] for c in cs) < 1: bad += 1
                    if ss == 2 and ts == 2:   # test 2 (negated)
                        n_locked += 1
                        if BLOCK in (i, j, k): bad += 1; continue
                        if sum((S2B if isB else S2A)[c] for c in cs) < 0: bad += 1
                        if not isB and sum(UHEAD[c] for c in cs) > -1: bad += 1
    return bad, n_locked
SB, NL = sync()
SYNC = SB == 0
print('row-level sync over 19,683 ordered triples: locked=%d violations=%d -> %s' % (NL, SB, SYNC))

def I(n, d=1): return iv.mpf(n) / iv.mpf(d)
def lo_hi(x):
    a, b = mp.make_mpf(x._mpi_[0]), mp.make_mpf(x._mpi_[1]); assert a <= b; return a, b
def gfloor(x): return int(mp.floor(lo_hi(x)[0] * G))
def gceil(x):  return int(mp.ceil(lo_hi(x)[1] * G))
def strict_lt(x, y): return lo_hi(x)[1] < lo_hi(y)[0]

C = I(223, 100); C7 = C ** 7; ETAI = I(*ETA); BI = I(*BCONST)

def stage(st):
    z = I(st['zn'], st['zd']); s = I(st['sn'], st['sd']); v = I(st['vn'], st['vd'])
    p = I(st['pn'], st['pd']); q = I(st['qn'], st['qd'])
    beta = z / 3; c0 = beta * beta * ETAI * BI
    def row(h, a): return strict_lt(h * h, a * h + c0)
    hs = s ** 251; ok_s = row(hs, beta * ETAI * I(251, 22))
    Dd = 12 + 44 * s; hv = v ** 640; ok_v = row(hv, beta * ETAI * 640 / Dd)
    N = 48 + 2 * Dd * v; x = (4 + 4 * z) / N; y = I(1, 16)
    ok_1 = row(p ** 137 * q ** 6, beta * ETAI * (137 * x + 6 * y))
    U0 = beta * ETAI * (3 * x + 180 * y); R0 = beta * BI / U0
    ok_2 = row(p ** 9 * q ** 718 / U0 ** 3, beta * ETAI * (3 * R0 + 178 * y))
    X = N * p; Y = 128 * q

    def wts(Xv, Yv):
        fX = Xv / C7; fY = (64 + Yv) / C7
        out = []
        for r in ROWS:
            k5 = gb(r, 2) + gb(r, 3) + gb(r, 5) + gb(r, 6) + gb(r, 7); k4 = gb(r, 2) + gb(r, 3) + gb(r, 6) + gb(r, 7)
            fS = (1 if gb(r, 4) else 2) / C
            w0 = fX ** k5 * fY ** (5 - k5); wm = w0 * fS; w27 = fX ** k4 * fY ** (4 - k4) * fS
            out.append(((gfloor(w0), gceil(w0)), (gfloor(wm), gceil(wm)), (gfloor(w27), gceil(w27))))
        return out

    def back(W, up, include, score):
        # backward DP. key (b colour, E = end port of step 27 = required start port of step 0, cur src port, score)
        mul = (lambda a, b: -((-a * b) // G)) if up else (lambda a, b: (a * b) // G)
        ud = 1 if up else 0
        st_ = {}
        for i, r in enumerate(ROWS):
            if not include(i): continue
            key = (gb(r, 5), tgtP(True, r), srcP(True, r), score(i, 27))
            st_[key] = st_.get(key, 0) + W[i][2][ud]
        for step in range(26, 0, -1):
            isB = step >= 14; nx = {}
            for (b, E, cur, sc), val in st_.items():
                for i, r in enumerate(ROWS):
                    if not include(i) or tgtP(isB, r) != cur: continue
                    kk = (b, E, srcP(isB, r), sc + score(i, step)); nx[kk] = nx.get(kk, 0) + mul(val, W[i][1][ud])
            st_ = nx
        return st_

    def finish(W, up, include, score, badp):
        mul = (lambda a, b: -((-a * b) // G)) if up else (lambda a, b: (a * b) // G)
        ud = 1 if up else 0
        st_ = back(W, up, include, score); K = [[0, 0], [0, 0]]
        for (b, E, cur, sc), val in st_.items():
            for i, r in enumerate(ROWS):
                if not include(i) or tgtP(False, r) != cur or srcP(False, r) != E: continue
                if badp(sc + score(i, 0)): K[1 - gb(r, 4)][b] += mul(val, W[i][0][ud])
        return K

    zero = lambda i, t: 0
    def sc_fn(A, Bt, H):
        return lambda i, t: (A[cidx(ROWS[i])] - H[cidx(ROWS[i])]) if t == 0 else (A if t <= 13 else Bt)[cidx(ROWS[i])]
    nb = lambda i: i != BLOCK
    W = wts(X, Y)
    Kall = finish(W, False, lambda i: True, zero, lambda s_: True)
    Kb1 = finish(W, True, nb, sc_fn(S1A, S1B, LHEAD), lambda s_: s_ < 0)
    Kb2 = finish(W, True, nb, sc_fn(S2A, S2B, UHEAD), lambda s_: s_ > 0)
    TT = I(2001, 2000)
    Km = finish(wts(X * TT ** -718, Y * TT ** 9), True, lambda i: True, zero, lambda s_: True)
    Kp = finish(wts(X * TT ** 6, Y * TT ** -137), True, lambda i: True, zero, lambda s_: True)
    K = [[Kall[a][b] - Kb1[a][b] - Kb2[a][b] for b in (0, 1)] for a in (0, 1)]
    kpos = all(K[a][b] > 0 for a in (0, 1) for b in (0, 1))
    T = gceil((I(st['tn'], st['td']) / C) ** 1000)
    (a, b_), (c_, d) = K
    lam_ge = lambda M, L: L <= max(M[0][0], M[1][1]) or (L - M[0][0]) * (L - M[1][1]) <= M[0][1] * M[1][0]
    lam_lt = lambda M, L: L > max(M[0][0], M[1][1]) and (L - M[0][0]) * (L - M[1][1]) > M[0][1] * M[1][0]
    lamK = (iv.mpf(a + d) + iv.sqrt(iv.mpf((a - d) ** 2 + 4 * b_ * c_))) / 2
    L = gfloor(lamK / G) - 1
    det_ok = lam_ge(K, L) and lam_ge(K, T) and T <= L + 1 and lam_lt(Km, L) and lam_lt(Kp, L)
    v = (st['v00'], st['v01']); vm = (st['vm0'], st['vm1']); vp = (st['vp0'], st['vp1'])
    Kv = [K[i][0] * v[0] + K[i][1] * v[1] for i in (0, 1)]
    vec_ok = all(T * v[i] <= Kv[i] for i in (0, 1))
    for M, u in ((Km, vm), (Kp, vp)):
        Mu = [M[i][0] * u[0] + M[i][1] * u[1] for i in (0, 1)]
        vec_ok = vec_ok and all(Mu[i] * v[j] < Kv[j] * u[i] for i in (0, 1) for j in (0, 1))
    margin = float(mpmath.log10(mpmath.mpf(L) / T)) if L > 0 else float('-inf')
    return dict(parts=(ok_s, ok_v, ok_1, ok_2, kpos, det_ok, vec_ok), margin=margin, K=K, Kb1=Kb1, Kb2=Kb2,
                t=F(st['tn'], st['td']), z=F(st['zn'], st['zd']))

allok = SYNC and LIT_EQ; prev = None
for k, st in enumerate(stages, 1):
    R = stage(st)
    chain = (k == 1 and R['z'] == 2) or (prev is not None and R['z'] < prev)
    ok = all(R['parts']) and chain; allok = allok and ok
    print('stage %d: parts(s,v,1,2,Kpos,charpoly,vectors)=%s chain=%s log10(lamK_lo/target)=%.3e'
          % (k, R['parts'], chain, R['margin']))
    print('   Kb1*2^64=%s' % [x >> 32 for row in R['Kb1'] for x in row])
    print('   Kb2*2^64=%s' % [x >> 32 for row in R['Kb2'] for x in row])
    prev = R['t']
print('RESULT progB red=%s final_t=%s : %s' % (red, prev, 'PASS' if allok else 'REFUSED'))
