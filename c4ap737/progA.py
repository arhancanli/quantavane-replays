# progA (Quantavane, own code, 12 Dec 2026): #737 4a exact FORWARD pass in exact rationals.
# Reads as DATA ONLY: certificate.json (4 stages), Gadget28Sync.lean (row list, by regex), WeightsAndStepMatrix.lean
# (eta, b constants, by regex). Scores and thresholds from METHOD.md formulas: P=3(i+j)-2, Q=|i-j|-2h(i+j-1), D=i-j.
# Real-valued model (no fixed-point grid): z,s,v,p,q -> (A.1) rows; X=N p, Y=128 q; per-step row weights;
# K_all (all 27 rows) minus the two rejected-walk matrices (row 236 excluded, total score below first-row threshold);
# Collatz-Wielandt with the SUPPLIED vectors; tilted matrices (r=2001/2000) upper Collatz; target (t/2.23)^1000.
# Usage: progA.py CERT.json LEANDIR [--red NAME]
import sys, json, re, math
from fractions import Fraction as F

cert_path, leandir = sys.argv[1], sys.argv[2]
red = sys.argv[sys.argv.index('--red') + 1] if '--red' in sys.argv else None
stages = json.load(open(cert_path))
g = open(leandir + '/Gadget28Sync.lean').read()
rows = [int(x) for x in re.search(r'gadgetRows : Array Nat :=\s*#\[([^\]]*)\]', g, re.S).group(1).replace('\n', ' ').split(',')]
w = open(leandir + '/WeightsAndStepMatrix.lean').read()
eta = F(*map(int, re.search(r'def etaLo : Nat := ratDown (\d+) (\d+)', w).groups()))
bb = F(*map(int, re.search(r'def bLo : Nat := ratDown (\d+) (\d+)', w).groups()))
assert len(rows) == 27 and rows[19] == 236
C = F(223, 100); TT = F(2001, 2000)
bit = lambda r, d: (r >> d) & 1

# ---- red variants (stage-level) ----
if red == 'tn_plus1': stages[3]['tn'] += 1   # info: +1e-11 (exact margin allows it)
if red == 'tn_plus2': stages[3]['tn'] += 2   # red: +2e-11 at stage 4
if red == 's_up':      stages[0]['sn'] += 10**10                      # s +1e-3 at stage 1
if red == 'v01_one':   stages[0]['v01'] = 1                           # main Perron vector distorted
if red == 'vp1_one':   stages[0]['vp1'] = 1                           # tilted (+) vector distorted
THR = {1: [2, 2, -4, 3, -3, -3], 2: [13, 8, 1, 1, -6, -1]}
if red == 'thr2c5':    THR[2][5] -= 1                                 # = Lean uHeadA class-5 literal +1

def cls(r):
    i, j, h = bit(r, 0), 1 - bit(r, 1), 1 - bit(r, 4)
    m = sum(bit(r, d) for d in (2, 3, 5, 6, 7))
    P = 3 * (i + j) - 2; Q = abs(i - j) - 2 * h * (i + j - 1); D = i - j
    key = (i, j, m, h)
    order = [(0, 0, 0, 0), (0, 0, 3, 1), (0, 1, 3, 0), (1, 0, 2, 1), (1, 1, 2, 0), (1, 1, 4, 1)]
    return (order.index(key) if key in order else None), P, Q, D

info = {}
for r in rows:
    c, P, Q, D = cls(r)
    info[r] = dict(c=c, A1=4 * P - 2 * D, B1=3 * Q, A2=3 * Q - 4 * D, B2=4 * P)
nonblock = [r for r in rows if r != 236]
assert all(info[r]['c'] is not None for r in nonblock) and info[236]['c'] is None

# ---- class-level synchronisation (METHOD sec. 2): locked triples on A and B ----
def sync_ok():
    # port of a class on A: (i,j) ; on B roles swap: src=1-j, tgt=1-i. Marked counts are not used at class level;
    # the row-level check (all 19,683 ordered triples with the two-ones mask) is in progB.
    sizes = {}
    for r in nonblock: sizes[info[r]['c']] = sizes.get(info[r]['c'], 0) + 1
    ok = True
    for test in (1, 2):
        for isB in (False, True):
            for a in range(27):
                for b2 in range(27):
                    for c3 in range(27):
                        ra, rb, rc = rows[a], rows[b2], rows[c3]
                        tw = ((ra & rb) & (255 ^ rc)) | ((ra & rc) & (255 ^ rb)) | ((rb & rc) & (255 ^ ra))
                        if tw & 252: continue
                        if test == 1 and not (a == b2 == c3):   # propagation: a locked-free triple must hit a locked case
                            for B_ in (False, True):
                                sp0 = (lambda r: bit(r, 1)) if B_ else (lambda r: bit(r, 0))
                                tp0 = (lambda r: 1 - bit(r, 0)) if B_ else (lambda r: 1 - bit(r, 1))
                                if not (sp0(ra) + sp0(rb) + sp0(rc) == 2 or tp0(ra) + tp0(rb) + tp0(rc) == 1): ok = False
                        sp = (lambda r: bit(r, 1)) if isB else (lambda r: bit(r, 0))
                        tp = (lambda r: 1 - bit(r, 0)) if isB else (lambda r: 1 - bit(r, 1))
                        ss = sp(ra) + sp(rb) + sp(rc); ts = tp(ra) + tp(rb) + tp(rc)
                        if not ((test == 1 and ss == 1 and ts == 1) or (test == 2 and ss == 2 and ts == 2)): continue
                        if 236 in (ra, rb, rc): ok = False; continue
                        # on A step the test's A score, on B the B score; thresholds of the three first rows
                        key = ('B' if isB else 'A') + str(test)
                        if sum(info[x][key] for x in (ra, rb, rc)) > 0: ok = False
                        if not isB and sum(THR[test][info[x]['c']] for x in (ra, rb, rc)) < 1: ok = False  # first step is A
    return ok
SYNC = sync_ok()
print('sync (locked triples: no 236, local score sums <= 0, threshold sums >= 1):', SYNC)

def a1(h, a, c):  # (A.1) witness row: h^2 < a h + c
    return h * h < a * h + c

def stage(st):
    z = F(st['zn'], st['zd']); s = F(st['sn'], st['sd']); v = F(st['vn'], st['vd'])
    p = F(st['pn'], st['pd']); q = F(st['qn'], st['qd']); t = F(st['tn'], st['td'])
    beta = z / 3; cc = beta * beta * eta * bb
    ok_s = a1(s ** 251, beta * eta * F(251, 22), cc)
    Dd = 12 + 44 * s
    ok_v = a1(v ** 640, beta * eta * F(640) / Dd, cc)
    N = 48 + 2 * Dd * v; x = (4 + 4 * z) / N; y = F(1, 16)
    ok_1 = a1(p ** 137 * q ** 6, beta * eta * (137 * x + 6 * y), cc)
    U0 = beta * eta * (3 * x + 180 * y); R0 = beta * bb / U0
    ok_2 = a1(p ** 9 * q ** 718 / U0 ** 3, beta * eta * (3 * R0 + 178 * y), cc)
    X = N * p; Y = 128 * q
    c7 = C ** 7

    def weights(Xv, Yv):
        fX, fY = Xv / c7, (64 + Yv) / c7
        W = {}
        for r in rows:
            k5 = sum(bit(r, d) for d in (2, 3, 5, 6, 7)); k4 = k5 - bit(r, 5)
            fS = 1 / C if bit(r, 4) else 2 / C
            W[r] = (fX ** k5 * fY ** (5 - k5), fX ** k5 * fY ** (5 - k5) * fS, fX ** k4 * fY ** (4 - k4) * fS)
        return W

    def mat(isB, sel, Wpos, W):
        M = [[F(0), F(0)], [F(0), F(0)]]
        for r in rows:
            if not sel(r): continue
            s_, t_ = (bit(r, 1), 1 - bit(r, 0)) if isB else (bit(r, 0), 1 - bit(r, 1))
            M[s_][t_] += W[r][Wpos]
        return M
    mm = lambda A, B: [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]

    def kall(Xv, Yv):
        W = weights(Xv, Yv)
        MA = mat(False, lambda r: True, 1, W); MB = mat(True, lambda r: True, 1, W)
        M26 = [[F(1), F(0)], [F(0), F(1)]]
        for _ in range(13): M26 = mm(M26, MA)
        for _ in range(13): M26 = mm(M26, MB)
        K = [[None, None], [None, None]]
        for a in (0, 1):
            M0 = mat(False, lambda r: (bit(r, 4) == 0) == bool(a), 0, W)
            for b in (0, 1):
                M27 = mat(True, lambda r: (bit(r, 5) == 1) == bool(b), 2, W)
                Mf = mm(mm(M0, M26), M27); K[a][b] = Mf[0][0] + Mf[1][1]
        return K

    def kbad(Xv, Yv, test):
        # forward DP over (colour a, start port, current port, score) with integer numerators over a common
        # denominator per position type; rows grouped by (src, tgt, score, colour) at each step.
        W = weights(Xv, Yv)
        L = [math.lcm(*[W[r][k].denominator for r in nonblock]) for k in range(3)]
        Wi = {r: tuple(W[r][k].numerator * (L[k] // W[r][k].denominator) for k in range(3)) for r in nonblock}
        kA, kB = 'A%d' % test, 'B%d' % test
        st_ = {}
        for r in nonblock:
            key = (int(bit(r, 4) == 0), bit(r, 0), 1 - bit(r, 1), info[r][kA] - THR[test][info[r]['c']])
            st_[key] = st_.get(key, 0) + Wi[r][0]
        def group(isB, kpos, scorekey, extra=None):
            G = {}
            for r in nonblock:
                s_, t_ = (bit(r, 1), 1 - bit(r, 0)) if isB else (bit(r, 0), 1 - bit(r, 1))
                e = None if extra is None else extra(r)
                kk = (s_, t_, info[r][scorekey], e); G[kk] = G.get(kk, 0) + Wi[r][kpos]
            return G
        GA, GB = group(False, 1, kA), group(True, 1, kB)
        for step in range(1, 27):
            G = GA if step <= 13 else GB
            nx = {}
            for (a, p0, cur, sc), val in st_.items():
                for (s_, t_, ds, _), wv in G.items():
                    if s_ != cur: continue
                    kk = (a, p0, t_, sc + ds); nx[kk] = nx.get(kk, 0) + val * wv
            st_ = nx
        G27 = group(True, 2, kB, extra=lambda r: int(bit(r, 5) == 1))
        Kn = [[0, 0], [0, 0]]
        for (a, p0, cur, sc), val in st_.items():
            for (s_, t_, ds, b), wv in G27.items():
                if s_ != cur or t_ != p0: continue
                if sc + ds < 0: Kn[a][b] += val * wv     # total score below the first-row threshold -> rejected
        den = L[0] * L[1] ** 26 * L[2]
        return [[F(Kn[a][b], den) for b in (0, 1)] for a in (0, 1)]

    Kall = kall(X, Y); Kb1 = kbad(X, Y, 1); Kb2 = kbad(X, Y, 2)
    Km = kall(X * TT ** -718, Y * TT ** 9); Kp = kall(X * TT ** 6, Y * TT ** -137)
    K = [[Kall[a][b] - Kb1[a][b] - Kb2[a][b] for b in (0, 1)] for a in (0, 1)]
    kpos = all(K[a][b] > 0 for a in (0, 1) for b in (0, 1))
    v0 = (st['v00'], st['v01']); vm = (st['vm0'], st['vm1']); vp = (st['vp0'], st['vp1'])
    lam0 = min((K[i][0] * v0[0] + K[i][1] * v0[1]) / v0[i] for i in (0, 1))
    lamm = max((Km[i][0] * vm[0] + Km[i][1] * vm[1]) / vm[i] for i in (0, 1))
    lamp = max((Kp[i][0] * vp[0] + Kp[i][1] * vp[1]) / vp[i] for i in (0, 1))
    tgt = (t / C) ** 1000
    ok_spec = lam0 > 0 and lamm < lam0 and lamp < lam0 and tgt <= lam0
    lg = lambda fr: math.log10(fr.numerator) - math.log10(fr.denominator)
    return dict(ok=ok_s and ok_v and ok_1 and ok_2 and kpos and ok_spec,
                parts=(ok_s, ok_v, ok_1, ok_2, kpos, ok_spec),
                margin_t=lg(lam0 / tgt), margin_m=lg(lam0 / lamm), margin_p=lg(lam0 / lamp),
                kb1=[float(Kb1[a][b]) for a in (0, 1) for b in (0, 1)], kb2=[float(Kb2[a][b]) for a in (0, 1) for b in (0, 1)],
                lam0=float(lam0), t=t, z=z)

allok = SYNC; prev_t = None
only4 = '--stage4-only' in sys.argv   # red tn_plus2 touches stage 4 only; stages 1-3 PASS in the clean run
for k, st in enumerate(stages, 1):
    if red and not allok: print('red run: stopping at first refusal'); break
    if only4 and k < 4: prev_t = F(st['tn'], st['td']); continue
    R = stage(st)
    chain = (k == 1 and R['z'] == 2) or (prev_t is not None and R['z'] < prev_t)
    allok = allok and R['ok'] and chain
    print('stage %d: z=%s t=%s parts(s,v,1,2,Kpos,spec)=%s chain=%s log10 lam0/tgt=%.3e lam0/lamm=%.3e lam0/lamp=%.3e'
          % (k, float(R['z']), R['t'], R['parts'], chain, R['margin_t'], R['margin_m'], R['margin_p']))
    print('   Kb1*2^64=%s' % [round(x * 2 ** 64) for x in R['kb1']])
    print('   Kb2*2^64=%s' % [round(x * 2 ** 64) for x in R['kb2']])
    prev_t = R['t']
print('RESULT progA red=%s final_t=%s : %s' % (red, prev_t, 'PASS' if allok else 'REFUSED'))
