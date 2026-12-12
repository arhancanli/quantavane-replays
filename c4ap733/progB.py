#!/usr/bin/env python3
"""Program B (Quantavane replay of teorth/optimizationproblems #733, constant 4a). Independent of progA.py.

B = boolean-grid reachability for Lemma 2.2, step-0/step-15 pair enumeration with 14/15-step reachability for
Lemma 2.4, sumset polynomial for Lemma 2.5, exact Fraction witnesses for Lu eq. (A.1) (Table 2 floors typed in
from Lu's PDF), BACKWARD module DP with exact integer polynomials (python-flint fmpz_poly; the only rounding is
floor/ceil of each atom weight to 2^-64), macro edges as 4x4 matrices over (port, any-companion) with polynomial
entries in the occupancy k, exact integer spectral and z tests. Usage: progB.py SPEC [--red nobc|blk0|occ10|l0|tgt]
"""
import json, sys, itertools, math
from fractions import Fraction as Q
import numpy as np
import flint
from flint import fmpz_poly, arb

flint.ctx.prec = 600
args = sys.argv[1:]
spec = json.load(open(args[0])); red = args[args.index('--red') + 1] if '--red' in args else None
inn = spec['inner']; AT = [tuple(a) for a in inn['atoms']]; L = inn['length']; J = spec['length']
LO = inn['scores']['lower']; UP = inn['scores']['upper']
LS = list(inn['scores']['lower_start']); US = list(inn['scores']['upper_start'])
BLK = set(inn['blocking']) | ({0} if red == 'blk0' else set())
BC = None if red == 'nobc' else spec.get('blocker_class')
if '--bc' in args: BC = [int(x) for x in args[args.index('--bc') + 1].split(',')]
if red == 'l0': LS = [x + 1 for x in LS]
TGT = 2229671139787 + (1 if red == 'tgt' else 0)
assert inn['ports'] == [[0, 0], [15, 0]] and spec['ports'] == [[0, 23, 0], [2, 23, 0]] and inn['atom_scalar_mask'] == 32
B0 = lambda a: a[2] & 1
def iscand(a, pos):  # pos 0 -> step 0, pos 1 -> step 15
    return BC is not None and a[3] == BC[2 * pos] and B0(a) == BC[2 * pos + 1]
def occ(r, k):
    if red == 'occ10': return 10 <= k <= 21
    lo_ok = 3 * k > J or (3 * k == J and r == 0); hi_ok = 3 * k < 2 * J or (3 * k == 2 * J and r == 1)
    return lo_ok and hi_ok
def say(s): print(s, flush=True)

M = np.array([[(a[2] >> j) & 1 for j in range(6)] for a in AT])
def triples(colmask):
    out = []
    for tr in itertools.product(range(27), repeat=3):
        ssum = M[list(tr)].sum(0)
        if not np.any((ssum == 2) & colmask): out.append(tr)
    return out
ALL = np.ones(6, bool); NO0 = np.array([False] + [True] * 5)
T6 = triples(ALL); T5 = triples(NO0)
say(f"B triples: compatible on 6 bits {len(T6)}, on bits 1-5 {len(T5)}")

DEL = []
for i, a in enumerate(AT):
    assert UP[i] == 6 - 9 * a[0]
    d = Q(LO[i] + 1872 - 5616 * a[0], 2247); assert d.denominator == 1 and -2 <= d <= 1; DEL.append(int(d))

# ---- Lemma 2.2: boolean grids over (sum n1, sum delta) ----
NN, DD, OF = 3 * L + 1, 9 * L + 1, 6 * L
grp = {}
for tr in T6:
    g = (tuple(AT[i][1] for i in tr), len(set(tr)) > 1, any(AT[i][3] in BLK for i in tr),
         sum(AT[i][0] for i in tr), sum(DEL[i] for i in tr))
    grp.setdefault(tuple(AT[i][0] for i in tr), set()).add(g)
bad22 = 0
n1g = np.arange(NN)[:, None]; sdg = np.arange(DD)[None, :] - OF
for S in itertools.product((0, 1), repeat=3):
    cur = {(S, False, False): np.zeros((NN, DD), bool)}; cur[(S, False, False)][0, OF] = True
    for t in range(L):
        nxt = {}
        for (st, uq, bk), A in cur.items():
            for (dst, u2, b2, dn, dd) in grp.get(st, ()):
                key = (dst, uq or u2, bk or b2)
                Bm = nxt.setdefault(key, np.zeros((NN, DD), bool))
                if dd >= 0: Bm[dn:, dd:] |= A[:NN - dn, :DD - dd]
                else: Bm[dn:, :DD + dd] |= A[:NN - dn, -dd:]
        cur = nxt
    for (st, uq, bk), A in cur.items():
        if st != S or not uq or not A.any(): continue
        if bk: bad22 += 1; continue
        hi = sum(US[s] for s in S) + 18 * L - 9 * n1g
        lo = sum(LS[s] for s in S) - 1872 * 3 * L + 5616 * n1g + 2247 * sdg
        bad22 += int((A & (hi >= 3) & (lo >= 3)).sum())
say(f"B Lemma2.2 {'PASS' if bad22 == 0 else 'FAIL'} bad_cells={bad22}")

# ---- Lemma 2.4: enumerate step-0 and step-15 triples, 8x8 boolean reachability in between ----
st3 = lambda tr, k: tuple(AT[i][k] for i in tr)
idx = {s: n for n, s in enumerate(itertools.product((0, 1), repeat=3))}
A6 = np.zeros((8, 8), int)
for tr in T6: A6[idx[st3(tr, 0)], idx[st3(tr, 1)]] = 1
def bpow(Am, n):
    R = np.eye(8, dtype=int)
    for _ in range(n): R = ((R @ Am) > 0).astype(int)
    return R
R14, R15 = bpow(A6, 14), bpow(A6, 15)
F0 = {(idx[st3(tr, 0)], idx[st3(tr, 1)], sum(B0(AT[i]) for i in tr), tuple(iscand(AT[i], 0) for i in tr)) for tr in T5}
F15 = {(idx[st3(tr, 0)], idx[st3(tr, 1)], sum(1 - B0(AT[i]) for i in tr), tuple(iscand(AT[i], 1) for i in tr)) for tr in T5}
hits24 = 0
for (s0, d0, sb, c0) in F0:
    if sb not in (1, 2): continue
    for (s15, d15, sc, c15) in F15:
        if sc == sb and R14[d0, s15] and R15[d15, s0] and any(x and y for x, y in zip(c0, c15)): hits24 += 1
say(f"B Lemma2.4 {'PASS' if hits24 == 0 else 'FAIL'} hits={hits24}")

# ---- Lemma 2.5: sumsets of admissible occupancies ----
bad25 = 0
for s in (1, 2):
    for r in itertools.product((0, 1), repeat=3):
        if sum(r) != s: continue
        P = fmpz_poly([1])
        for ri in r: P = P * fmpz_poly([1 if occ(ri, k) else 0 for k in range(J + 1)])
        c = P.coeffs(); bad25 += int(c[s * J]) if s * J < len(c) else 0
say(f"B Lemma2.5 {'PASS' if bad25 == 0 else 'FAIL'} count={bad25}")
if bad22 or hits24 or bad25:
    say("B RESULT sync FAIL (nothing certified)"); sys.exit(0)

# ---- witnesses (exact) ----
ETA = Q(313436531305, 10**12)
TB = {b: Q(v, 10**12) for b, v in {144: 328092514121, 182: 328035264355, 183: 328032524173,
                                    252: 327984670844, 641: 327904358794}.items()}
def A1(b, u, h, beta): return h * (h - beta * ETA * u) < beta * beta * ETA * TB[b]
def ar(x): return arb(flint.fmpq(x.numerator, x.denominator))
def Harb(b, u, beta):
    e, B, u, be = ar(ETA), ar(TB[b]), ar(u), ar(beta)
    return be / 2 * (e * u + (e * e * u * u + 4 * e * B).sqrt())
def below(a, dig=30):
    fl = (a.mid() * arb(10) ** dig).floor().mid()
    return Q(int(fl.unique_fmpz()), 10**dig) - Q(1, 10**dig)
def witness(z):
    beta = z / 3
    s = below(Harb(252, Q(251, 22), beta) ** (arb(1) / 251))
    Dd = 12 + 44 * s
    v = below(Harb(641, Q(640) / Dd, beta) ** (arb(1) / 640))
    N = 48 + 2 * Dd * v; x = (4 + 4 * z) / N; y = Q(1, 16)
    U0 = beta * ETA * (3 * x + 180 * y); R0 = beta * TB[183] / U0
    t1 = Harb(144, 137 * x + 6 * y, beta).log() - arb(10) ** -22
    t2 = Harb(182, 3 * R0 + 178 * y, beta).log() + 3 * ar(U0).log() - arb(10) ** -22
    det = 137 * 718 - 54
    p = below(((718 * t1 - 6 * t2) / det).exp()); q = below(((137 * t2 - 9 * t1) / det).exp())
    ok = (A1(252, Q(251, 22), s**251, beta), A1(641, Q(640) / Dd, v**640, beta),
          A1(144, 137 * x + 6 * y, p**137 * q**6, beta), A1(182, 3 * R0 + 178 * y, p**9 * q**718 / U0**3, beta))
    return ok, N * p, 128 * q

FN, FD = 223, 100; f = Q(FN, FD); PW = 64; D = 35250
def wint(w, up):
    n = w.numerator << PW
    return -((-n) // w.denominator) if up else n // w.denominator
def module_tables(X, Z, up):
    Xn, Zn = X / f**7, Z / f**7
    def w(a, erase0):
        r = Q(1)
        for j in range(5):
            if j == 0 and erase0: continue
            r *= Xn if (a[2] >> j) & 1 else Zn
        return wint(r * (Q(1) if (a[2] >> 5) & 1 else Q(2)) / f, up)
    WE = [w(a, True) for a in AT]; WN = [w(a, False) for a in AT]
    out = {}
    for er in (False, True):
        tab = {}
        for r1 in (0, 1):
            cur = {(r1, False, None, None, None): fmpz_poly([1])}
            for t in range(L - 1, -1, -1):
                nxt = {}
                erase0 = t in (0, 15) or (er and t == 23)
                for (fr, bk, e, c2, cb), P in cur.items():
                    for i, a in enumerate(AT):
                        if a[1] != fr or (t == 0 and a[0] != r1): continue
                        e2, c22, cb2 = e, c2, cb
                        if er and t == 23: e2 = B0(a)
                        if t == 15: c22 = 1 - B0(a); cb2 = iscand(a, 1)
                        if t == 0: key = ('end', bk or AT[i][3] in BLK, e2, c22, cb2 and iscand(a, 0), B0(a))
                        else: key = (a[0], bk or a[3] in BLK, e2, c22, cb2)
                        term = (P * (WE[i] if erase0 else WN[i])).left_shift(a[0] * 128 + DEL[i] + 2)
                        nxt[key] = nxt[key] + term if key in nxt else term
                cur = nxt
            for (_, bk, e, c2, isb, b2), P in cur.items():
                tot = 0
                for ex, c in enumerate(P.coeffs()):
                    if c == 0: continue
                    n1, sd = ex // 128, ex % 128 - 2 * L
                    adm = bk or (US[r1] + 6 * L - 9 * n1 > 0 and LS[r1] - 1872 * L + 5616 * n1 + 2247 * sd > 0)
                    if adm: tot += int(c)
                kk = (b2, c2, bool(isb), e)
                tab[kk] = tab.get(kk, 0) + tot
        out[er] = tab
    return out
def kmat(X, Z, up):
    T = module_tables(X, Z, up)
    K = [[0, 0], [0, 0]]
    for e0 in (0, 1):
        for e2 in (0, 1):
            Pm = None
            for r in range(J):
                tab = T[r in (0, 2)]
                Mr = [[fmpz_poly([]) for _ in range(4)] for _ in range(4)]
                for (b2, c2, isb, e), V in tab.items():
                    if (r == 0 and e != e0) or (r == 2 and e != e2): continue
                    for ab in (0, 1):
                        Mr[2 * b2 + ab][2 * c2 + (ab | isb)] += fmpz_poly([0] * b2 + [V])
                if Pm is None: Pm = Mr; continue
                Pm = [[sum((Pm[i][k] * Mr[k][j] for k in range(4)), fmpz_poly([])) for j in range(4)] for i in range(4)]
            tot = 0
            for b in (0, 1):
                for abe in (0, 1):
                    for k, c in enumerate(Pm[2 * b][2 * b + abe].coeffs()):
                        if abe or occ(b, k): tot += int(c)
            K[e0][1 - e2] += tot
    return K
def two_rho(K, up):  # 2*rho*scale, floor (up=False) or ceil (up=True)
    a, b, c, d = K[0][0], K[0][1], K[1][0], K[1][1]
    r = math.isqrt((a - d) ** 2 + 4 * b * c)
    return a + d + r + (1 if up else 0)
EXP = PW * L * J
tt = Q(1000001, 1000000)
def rnd(zk):
    z = Q(zk, 10**12)
    ok, X, Y = witness(z)
    if not all(ok): return None, f"A1 FAIL {ok}"
    K0 = kmat(X, 64 + Y, False)
    Km = kmat(X * tt**-718, 64 + Y * tt**9, True); Kp = kmat(X * tt**6, 64 + Y * tt**-137, True)
    if min(min(r) for r in K0) <= 0: return None, "K0 not positive"
    r0, rm, rp = two_rho(K0, False), two_rho(Km, True), two_rho(Kp, True)
    if not (rm < r0 and rp < r0): return None, "tilt FAIL"
    lg = (math.log(r0) - (EXP + 1) * math.log(2)) / D + math.log(FN / FD)  # float guess for log z
    k = int(math.exp(lg) * 1e12) + 2
    lhs_c = (2 ** (EXP + 1)) * FD**D; rhs_c = r0 * FN**D * 10 ** (12 * D)
    while not (k**D * lhs_c < rhs_c): k -= 1
    assert not ((k + 1) ** D * lhs_c < rhs_c)
    return k, (f"z={zk} -> {k}  X~{float(X):.12f} Y~{float(Y):.12f} rho-/rho0~{rm/r0:.6f} rho+/rho0~{rp/r0:.6f} "
               f"K0~{[float(Q(x, 2**EXP)) for r in K0 for x in r]}")
zk = 2 * 10**12; chain = [zk]
for n in range(8):
    k, msg = rnd(zk); say(f"B round {n+1}: {msg}")
    if k is None or k <= zk: break
    zk = k; chain.append(k)
say(f"B RESULT chain={chain} certified Lambda > {chain[-1]}e-12 target {TGT}e-12: {'PASS' if chain[-1] >= TGT else 'FAIL'}")
