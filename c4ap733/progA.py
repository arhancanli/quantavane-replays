#!/usr/bin/env python3
"""Program A (Quantavane replay of teorth/optimizationproblems #733, constant 4a, [Qian2026]).

Own code, written from PROOF.md (claimant) and Lu arXiv:2611.30110v1 (Table 2, Prop 5.2, eq. (A.1)).
Never imports or runs the claimant's verifiers. Only the 840-byte w3a_spec.json is read as data.

A = max-plus DP for Lemma 2.2, set reachability for Lemma 2.4, literal enumeration for Lemma 2.5,
float64 forward DP for the transfer matrix with an explicit outward relative margin EPS (see README),
mpmath interval arithmetic (iv) for the four (A.1) witness inequalities.
Usage: progA.py SPEC [--red nobc|blk0|occ10|l0|tgt] [--bc a,b,c,d]
"""
import json, sys, itertools, math
import numpy as np
import mpmath as mp
from mpmath import iv

mp.mp.dps = 60; iv.dps = 60
args = sys.argv[1:]
spec = json.load(open(args[0]))
red = args[args.index('--red') + 1] if '--red' in args else None
inner = spec['inner']; AT = [tuple(a) for a in inner['atoms']]; L = inner['length']; J = spec['length']
LO = inner['scores']['lower']; UP = inner['scores']['upper']
L0 = list(inner['scores']['lower_start']); U0 = list(inner['scores']['upper_start'])
BLK = set(inner['blocking']); BC = spec.get('blocker_class')
if red == 'nobc': BC = None
if red == 'blk0': BLK = BLK | {0}
if red == 'l0': L0 = [x + 1 for x in L0]
if '--bc' in args: BC = [int(x) for x in args[args.index('--bc') + 1].split(',')]
TARGET = 2229671139788 if red == 'tgt' else 2229671139787
assert spec['states'] == 2 and inner['states'] == 2 and spec['rule'] == 'occupancy_with_start_ties'
assert inner['ports'] == [[0, 0], [15, 0]] and spec['ports'] == [[0, 23, 0], [2, 23, 0]]
assert inner['atom_width'] == 6 and inner['atom_scalar_mask'] == 32 and len(AT) == 27
assert len({a[2] for a in AT}) == 27
P0, P15, P23 = 0, 15, 23
bit = lambda a, j: (a[2] >> j) & 1
NA = len(AT)

def occ(r2, k):
    if red == 'occ10': return 10 <= k <= 21
    return (3 * k > J or (3 * k == J and r2 == 0)) and (3 * k < 2 * J or (3 * k == 2 * J and r2 == 1))

def cand(a, which):  # companion-blocker class test at step 0 (which=0) or step 15 (which=1)
    if BC is None: return False
    return a[3] == BC[2 * which] and bit(a, 0) == BC[2 * which + 1]

def compat(tr, bits):
    return all(sum(bit(AT[i], j) for i in tr) != 2 for j in bits)

out = []
def say(s): print(s, flush=True); out.append(s)

# ---------- Lemma 2.2 (max-plus over raw score sums) ----------
ALLB = range(6); NOB0 = range(1, 6)
T6 = [tr for tr in itertools.product(range(NA), repeat=3) if compat(tr, ALLB)]
say(f"A atom triples compatible on 6 bits: {len(T6)}")
G22 = {}  # (src, dst, unequal, blocker, dhi) -> max dlo   (max-plus: only the best dlo per group matters)
for tr in T6:
    g = (tuple(AT[i][0] for i in tr), tuple(AT[i][1] for i in tr), not (tr[0] == tr[1] == tr[2]),
         any(AT[i][3] in BLK for i in tr), sum(UP[i] for i in tr))
    G22[g] = max(G22.get(g, -10**18), sum(LO[i] for i in tr))
BYSRC = {}
for g, v in G22.items(): BYSRC.setdefault(g[0], []).append(g[1:] + (v,))
def lemma22():
    bad = 0; worst = {}
    for S in itertools.product((0, 1), repeat=3):
        cur = {(S, False, False, 0): 0}  # (state triple, unequal, blocker, sum hi raw) -> max sum lo raw
        for t in range(L):
            nxt = {}
            for (st, uq, bk, sh), sl in cur.items():
                for (dst, u2, b2_, dh, dl) in BYSRC.get(st, []):
                    key = (dst, uq or u2, bk or b2_, sh + dh); v = sl + dl
                    if nxt.get(key, -10**18) < v: nxt[key] = v
            cur = nxt
        for (st, uq, bk, sh), sl in cur.items():
            if st != S or not uq: continue
            if bk: bad += 1; continue
            H = sh + sum(U0[s] for s in S); Lo = sl + sum(L0[s] for s in S)
            worst[S] = max(worst.get(S, -10**18), min(H, Lo))
            if H >= 3 and Lo >= 3: bad += 1
    return bad, worst
bad22, w22 = lemma22()
say(f"A Lemma2.2 {'PASS' if bad22 == 0 else 'FAIL'} bad={bad22} max_min(sumhi,sumlo)_by_start={sorted(w22.items())}")

# ---------- Lemma 2.4 (reachability with port relaxation at steps 0,15) ----------
T5 = [tr for tr in itertools.product(range(NA), repeat=3) if compat(tr, NOB0)]
def grp(TT, fn):
    out = {}
    for tr in TT: out.setdefault(tuple(AT[i][0] for i in tr), set()).add((tuple(AT[i][1] for i in tr),) + fn(tr))
    return out
G6 = grp(T6, lambda tr: ())
G0 = grp(T5, lambda tr: (sum(bit(AT[i], 0) for i in tr), tuple(cand(AT[i], 0) for i in tr)))
G15 = grp(T5, lambda tr: (sum(1 - bit(AT[i], 0) for i in tr), tuple(cand(AT[i], 1) for i in tr)))
def lemma24():
    hits = 0
    for S in itertools.product((0, 1), repeat=3):
        cur = {(S, -1, (False,) * 3, -1, (False,) * 3)}
        for t in range(L):
            nxt = set()
            for (st, sb, c0, sc, cb) in cur:
                if t == P0:
                    for (ns, b, c) in G0.get(st, ()): nxt.add((ns, b, c, sc, cb))
                elif t == P15:
                    for (ns, c, c1) in G15.get(st, ()): nxt.add((ns, sb, c0, c, tuple(c0[q] and c1[q] for q in range(3))))
                else:
                    for (ns,) in G6.get(st, ()): nxt.add((ns, sb, c0, sc, cb))
            cur = nxt
        for (st, sb, c0, sc, cb) in cur:
            if st == S and sb == sc and sb in (1, 2) and any(cb): hits += 1
    return hits
h24 = lemma24()
say(f"A Lemma2.4 {'PASS' if h24 == 0 else 'FAIL'} witnesses={h24} (blocker_class={BC})")

# ---------- Lemma 2.5 (occupancy rule, literal) ----------
bad25 = 0
for s in (1, 2):
    for r in itertools.product((0, 1), repeat=3):
        if sum(r) != s: continue
        for k1 in range(J + 1):
            for k2 in range(J + 1):
                k3 = s * J - k1 - k2
                if 0 <= k3 <= J and occ(r[0], k1) and occ(r[1], k2) and occ(r[2], k3): bad25 += 1
say(f"A Lemma2.5 {'PASS' if bad25 == 0 else 'FAIL'} counterexamples={bad25}")
SYNC = bad22 == 0 and h24 == 0 and bad25 == 0
if '--synconly' in args: sys.exit(0)

# ---------- score decomposition (asserted on the data, used only for grid indexing) ----------
DEL = []
for i, a in enumerate(AT):
    assert UP[i] == 6 - 9 * a[0]
    q, r = divmod(LO[i] - (-1872 + 5616 * a[0]), 2247); assert r == 0 and -2 <= q <= 1
    DEL.append(q)
NG, DG, DOFF = L + 1, 3 * L + 1, 2 * L  # n1 in 0..L, sum delta in -2L..L
n1g = np.arange(NG)[:, None]; sdg = (np.arange(DG) - DOFF)[None, :]

def modules(Xn, Zn, sc1, sc0, erase23):
    """dict (b2, c2, isB2, e) -> normalized total weight of admitted closed modules (float64)."""
    cur = {}
    for t in range(L):
        nxt = {}
        for ia, a in enumerate(AT):
            er = {0} if t in (P0, P15) or (erase23 and t == P23) else set()
            w = 1.0
            for j in range(5):
                if j in er: continue
                w *= Xn if bit(a, j) else Zn
            w *= sc1 if bit(a, 5) else sc0
            dn, dd = a[0], DEL[ia]
            if t == 0:
                nk = (a[1], a[0], bit(a, 0), cand(a, 0), None, None, a[3] in BLK, None)
                arr = nxt.setdefault(nk, np.zeros((NG, DG))); arr[dn, DOFF + dd] += w
                continue
            for k, src in list(cur.items()):
                st, r1, b2, c0, c2, cb, bk, e = k
                if st != a[0]: continue
                if t == P15: c2 = 1 - bit(a, 0); cb = c0 and cand(a, 1)
                if erase23 and t == P23: e = bit(a, 0)
                bk = bk or (a[3] in BLK)
                nk = (a[1], r1, b2, c0, c2, cb, bk, e)
                arr = nxt.setdefault(nk, np.zeros((NG, DG)))
                if dd >= 0: arr[dn:, dd:] += w * src[:NG - dn, :DG - dd]
                else: arr[dn:, :DG + dd] += w * src[:NG - dn, -dd:]
        cur = nxt
    res = {}
    for k, arr in cur.items():
        st, r1, b2, c0, c2, cb, bk, e = k
        if st != r1: continue
        Shi = U0[r1] + 6 * L - 9 * n1g + 0 * sdg
        Slo = L0[r1] - 1872 * L + 5616 * n1g + 2247 * sdg
        adm = np.ones_like(arr, bool) if bk else ((Slo > 0) & (Shi > 0))
        tot = float(arr[adm].sum())
        if tot == 0: continue
        kk = (b2, c2, bool(cb), e if erase23 else None)
        res[kk] = res.get(kk, 0.0) + tot
    return res

def kmatrix(X, Z, f):
    Xn, Zn, sc1, sc0 = X / f**7, Z / f**7, 1 / f, 2 / f
    M = {False: modules(Xn, Zn, sc1, sc0, False), True: modules(Xn, Zn, sc1, sc0, True)}
    st = {}  # (start, cur, k, anyB2, B3, C3) -> value
    for r in range(J):
        er = r in (0, 2); nxt = {}
        for (b2, c2, isb, e), W in M[er].items():
            if r == 0:
                key = (b2, c2, b2, isb, e, None); nxt[key] = nxt.get(key, 0.0) + W; continue
            for (s0, cu, k, ab, B3, C3), v in st.items():
                if b2 != cu: continue
                key = (s0, c2, k + b2, ab or isb, B3, (1 - e) if r == 2 else C3)
                nxt[key] = nxt.get(key, 0.0) + v * W
        st = nxt
    K = np.zeros((2, 2))
    for (s0, cu, k, ab, B3, C3), v in st.items():
        if cu == s0 and (ab or occ(s0, k)): K[B3, C3] += v
    return K

def rho(a, b, c, d):
    return (a + d + mp.sqrt((a - d) ** 2 + 4 * b * c)) / 2

# ---------- (A.1) witnesses with interval checks ----------
F12 = mp.mpf(10) ** 12
ETA = mp.mpf(313436531305) / F12
BB = {144: 328092514121, 182: 328035264355, 183: 328032524173, 252: 327984670844, 641: 327904358794}
EI = iv.mpf(313436531305) / iv.mpf(10**12)
BI = {b: iv.mpf(v) / iv.mpf(10**12) for b, v in BB.items()}

def Hsup(b, u, beta):
    eta, B = ETA, mp.mpf(BB[b]) / F12
    return beta / 2 * (eta * u + mp.sqrt(eta**2 * u**2 + 4 * eta * B))

def a1(b, u, h, beta):  # rigorous: h(h - beta eta u) < beta^2 eta B (interval)
    lhs = h * (h - beta * EI * u); rhs = beta**2 * EI * BI[b]
    return lhs.b < rhs.a

def witnesses(zk):
    z = mp.mpf(zk) / F12; beta = z / 3; zi = iv.mpf(zk) / iv.mpf(10**12); bi = zi / 3
    shrink = 1 - mp.mpf(10) ** -30
    s = mp.mpf(mp.nstr(Hsup(252, mp.mpf(251) / 22, beta) ** (mp.mpf(1) / 251) * shrink, 40))
    D_ = 12 + 44 * s
    v = mp.mpf(mp.nstr(Hsup(641, 640 / D_, beta) ** (mp.mpf(1) / 640) * shrink, 40))
    N = 48 + 2 * D_ * v; x = (4 + 4 * z) / N; y = mp.mpf(1) / 16
    U0_ = beta * ETA * (3 * x + 180 * y); R0 = beta * (mp.mpf(BB[183]) / F12) / U0_
    t1 = mp.log(Hsup(144, 137 * x + 6 * y, beta)) - mp.mpf(10) ** -25
    t2 = mp.log(Hsup(182, 3 * R0 + 178 * y, beta)) + 3 * mp.log(U0_) - mp.mpf(10) ** -25
    det = 137 * 718 - 6 * 9
    la = (718 * t1 - 6 * t2) / det; lb = (137 * t2 - 9 * t1) / det
    p = mp.mpf(mp.nstr(mp.exp(la), 40)); q = mp.mpf(mp.nstr(mp.exp(lb), 40))
    # interval re-check of all four (A.1) rows
    si, vi, pi_, qi = iv.mpf(s), iv.mpf(v), iv.mpf(p), iv.mpf(q)
    Di = 12 + 44 * si; Ni = 48 + 2 * Di * vi; xi = (4 + 4 * zi) / Ni; yi = iv.mpf(1) / 16
    U0i = bi * EI * (3 * xi + 180 * yi); R0i = bi * BI[183] / U0i
    ok = [a1(252, iv.mpf(251) / 22, si**251, bi), a1(641, 640 / Di, vi**640, bi),
          a1(144, 137 * xi + 6 * yi, pi_**137 * qi**6, bi), a1(182, 3 * R0i + 178 * yi, pi_**9 * qi**718 / U0i**3, bi)]
    return ok, Ni * pi_, 128 * qi, (s, v, p, q)

EPS = 1e-9  # outward relative margin for float64 DP (a-priori bound ~2.2e-11, see README)
D = 35250
assert 30 * 1102 + 2 * 1095 == D
f = 2.2296
tt = mp.mpf(1000001) / 1000000

def one_round(zk):
    ok, Xi, Yi, wit = witnesses(zk)
    if not all(ok): return None, f"A1-FAIL {ok}"
    Xlo, Xhi, Ylo, Yhi = mp.mpf(Xi.a), mp.mpf(Xi.b), mp.mpf(Yi.a), mp.mpf(Yi.b)
    d = mp.mpf(10) ** -13
    K0 = kmatrix(float(Xlo * (1 - d)), float((64 + Ylo) * (1 - d)), f)
    Km = kmatrix(float(Xhi * tt**-718 * (1 + d)), float((64 + Yhi * tt**9) * (1 + d)), f)
    Kp = kmatrix(float(Xhi * tt**6 * (1 + d)), float((64 + Yhi * tt**-137) * (1 + d)), f)
    if not (K0 > 0).all(): return None, "K0 not positive"
    r0 = rho(*[mp.mpf(x) * (1 - EPS) for x in K0.flatten()])
    rm = rho(*[mp.mpf(x) * (1 + EPS) for x in Km.flatten()])
    rp = rho(*[mp.mpf(x) * (1 + EPS) for x in Kp.flatten()])
    if not (rm < r0 and rp < r0): return None, "tilt FAIL"
    zlo = mp.mpf(f) * r0 ** (mp.mpf(1) / D)
    k = int(mp.floor(zlo * F12 * (1 - mp.mpf(10) ** -30)))
    return k, f"z={zk/1e12:.12f} -> {k/1e12:.12f}  X={mp.nstr(Xlo,15)} Y={mp.nstr(Ylo,15)} rho-/rho0={mp.nstr(rm/r0,6)} rho+/rho0={mp.nstr(rp/r0,6)} K0={K0.flatten().tolist()}"

if not SYNC:
    say("A RESULT sync FAIL (no bound is certified)"); sys.exit(0)
zk = 2 * 10**12; chain = [zk]
for rnd in range(9):
    k, msg = one_round(zk)
    say(f"A round {rnd+1}: {msg}")
    if k is None: break
    if k <= zk: break
    zk = k; chain.append(zk)
final = chain[-1]
say(f"A RESULT chain={[c/1e12 for c in chain]} certified Lambda > {final/1e12:.12f} target {TARGET/1e12:.12f}: {'PASS' if final >= TARGET else 'FAIL'}")
