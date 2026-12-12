"""prog_b (Quantavane replay of teorth/optimizationproblems PR #668, problem 10c).
Independent program B: numpy float64 interval arithmetic, every operation rounded outward with np.nextafter
(IEEE-754 + - * / sqrt are correctly rounded); exp values from libm are only GUESSES, each one certified by an exact
rational Taylor bound of e^y; uniform grid + 4-way refinement cover; Sturm sequences for the barrier polynomials.
Usage: python3 -I prog_b.py [--selftest]"""
import sys, math, time
import numpy as np
from fractions import Fraction as F
NI, PI_ = -np.inf, np.inf
def dn(x): return np.nextafter(x, NI)
def up(x): return np.nextafter(x, PI_)
def fdn(q):
    f = float(q); return f if F(f) <= q else float(np.nextafter(f, NI))
def fup(q):
    f = float(q); return f if F(f) >= q else float(np.nextafter(f, PI_))
def K(q): q = F(q); return (np.float64(fdn(q)), np.float64(fup(q)))
def add(a, b): return (dn(a[0] + b[0]), up(a[1] + b[1]))
def sub(a, b): return (dn(a[0] - b[1]), up(a[1] - b[0]))
def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (dn(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))), up(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))))
def div(a, b):
    assert np.all(b[0] > 0), 'nonpositive denominator'
    return mul(a, (dn(1.0 / b[1]), up(1.0 / b[0])))
def sqp(a):  # square of an interval with lo >= 0
    assert np.all(a[0] >= -1e-300); lo = np.maximum(a[0], 0.0); return (np.maximum(dn(lo * lo), 0.0), up(a[1] * a[1]))
def sqa(a):  # square, any sign
    lo = np.where(a[0] >= 0, a[0] * a[0], np.where(a[1] <= 0, a[1] * a[1], 0.0))
    hi = np.maximum(a[0] * a[0], a[1] * a[1]); return (dn(lo), up(hi))
def powp(a, k):
    r = a
    for _ in range(k - 1): r = mul(r, a)
    return r
def scal(k, a): return mul(K(k), a)
ONE = K(1)
c_, r_, mu_ = F(37, 50), F(4, 25), F(3, 4)
cI, rI, muI, C3 = K(c_), K(r_), K(mu_), K(50)
A_ = F(91, 80); DK = [(F(12, 25), 1), (F(9, 50), 2), (F(133, 500), 4), (F(63, 50), 9), (F(7753, 500), 16)]
import os
RED = os.environ.get('QV_RED', '')
TGT_Q = F(1422, 500) if RED == 'target' else F(1423, 500)
GAM_ALL = F(140497, 500000) * (F(101, 100) if RED == 'gamma' else 1)
if RED == 'c3': C3 = K(1)
if RED == 'd1': DK[0] = (F(13, 25), 1)
# ---------------- certified w(t) = A t exp(-t^2/2) at float points ----------------
_cache = {}
def exp_cert(t):
    """returns (lo, hi) Fractions with lo <= exp(-t^2/2) <= hi; t a float (exact dyadic)"""
    if t in _cache: return _cache[t]
    y = F(t) ** 2 / 2
    if y > 600:                      # e^-y <= 2^-800 since y >= 800 ln 2 = 554.5; float rounding below is outward
        _cache[t] = (F(0), F(1, 2 ** 800)); return _cache[t]
    g = math.exp(-float(y))
    lo = F(g) * (1 - F(1, 2 ** 44)); hi = F(g) * (1 + F(1, 2 ** 44))
    N = int(3 * float(y)) + 45; term = F(1); S = F(1)
    for k in range(1, N + 1):
        term = term * y / k; S += term
    Eup = S + term * y / (N + 1) * F(N + 2) / (N + 2 - y)   # tail of e^y series
    assert lo * Eup <= 1 and hi * S >= 1, ('exp guess not certified', t)
    _cache[t] = (lo, hi); return lo, hi
def w_iv(ts):
    """interval of w at each float point in array ts"""
    lo = np.empty(len(ts)); hi = np.empty(len(ts))
    for i, t in enumerate(ts):
        l, h = exp_cert(float(t)); lo[i] = fdn(A_ * F(float(t)) * l); hi[i] = fup(A_ * F(float(t)) * h)
    return lo, hi
def Dpack(w):
    D = ONE; D1 = K(0); D2 = K(0); N1 = ONE
    for d, e in DK:
        we = powp(w, e)
        D = sub(D, scal(d, we)); N1 = add(N1, scal(d * (e - 1), we)); D1 = sub(D1, scal(d * e, powp(w, e - 1) if e > 1 else ONE))
        if e >= 2: D2 = sub(D2, scal(d * e * (e - 1), powp(w, e - 2) if e > 2 else ONE))
    N2 = add(mul(mul(w, D), (-D2[1], -D2[0])), scal(2, mul((-D1[1], -D1[0]), N1)))
    DwN2 = mul(sub(D, w), N2)
    Kq = (sub(mul(D, N1), DwN2), add(sub(scal(-3, mul(D, N1)), scal(2, mul(sqp(D), D1))), scal(2, DwN2)), (-DwN2[1], -DwN2[0]))
    return D, D1, N1, N2, Kq
def plus_cells(t1, t2):
    """arrays of cells [t1,t2] (x0 <= t, t1 >= 1): enclosures of a, p1, p2, psihat, epshat"""
    wl, _ = w_iv(t2); _, wh = w_iv(t1); w = (wl, wh)
    D, D1, N1, N2, (K4, K2, K0) = Dpack(w)
    x = (np.asarray(t1, float), np.asarray(t2, float)); x2 = sqp(x); q = div(N1, D)
    xm1 = sub(x2, ONE); xm3 = sub(x2, K(3))
    p1 = mul(q, div(xm1, x)); p1 = (-p1[1], -p1[0])
    p2 = add(mul(q, xm3), div(mul(mul(N2, w), sqa(xm1)), mul(sqp(D), x2)))
    psi = sub(mul(q, xm1), K(2))
    P = add(add(mul(K4, sqp(x2)), mul(K2, x2)), K0)
    eps = div(mul(w, P), mul(powp(D, 3), x2))
    eps = (np.maximum(eps[0], 0.0), np.maximum(eps[1], 0.0))   # true eps >= 0 on [x0,inf): certified by the 1D stage (required for PASS)
    return dict(a=div(w, D), p1=p1, p2=p2, psi=psi, eps=eps, P=P)
def tail_box(Tt, Tt2=None):
    """t in [Tt, Tt2] (Tt2=None: infinity), floats: s = 1/t in [1/Tt2, 1/Tt]; w in [w(Tt2), w(Tt)]"""
    w = (w_iv([Tt2])[0] if Tt2 else np.array([0.0]), w_iv([Tt])[1])
    s = (np.array([dn(1.0 / Tt2)]) if Tt2 else np.array([0.0]), np.array([up(1.0 / Tt)]))
    D, D1, N1, N2, (K4, K2, K0) = Dpack(w); q = div(N1, D); s2 = sqp(s); oms = sub(ONE, s2)
    p1s = mul(q, oms); p1s = (-p1s[1], -p1s[0])
    p2s2 = add(sub(q, scal(3, mul(q, s2))), div(mul(mul(N2, w), sqa(oms)), sqp(D)))
    return dict(a=div(w, D), p1s=p1s, p2s2=p2s2, psis2=sub(mul(q, oms), scal(2, s2)),
                Ps4=add(add(K4, mul(K2, s2)), mul(K0, sqp(s2))), s=s, s2=s2, Tt=Tt)
def Hp(a, b):
    a2, b2 = sqp(a), sqp(b); ab = mul(a, b)
    Q = add(add(ONE, mul(rI, add(a2, b2))), mul(muI, ab)); Q2 = sqp(Q); Q3 = mul(Q2, Q)
    Na = add(sub(ONE, mul(rI, a2)), mul(rI, b2)); Nb = add(sub(ONE, mul(rI, b2)), mul(rI, a2))
    Qa = add(scal(2 * r_, a), mul(muI, b)); Qb = add(scal(2 * r_, b), mul(muI, a))
    H = sub(add(a, b), div(mul(cI, ab), Q))
    Ha = sub(ONE, div(mul(mul(cI, b), Na), Q2)); Hb = sub(ONE, div(mul(mul(cI, a), Nb), Q2))
    Haa_ab = div(scal(2 * c_, mul(a, add(mul(mul(rI, a), Q), mul(Na, Qa)))), Q3)
    Hbb_ba = div(scal(2 * c_, mul(b, add(mul(mul(rI, b), Q), mul(Nb, Qb)))), Q3)
    t = sub(mul(add(sub(ONE, mul(rI, a2)), scal(3 * r_, b2)), Q), scal(2, mul(mul(b, Na), Qb)))
    Hab = div(mul((-cI[1], -cI[0]), t), Q3)
    E2ab = div(scal(-2 * c_, sub(sub(ONE, mul(rI, add(a2, b2))), mul(muI, ab))), Q2)
    return dict(H=H, Ha=Ha, Hb=Hb, Haa_ab=Haa_ab, Hbb_ba=Hbb_ba, Hab=Hab, E2ab=E2ab,
                Qa_=div(sub(Q, mul(cI, a)), Q), Qb_=div(sub(Q, mul(cI, b)), Q))
def sel(d, idx): return {k: (v[0][idx], v[1][idx]) if isinstance(v, tuple) else v for k, v in d.items()}
def check_pairs(P, M):
    a, b = P['a'], M['a']; h = Hp(a, b)
    Psi = add(add(div(mul(h['Ha'], P['psi']), b), div(mul(h['Hb'], M['psi']), a)), h['E2ab'])
    oneH = sub(ONE, h['H'])
    cross = sub(add(mul(h['Haa_ab'], sqa(P['p1'])), mul(h['Hbb_ba'], sqa(M['p1']))), scal(2, mul(h['Hab'], mul(P['p1'], M['p1']))))
    R = add(add(div(mul(h['Ha'], P['eps']), b), div(mul(h['Hb'], M['eps']), a)),
            add(add(mul(mul(h['Ha'], P['p2']), h['Qa_']), mul(mul(h['Hb'], M['p2']), h['Qb_'])), sub(h['E2ab'], mul(oneH, cross))))
    okH = (Psi[0] > 0) & (h['H'][0] >= 1)
    return (Psi[0] > 0) & ((h['H'][0] >= 1) | (R[0] > 0)), okH
def cover_ff(edges, maxlev=14):
    """cover x0 <= t+ <= t- <= T by uniform cells, refine failures 4-way"""
    cells = [(edges[i], edges[i + 1]) for i in range(len(edges) - 1)]
    I_, J_ = np.triu_indices(len(cells)); t1 = np.array([c[0] for c in cells]); t2 = np.array([c[1] for c in cells])
    pend = [(t1[I_], t2[I_], t1[J_], t2[J_])]; stats = dict(ok=0, okH=0, levels=0)
    for lev in range(maxlev):
        u1, u2, v1, v2 = [np.concatenate([p[k] for p in pend]) for k in range(4)]
        if len(u1) == 0 or len(u1) > 4000000: break
        stats['levels'] = lev + 1; nf = []
        for st in range(0, len(u1), 200000):
            sl = slice(st, st + 200000)
            Pc, Mc = plus_cells(u1[sl], u2[sl]), plus_cells(v1[sl], v2[sl])
            ok, okH = check_pairs(Pc, Mc); stats['ok'] += int(ok.sum()); stats['okH'] += int(okH.sum())
            f = ~ok; nf.append((u1[sl][f], u2[sl][f], v1[sl][f], v2[sl][f]))
        pend = []
        for (a1, a2, b1, b2) in nf:
            am = (a1 + a2) / 2; bm = (b1 + b2) / 2      # dyadic midpoints are exact in float
            for (x1, x2) in ((a1, am), (am, a2)):
                for (y1, y2) in ((b1, bm), (bm, b2)): pend.append((x1, x2, y1, y2))
        stats['failed_level_%d' % lev] = int(sum(len(p[0]) for p in nf))
    stats['unresolved'] = int(sum(len(p[0]) for p in pend)); return stats
def check_ft(edges, Tt):
    """t+ in a grid cell of [x0,Tt], t- >= Tt split into pieces [Tt+k,Tt+k+1] (k<48), dyadic [2^j,2^(j+1)], [2^30,inf)"""
    pieces = [(Tt + k, Tt + k + 1) for k in range(48)] + [(2.0 ** j, 2.0 ** (j + 1)) for j in range(6, 30)] + [(2.0 ** 30, None)]
    assert Tt + 48 == 64.0
    allok = None
    for (u, v) in pieces:
        ok, n = check_ft_piece(edges, u, v); allok = ok if allok is None else (allok & ok)
    return int(allok.sum()), n
def check_ft_piece(edges, Tt, Tt2):
    t1 = np.array(edges[:-1]); t2 = np.array(edges[1:]); P = plus_cells(t1, t2); M = tail_box(Tt, Tt2)
    n = len(t1); Mb = {k: ((np.repeat(v[0], n), np.repeat(v[1], n)) if isinstance(v, tuple) else v) for k, v in M.items()}
    a, b = P['a'], Mb['a']; h = Hp(a, b); oneH = sub(ONE, h['H'])
    pre = (M['psis2'][0][0] >= 0) and (M['Ps4'][0][0] >= 0)
    HaPsi = mul(h['Ha'], P['psi']); psi_ok = (HaPsi[0] > 0) & (HaPsi[0] / up(b[1]) + h['E2ab'][0] > 0) & (P['eps'][0] >= 0)
    R = add(add(mul(sub(add(mul(mul(h['Ha'], P['p2']), h['Qa_']), h['E2ab']), mul(oneH, mul(h['Haa_ab'], sqa(P['p1'])))), Mb['s2']),
                sub(mul(mul(h['Hb'], Mb['p2s2']), h['Qb_']), mul(oneH, mul(h['Hbb_ba'], sqa(Mb['p1s']))))),
            scal(2, mul(mul(oneH, h['Hab']), mul(mul(P['p1'], Mb['p1s']), Mb['s']))))
    ok = pre & psi_ok & ((h['H'][0] >= 1) | (R[0] > 0)); return ok, n
def check_tt(Tt):
    M = tail_box(Tt); h = Hp(M['a'], M['a']); oneH = sub(ONE, h['H'])
    A2 = sub(mul(mul(h['Ha'], M['p2s2']), h['Qa_']), mul(oneH, mul(h['Haa_ab'], sqa(M['p1s']))))
    B2 = sub(mul(mul(h['Hb'], M['p2s2']), h['Qb_']), mul(oneH, mul(h['Hbb_ba'], sqa(M['p1s']))))
    Cx = scal(2, mul(mul(oneH, h['Hab']), mul(M['p1s'], M['p1s']))); cl = min(Cx[0][0], 0.0)
    k1 = A2[0][0] + cl / 2; k2 = B2[0][0] + cl / 2; T2 = Tt * Tt
    okR = k1 > 0 and k2 > 0 and dn(dn(dn(k1 + k2) * T2) + h['E2ab'][0][0]) > 0
    okP = M['psis2'][0][0] > 0 and M['Ps4'][0][0] >= 0 and h['Ha'][0][0] * M['psis2'][0][0] * T2 / M['a'][1][0] + h['E2ab'][0][0] > 0
    return bool(okR and okP), dict(k1=float(k1), k2=float(k2))
# ---------------- x0, gluing, region I ----------------
def phi_pt(t):
    w = w_iv([t]); D = Dpack(w)[0]; return div(w, D)
def x0_bounds():
    lo, hi = 1.3, 1.5
    for _ in range(60):
        m = (lo + hi) / 2; v = phi_pt(m)
        if v[0][0] > 1: lo = m
        elif v[1][0] < 1: hi = m
        else: break
    assert phi_pt(lo)[0][0] > 1 and phi_pt(hi)[1][0] < 1; return lo, hi
X0L, X0H = x0_bounds()
_g = plus_cells(np.array([X0L]), np.array([X0H]))
C1 = mul(_g['p1'], (-np.array([X0H]), -np.array([X0L])))           # c1 = -x0 phi'(x0)
C2 = sub(mul(sqp((np.array([X0L]), np.array([X0H]))), scal(F(1, 2), _g['p2'])), C1)
def minus_cells(t1, t2):
    tau = (np.maximum(0.0, dn(dn(X0L / t2) - 1)), up(up(X0H / t1) - 1)); tau2 = sqp(tau); tau3 = mul(tau2, tau)
    a = add(add(add(ONE, mul(C1, tau)), mul(C2, tau2)), mul(C3, tau3))
    psi = add(add(add(sub(C1, K(2)), mul(sub(scal(2, C2), C1), tau)), scal(3, mul(C3, tau2))), mul(C3, tau3))
    return dict(a=a, psi=psi)
def region_I(tL, step, edges, Tt):
    n = int(math.ceil((X0H - tL) / step)); u = np.array([tL + i * step for i in range(n + 1)]); u[-1] = max(u[-1], X0H)
    Pm = minus_cells(u[:-1], u[1:]); t1 = np.array(edges[:-1]); t2 = np.array(edges[1:]); Mp = plus_cells(t1, t2)
    I_, J_ = np.meshgrid(np.arange(len(u) - 1), np.arange(len(t1)), indexing='ij'); I_, J_ = I_.ravel(), J_.ravel()
    P, M = sel(Pm, I_), sel(Mp, J_); h = Hp(P['a'], M['a'])
    Psib = add(add(div(mul(h['Ha'], P['psi']), M['a']), mul(h['Hb'], M['psi'])), mul(P['a'], h['E2ab']))
    okf = int((Psib[0] > 0).sum()); T = tail_box(Tt)
    n2 = len(u) - 1; Tb = {k: ((np.repeat(v[0], n2), np.repeat(v[1], n2)) if isinstance(v, tuple) else v) for k, v in T.items()}
    h2 = Hp(Pm['a'], Tb['a']); HaPsi = mul(h2['Ha'], Pm['psi'])
    okt = int(((HaPsi[0] > 0) & (HaPsi[0] / up(Tb['a'][1]) + mul(Pm['a'], h2['E2ab'])[0] > 0)).sum()) if T['psis2'][0][0] >= 0 else 0
    return okf, len(I_), okt, n2
# ---------------- barriers by Sturm sequences (exact) ----------------
def pmul(p, q):
    o = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): o[i + j] += x * y
    return o
def padd(p, q): n = max(len(p), len(q)); return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]
def pder(p): return [i * p[i] for i in range(1, len(p))]
def ev(p, x): s = F(0); [s := s * x + cf for cf in reversed(p)]; return s
def prem(a, b):
    a = a[:]
    while len(a) >= len(b) and any(a):
        k = a[-1] / b[-1]; sh = len(a) - len(b)
        for i, cf in enumerate(b): a[i + sh] -= k * cf
        a.pop()
    while a and a[-1] == 0: a.pop()
    return a
def sturm_roots(p, lo, hi):
    seq = [p, pder(p)]
    while len(seq[-1]) > 1:
        r = prem(seq[-2], seq[-1])
        if not r: break
        seq.append([-x for x in r])
    def V(x):
        sg = [ev(q, x) for q in seq]; sg = [v for v in sg if v != 0]; return sum(1 for i in range(len(sg) - 1) if (sg[i] > 0) != (sg[i + 1] > 0))
    return V(lo) - V(hi)
def positive01(p): return ev(p, F(0)) > 0 and ev(p, F(1)) > 0 and sturm_roots(p, F(0), F(1)) == 0
def barrier_ok(bk, gam):
    f = pmul([F(1), F(-1)], list(bk)); nr2 = [-x for x in padd([2 * v for v in pder(f)], pmul([F(0), F(4)], pder(pder(f))))]
    F3 = padd(pmul(padd([F(1)], [-x for x in f]), nr2), [-2 * gam])
    return positive01(list(bk)) and positive01(nr2) and positive01(F3), f
# ---------------- n bounds ----------------
def h_hi(T):
    a = phi_pt(T)[1]; ai = (a, a); a2 = sqp(ai)
    return add(scal(2, ai), (lambda z: (-z[1], -z[0]))(div(mul(cI, a2), add(ONE, scal(2 * r_ + mu_, a2)))))[1][0]
def T_of(y):
    lo, hi = 1.4, 12.0
    for _ in range(70):
        m = (lo + hi) / 2
        if h_hi(m) >= y: lo = m
        else: hi = m
    return hi                        # certified: h_hi(hi) < y
def sq_up(x): return up(math.sqrt(up(x)))
def E_of(f, rho0, gam):
    R = 1 + F(11, 40); k = math.floor(R / rho0); tgt = R - k * rho0; lo, hi = F(0), F(1)
    for _ in range(50):
        m = (lo + hi) / 2
        if ev(f, m * m) >= tgt: lo = m
        else: hi = m
    B = fup((k + 1) - lo); xd = 2.0
    while phi_pt(xd + 2 ** -14)[0][0] >= 0.275: xd += 2 ** -14
    assert phi_pt(xd)[0][0] >= 0.275
    return up(B - dn(xd * dn(math.sqrt(dn(fdn(F(11, 40) / gam)))))), B, xd
def theorems():
    out = {}; G = GAM_ALL; rho0 = F(93, 200)
    okb, f = barrier_ok((F(93, 200), F(-38, 625), F(11, 500), F(-3, 500)), G); out['barrier_all'] = okb
    E, B, xd = E_of(f, rho0, G); out.update(E_all=E, B_all=B, xdelta=xd)
    best = (0, 0)
    for n in range(9, 3000):
        y = fdn(rho0 - F(1, n)); T = T_of(y); bnd = up(up(T * sq_up(fup((rho0 - F(1, n)) / G))) + up(E * sq_up(fup(F(1, n)))))
        best = max(best, (bnd, n))
    out['max_Dn_9_2999'] = best; worst = 0; na = 3000
    while na < 10 ** 13:
        nb = int(na * 1.2); T = T_of(fdn(rho0 - F(1, na)))
        worst = max(worst, up(up(T * sq_up(fup((rho0 - F(1, nb)) / G))) + up(E * sq_up(fup(F(1, na)))))); na = nb
    worst = max(worst, up(up(T_of(fdn(rho0 - F(1, na))) * sq_up(fup(rho0 / G))) + up(E * sq_up(fup(F(1, na))))))
    out['max_tail'] = worst
    TG = fdn(TGT_Q); out['THM1'] = bool(okb and best[0] < TG and worst < TG and 8 < TGT_Q ** 2)
    Ga = F(124147, 500000); ra = F(71, 200)
    oka, fa = barrier_ok((F(71, 200), F(-61, 2000), F(37, 5000), F(-1, 625)), Ga); Ea, Ba, _ = E_of(fa, ra, Ga)
    lim = up(T_of(fdn(ra)) * sq_up(fup(ra / Ga))); worst = 0; na = 401
    while na < 10 ** 13:
        nb = int(na * 1.1); worst = max(worst, up(T_of(fdn(ra - F(1, na))) * sq_up(fup((ra - F(1, nb)) / Ga)))); na = nb
    worst = max(worst, up(T_of(fdn(ra - F(1, na))) * sq_up(fup(ra / Ga))))
    out.update(barrier_asym=oka, E_asym=Ea, limsup=lim, slope_n_ge_401=worst)
    out['THM2'] = bool(oka and lim < fdn(F(27936, 10000)) and worst < fdn(F(2794, 1000)) and Ea < fdn(F(111, 100)) and F(1423, 500) * 20 <= F(2794, 1000) * 20 + F(111, 100))
    return out
def selftest():
    ok = tot = 0
    for t in (1.5, 3.25, 7.75):
        l, h = exp_cert(t); tot += 1; ok += l < h and abs(float(l) / math.exp(-t * t / 2) - 1) < 1e-12
    a = (np.array([1.0]), np.array([2.0])); b = (np.array([-3.0]), np.array([0.5])); m = mul(a, b); tot += 1; ok += m[0][0] <= -6 and m[1][0] >= 1
    tot += 1; ok += sturm_roots([F(-1, 4), F(0), F(1)], F(0), F(1)) == 1 and positive01([F(1), F(-1), F(1)])
    tot += 1; ok += not barrier_ok((F(93, 200), F(-38, 625), F(11, 500), F(-3, 500)), F(140497, 500000) * F(21, 20))[0]
    import random                     # compare float formulas with finite differences of phi_+ and H
    def ph(x): w = 91 / 80 * x * math.exp(-x * x / 2); return w / (1 - sum(float(d) * w ** e for d, e in DK))
    for x in (1.6, 2.5, 4.0):
        e = 1e-4; P = plus_cells(np.array([x]), np.array([x])); f0 = ph(x); d1 = (ph(x + e) - ph(x - e)) / (2 * e) / f0
        d2 = (ph(x + e) - 2 * f0 + ph(x - e)) / e ** 2 / f0; tot += 1
        ok += abs(P['p1'][0][0] - d1) < 1e-6 and abs(P['p2'][0][0] - d2) < 1e-4 and abs(P['eps'][0][0] - ((-x * d1 - 2) - (1 - f0) * d2)) < 1e-4
    def Hf(a, b): return a + b - 0.74 * a * b / (1 + 0.16 * (a * a + b * b) + 0.75 * a * b)
    for _ in range(10):
        x, y = random.uniform(.05, 3), random.uniform(.05, 3); e = 1e-4; h = Hp((np.array([x]),) * 2, (np.array([y]),) * 2)
        fbb = (Hf(x, y + e) - 2 * Hf(x, y) + Hf(x, y - e)) / e ** 2; fb = (Hf(x, y + e) - Hf(x, y - e)) / (2 * e)
        E2 = 2 * (x * (Hf(x + e, y) - Hf(x - e, y)) / (2 * e) + y * fb - Hf(x, y)) / (x * y); tot += 1
        ok += abs(h['Hb'][0][0] - fb) < 1e-6 and abs(h['Hbb_ba'][0][0] - fbb * y / x) < 1e-3 * (1 + y / x) and abs(h['E2ab'][0][0] - E2) < 1e-4
    # red: corrupt c to 1.98 -> some pair must fail
    global cI, c_
    c0, cI0 = c_, cI; c_ = F(99, 50); cI = K(c_)
    e = [2.0, 2.0625, 3.0, 3.0625]; P = plus_cells(np.array([2.0, 2.0]), np.array([2.0625, 2.0625])); M = plus_cells(np.array([2.0, 3.0]), np.array([2.0625, 3.0625]))
    bad = not bool(check_pairs(P, M)[0].all()); c_, cI = c0, cI0; tot += 1; ok += bad
    print('SELFTEST %d/%d' % (ok, tot)); return ok == tot
if __name__ == '__main__':
    t0 = time.time()
    if '--selftest' in sys.argv: sys.exit(0 if selftest() else 1)
    print('x0 in [%r, %r]' % (X0L, X0H), 'c1', C1[0][0], C1[1][0], 'c2', C2[0][0], C2[1][0])
    side = dict(c1_gt_2=C1[0][0] > 2, psi_minus_disc_neg=up(sqa(sub(scal(2, C2), C1))[1][0] - dn(12 * C3[0] * dn(C1[0][0] - 2))) < 0,
                phi_minus_decr=C1[0][0] > 0 and up(4 * sqa(C2)[1][0] - dn(12 * C3[0] * C1[0][0])) < 0,
                D_pos_wmax=Dpack((np.array([0.0]), np.array([fup(F(91, 80) * F(0.6065307)) * 1.0])))[0][0][0] > 0)
    assert 0.6065307 > math.exp(-0.5)
    print('SIDE', side); assert all(side.values())
    if '--theorems-only' in sys.argv: th = theorems(); print('THEOREMS', th); print('RESULT B', 'PASS' if th['THM1'] else 'FAIL', '(theorems only)'); sys.exit(0)
    step = 2.0 ** -6; Tt = 16.0
    edges = [X0L] + [k * step for k in range(int(math.floor(X0L / step)) + 1, int(Tt / step) + 1)]
    # 1D: psihat > 0 and P >= 0 on [x0, Tt] (refine to 2^-14) and on the tail
    t1 = np.array(edges[:-1]); t2 = np.array(edges[1:]); bad1 = 0; n1 = 0
    for lev in range(9):
        P = plus_cells(t1, t2); ok = (P['psi'][0] > 0) & (P['P'][0] >= 0); n1 += len(t1)
        t1, t2 = t1[~ok], t2[~ok]
        if len(t1) == 0: break
        m = (t1 + t2) / 2; t1, t2 = np.concatenate([t1, m]), np.concatenate([m, t2])
    TB = tail_box(Tt); oned = dict(cells=n1, unresolved=len(t1), tail_psis2=TB['psis2'][0][0], tail_Ps4=TB['Ps4'][0][0])
    print('1D', oned)
    st = cover_ff(edges); print('FF', st)
    okft, nft = check_ft(edges, Tt); print('FT %d/%d' % (okft, nft))
    oktt, kk = check_tt(Tt); print('TT', oktt, kk)
    okf, nf, okt, nt = region_I(1.1, 2.0 ** -7, edges, Tt); print('REGION I finite %d/%d tail %d/%d' % (okf, nf, okt, nt))
    assert minus_cells(np.array([1.1]), np.array([1.1]))['a'][0][0] >= 2.5
    th = theorems(); print('THEOREMS', th)
    allok = (oned['unresolved'] == 0 and oned['tail_psis2'] > 0 and oned['tail_Ps4'] >= 0 and st['unresolved'] == 0 and okft == nft
             and oktt and okf == nf and okt == nt and th['THM1'])
    print('RESULT B', 'PASS' if allok else 'FAIL', 'THM2', 'PASS' if th['THM2'] else 'FAIL', '%.0f s' % (time.time() - t0))
