"""prog_a (Quantavane replay of teorth/optimizationproblems PR #668, problem 10c, C_10c <= 1423/500).
Independent program A: exact rationals (fractions.Fraction) with outward rounding to ~100 significant bits,
own exp enclosure (halving + Taylor + remainder + squaring), adaptive quadtree cover of the 2D coupled inequality,
Bernstein-basis positivity for the barriers.  Usage: python3 -I prog_a.py [--selftest] [--workers K]
Formulas derived by us (see RESULT.md); no code from the authors' repository is imported or copied."""
import sys, math, time
from fractions import Fraction as F
from math import comb
PB = 100
def rdn(q):
    n, d = q.numerator, q.denominator
    if n == 0: return F(0)
    sh = PB - (abs(n).bit_length() - d.bit_length())
    if sh >= 0: return F((n << sh) // d, 1 << sh)
    return F((n // (d << -sh)) << -sh)
def rup(q): return -rdn(-q)
class I:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        s.lo = F(lo); s.hi = F(lo) if hi is None else F(hi)
        assert s.lo <= s.hi, (s.lo, s.hi)
    @staticmethod
    def c(q): q = F(q); return I(q, q)
    def __add__(s, o):
        o = o if isinstance(o, I) else I.c(o); return I(rdn(s.lo + o.lo), rup(s.hi + o.hi))
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o):
        o = o if isinstance(o, I) else I.c(o); return I(rdn(s.lo - o.hi), rup(s.hi - o.lo))
    def __rsub__(s, o): return I.c(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, I) else I.c(o)
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I(rdn(min(p)), rup(max(p)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, I) else I.c(o)
        if not (o.lo > 0 or o.hi < 0): raise ZeroDivisionError('interval contains 0')
        return s * I(rdn(1 / o.hi), rup(1 / o.lo))
    def __rtruediv__(s, o): return I.c(o) / s
    def sq(s):
        if s.lo >= 0: return I(rdn(s.lo * s.lo), rup(s.hi * s.hi))
        if s.hi <= 0: return I(rdn(s.hi * s.hi), rup(s.lo * s.lo))
        return I(0, rup(max(s.lo * s.lo, s.hi * s.hi)))
    def pw(s, k):  # s >= 0 assumed
        assert s.lo >= 0
        return I(rdn(s.lo ** k), rup(s.hi ** k))
# ---------------- constants (from the PR / paper, exact) ----------------
A = F(91, 80); EXPS = (1, 2, 4, 9, 16); DK = (F(12, 25), F(9, 50), F(133, 500), F(63, 50), F(7753, 500))
c, r, mu, C3 = F(37, 50), F(4, 25), F(3, 4), F(50)
DELTA = F(11, 40); TARGET = F(1423, 500)
RHO_ALL = (F(93, 200), F(-38, 625), F(11, 500), F(-3, 500)); G_ALL = F(140497, 500000)
RHO_ASY = (F(71, 200), F(-61, 2000), F(37, 5000), F(-1, 625)); G_ASY = F(124147, 500000)
import os
RED = os.environ.get('QV_RED', '')     # red controls: each must make the run FAIL
if RED == 'target': TARGET = F(1422, 500)                  # 2.844 < certified peak: must be refused
if RED == 'gamma': G_ALL = G_ALL * F(101, 100)             # barrier budget 1% too large
if RED == 'c3': C3 = F(1)                                  # gluing cubic too weak: psi_- has a real root
if RED == 'd1': DK = (F(13, 25),) + DK[1:]                 # 1 - 2 d1 < 0: the 1D residual turns negative at large x
# ---------------- exp enclosure ----------------
def exp_pos_bounds(y):
    """rigorous (lo, hi) for e^y, y >= 0 rational"""
    y = F(y); m = 0
    while y / (1 << m) > F(1, 2): m += 1
    z = y / (1 << m); lo = F(1); hi = F(1); term = F(1)
    for k in range(1, 28):
        term = term * z / k; lo = rdn(lo + term); hi = rup(hi + term)
    hi = rup(hi + 2 * term * z / 28)       # remainder <= z^28/28! * 1/(1-z/29) < 2 * z^28/28!
    for _ in range(m): lo = rdn(lo * lo); hi = rup(hi * hi)
    return lo, hi
def w_point(t):
    lo, hi = exp_pos_bounds(F(t) * F(t) / 2)
    return I(rdn(A * F(t) / hi), rup(A * F(t) / lo))
def Dfun(w):
    D = I.c(1); D1 = I.c(0); D2 = I.c(0); N1 = I.c(1)
    for d, e in zip(DK, EXPS):
        D = D - d * w.pw(e); D1 = D1 - (d * e) * w.pw(e - 1); N1 = N1 + (d * (e - 1)) * w.pw(e)
        if e >= 2: D2 = D2 - (d * e * (e - 1)) * w.pw(e - 2)
    return D, D1, D2, N1
def phi_plus_point(t):
    w = w_point(t); D, _, _, _ = Dfun(w); return w / D
# ---------------- x0, gluing ----------------
def find_x0():
    lo, hi = F(13, 10), F(15, 10)
    for _ in range(85):
        m = (lo + hi) / 2; v = phi_plus_point(m)
        if v.lo > 1: lo = m
        elif v.hi < 1: hi = m
        else: break
    assert phi_plus_point(lo).lo > 1 and phi_plus_point(hi).hi < 1
    return I(lo, hi)
X0 = find_x0()
def Kfun(w, D, D1, N1, N2):
    DwN2 = (D - w) * N2
    return D * N1 - DwN2, -3 * D * N1 - 2 * D.sq() * D1 + 2 * DwN2, -DwN2
def plus_cell(t1, t2):
    """t in [t1,t2], x0 <= t (true branch phi_+), t1 >= 1"""
    t1, t2 = F(t1), F(t2)
    w = I(w_point(t2).lo, w_point(t1).hi)
    D, D1, D2, N1 = Dfun(w); N2 = w * D * (-D2) + 2 * (-D1) * N1
    x = I(t1, t2); x2 = x.sq(); q = N1 / D; u = (x2 - 1).sq()
    p1 = -(q * (x2 - 1) / x); p2 = q * (x2 - 3) + N2 * w / D.sq() * u / x2
    psi = q * (x2 - 1) - 2
    K4, K2, K0 = Kfun(w, D, D1, N1, N2)
    P = K4 * x2.sq() + K2 * x2 + K0     # = x^2 D (N1 (x^2-3) - 2 D D') - (D-w) N2 (x^2-1)^2, expanded in x^2
    eps = w * P / (D.pw(3) * x2) if D.lo > 0 else None
    if eps is not None: eps = I(max(eps.lo, F(0)), max(eps.hi, F(0)))   # true eps >= 0 on [x0,inf): certified by the 1D stage (oned), which runs first
    return dict(a=w / D, p1=p1, p2=p2, psi=psi, eps=eps, P=P, w=w)
def tail_cell(s1, s2):
    """t = 1/s, s in [s1,s2] subset [0, 1/8]"""
    s1, s2 = F(s1), F(s2)
    wl = F(0) if s1 == 0 else w_point(1 / s1).lo
    w = I(wl, w_point(1 / s2).hi)
    D, D1, D2, N1 = Dfun(w); N2 = w * D * (-D2) + 2 * (-D1) * N1
    s = I(s1, s2); s2_ = s.sq(); q = N1 / D; u = (1 - s2_).sq()
    return dict(a=w / D, p1s=-(q * (1 - s2_)), p2s2=q * (1 - 3 * s2_) + N2 * w / D.sq() * u,
                psis2=q * (1 - s2_) - 2 * s2_, Ps4=Kfun(w, D, D1, N1, N2)[0] + Kfun(w, D, D1, N1, N2)[1] * s2_ + Kfun(w, D, D1, N1, N2)[2] * s2_.sq(),
                s=s, s2=s2_, w=w)
_px0 = plus_cell(X0.lo, X0.hi)
C1 = _px0['p1'] * (-1) * X0 * I(1)     # c1 = -x0 phi'(x0), phi(x0)=1 so phi' = p1
C2 = X0.sq() * _px0['p2'] / 2 - C1     # c2 = x0^2 phi''(x0)/2 - c1
def minus_cell(t1, t2):
    """t in [t1,t2] with t <= x0 (branch phi_-), tau = x0/t - 1 >= 0"""
    tl = max(F(0), X0.lo / F(t2) - 1); th = rup(X0.hi / F(t1) - 1)
    tau = I(tl, th)
    a = 1 + C1 * tau + C2 * tau.sq() + C3 * tau.pw(3)
    psi = (C1 - 2) + (2 * C2 - C1) * tau + 3 * C3 * tau.sq() + C3 * tau.pw(3)
    return dict(a=a, psi=psi)
# ---------------- H algebra ----------------
def Hpack(a, b):
    Q = 1 + r * (a.sq() + b.sq()) + mu * a * b; Qa = 2 * r * a + mu * b; Qb = 2 * r * b + mu * a
    Na = 1 - r * a.sq() + r * b.sq(); Nb = 1 + r * a.sq() - r * b.sq(); Q2 = Q.sq(); Q3 = Q2 * Q
    return dict(Q=Q, H=a + b - c * a * b / Q, Ha=1 - c * b * Na / Q2, Hb=1 - c * a * Nb / Q2,
                Haa_ab=2 * c * a * (r * a * Q + Na * Qa) / Q3, Hbb_ba=2 * c * b * (r * b * Q + Nb * Qb) / Q3,
                Hab=-c * ((1 - r * a.sq() + 3 * r * b.sq()) * Q - 2 * b * Na * Qb) / Q3,
                E2ab=-2 * c * (1 - r * (a.sq() + b.sq()) - mu * a * b) / Q2,
                QmcaQ=(Q - c * a) / Q, QmcbQ=(Q - c * b) / Q)
def pos_over(x, b):   # lower bound of x/b for b in (0, b.hi], needs x.lo >= 0
    return None if x.lo < 0 else x.lo / b.hi
# ---------------- cell checks: return 'ok', 'ok_H' or 'fail' ----------------
def check_ff(cp, cm):
    p, m = plus_cell(*cp), plus_cell(*cm); a, b = p['a'], m['a']; h = Hpack(a, b)
    Psi = h['Ha'] * p['psi'] / b + h['Hb'] * m['psi'] / a + h['E2ab']
    if Psi.lo <= 0: return 'fail'
    if h['H'].lo >= 1: return 'ok_H'
    if p['eps'] is None or m['eps'] is None: return 'fail'
    R = (h['Ha'] * p['eps'] / b + h['Hb'] * m['eps'] / a + h['Ha'] * p['p2'] * h['QmcaQ'] + h['Hb'] * m['p2'] * h['QmcbQ']
         + h['E2ab'] - (1 - h['H']) * (h['Haa_ab'] * p['p1'].sq() + h['Hbb_ba'] * m['p1'].sq() - 2 * h['Hab'] * p['p1'] * m['p1']))
    return 'ok' if R.lo > 0 else 'fail'
def check_ft(cp, sm):
    p, m = plus_cell(*cp), tail_cell(*sm); a, b = p['a'], m['a']; h = Hpack(a, b)
    if m['psis2'].lo < 0 or m['Ps4'].lo < 0 or p['eps'] is None or p['eps'].lo < 0: return 'fail'
    t = pos_over(h['Ha'] * p['psi'], b)
    if t is None or t + h['E2ab'].lo <= 0: return 'fail'
    if h['H'].lo >= 1: return 'ok_H'
    one_H = 1 - h['H']; s = m['s']
    R = ((h['Ha'] * p['p2'] * h['QmcaQ'] + h['E2ab'] - one_H * h['Haa_ab'] * p['p1'].sq()) * m['s2']
         + h['Hb'] * m['p2s2'] * h['QmcbQ'] - one_H * h['Hbb_ba'] * m['p1s'].sq() + 2 * one_H * h['Hab'] * p['p1'] * m['p1s'] * s)
    return 'ok' if R.lo > 0 else 'fail'
def check_tt(sp, sm):
    p, m = tail_cell(*sp), tail_cell(*sm); a, b = p['a'], m['a']; h = Hpack(a, b)
    if min(p['psis2'].lo, m['psis2'].lo, p['Ps4'].lo, m['Ps4'].lo) < 0: return 'fail'
    Tmin = 1 / max(F(sp[1]), F(sm[1]))
    if h['Ha'].lo * p['psis2'].lo * Tmin * Tmin / b.hi + h['E2ab'].lo <= 0: return 'fail'
    one_H = 1 - h['H']
    A2 = h['Ha'] * p['p2s2'] * h['QmcaQ'] - one_H * h['Haa_ab'] * p['p1s'].sq()
    B2 = h['Hb'] * m['p2s2'] * h['QmcbQ'] - one_H * h['Hbb_ba'] * m['p1s'].sq()
    Cx = 2 * one_H * h['Hab'] * p['p1s'] * m['p1s']; cl = min(Cx.lo, F(0))
    k1, k2 = A2.lo + cl / 2, B2.lo + cl / 2
    return 'ok' if (k1 > 0 and k2 > 0 and (k1 + k2) * Tmin * Tmin + h['E2ab'].lo > 0) else 'fail'
def check_I(cp, cm, tail):   # t+ in minus branch, t- >= x0
    p = minus_cell(*cp); m = tail_cell(*cm) if tail else plus_cell(*cm); a, b = p['a'], m['a']; h = Hpack(a, b)
    if tail:
        if m['psis2'].lo < 0: return 'fail'
        t = pos_over(h['Ha'] * p['psi'], b)
        return 'ok_I' if (t is not None and t + (a * h['E2ab']).lo > 0) else 'fail'
    Psib = h['Ha'] * p['psi'] / b + h['Hb'] * m['psi'] + a * h['E2ab']
    return 'ok_I' if Psib.lo > 0 else 'fail'
# ---------------- adaptive driver ----------------
def halves(cell):
    lo, hi = F(cell[0]), F(cell[1]); mid = (lo + hi) / 2; return (lo, mid), (mid, hi)
def solve(job):
    kind, c1_, c2_ = job; stack = [(kind, c1_, c2_, 0)]; cnt = {}; worst = 0
    while stack:
        k, u, v, dep = stack.pop()
        if k == 'ff': res = check_ff(u, v)
        elif k == 'ft': res = check_ft(u, v)
        elif k == 'tt': res = check_tt(u, v)
        elif k == 'If': res = check_I(u, v, False)
        else: res = check_I(u, v, True)
        if res != 'fail':
            cnt[res] = cnt.get(res, 0) + 1; worst = max(worst, dep); continue
        if dep > 40: return dict(fail=(k, str(u), str(v)), cnt=cnt)
        cnt['split'] = cnt.get('split', 0) + 1
        if k == 'ff' and u == v:
            x, y = halves(u); stack += [(k, x, x, dep + 1), (k, x, y, dep + 1), (k, y, y, dep + 1)]; continue
        if k == 'tt' and u == v:
            x, y = halves(u); stack += [(k, x, x, dep + 1), (k, x, y, dep + 1), (k, y, y, dep + 1)]; continue
        wu = F(u[1]) - F(u[0]); wv = F(v[1]) - F(v[0])
        if k in ('ft', 'It'): wv = wv * 64   # s-width vs t-width
        if wu >= wv: x, y = halves(u); stack += [(k, x, v, dep + 1), (k, y, v, dep + 1)]
        else: x, y = halves(v); stack += [(k, u, x, dep + 1), (k, u, y, dep + 1)]
    return dict(fail=None, cnt=cnt, depth=worst)
# ---------------- 1D checks ----------------
def oned(T=8):
    out = {}; stack = [(X0.lo, F(T))]; n = 0; mins = [None, None]
    while stack:
        t1, t2 = stack.pop(); p = plus_cell(t1, t2); n += 1
        if p['psi'].lo > 0 and p['P'].lo > 0:
            mins[0] = p['psi'].lo if mins[0] is None else min(mins[0], p['psi'].lo)
            mins[1] = p['P'].lo if mins[1] is None else min(mins[1], p['P'].lo); continue
        assert t2 - t1 > F(1, 10**12), ('1D fail', t1, t2)
        m = (t1 + t2) / 2; stack += [(t1, m), (m, t2)]
    tl = tail_cell(0, F(1, T)); assert tl['psis2'].lo > 0 and tl['Ps4'].lo > 0
    out.update(cells_1d=n, min_psihat_lb=float(mins[0]), min_P_lb=float(mins[1]),
               tail_psis2_lb=float(tl['psis2'].lo), tail_Ps4_lb=float(tl['Ps4'].lo))
    return out
# ---------------- barriers: Bernstein positivity ----------------
def padd(p, q):
    n = max(len(p), len(q)); return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]
def pmul(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): out[i + j] += x * y
    return out
def pder(p): return [i * p[i] for i in range(1, len(p))]
def pev(p, x): return sum(cf * F(x) ** i for i, cf in enumerate(p))
def bern_pos(p, lo=F(0), hi=F(1), depth=0):
    """True iff certified p > 0 on [lo,hi] (Bernstein coefficients after affine map)"""
    # q(z) = p(lo + (hi-lo) z)
    n = len(p) - 1; q = [F(0)] * (n + 1); L = hi - lo
    for i, cf in enumerate(p):           # expand cf*(lo+L z)^i
        for k in range(i + 1): q[k] += cf * comb(i, k) * lo ** (i - k) * L ** k
    b = [sum(F(comb(j, i), comb(n, i)) * q[i] for i in range(j + 1)) for j in range(n + 1)]
    if min(b) > 0: return True
    if depth > 30 or max(b) <= 0 and False: return False
    if pev(p, lo) <= 0 or pev(p, hi) <= 0: return False
    m = (lo + hi) / 2; return bern_pos(p, lo, m, depth + 1) and bern_pos(p, m, hi, depth + 1)
def barrier(bk, gam):
    g = list(bk); f = pmul([F(1), F(-1)], g)                # f(y) = (1-y) g(y), rho(u) = f(u^2)
    f1, f2 = pder(f), pder(pder(f))
    neg_rho2 = [-x for x in padd([2 * v for v in f1], pmul([F(0), F(4)], f2))]   # -(2f' + 4y f'')
    F3 = padd(pmul(padd([F(1)], [-x for x in f]), neg_rho2), [-2 * gam])
    ok = bern_pos(g) and bern_pos(neg_rho2) and bern_pos(F3)
    return ok, f
def rho_inv_lb(f, val):   # largest-ish u with rho(u) >= val; rho decreasing on [0,1]
    lo, hi = F(0), F(1)
    for _ in range(60):
        mid = (lo + hi) / 2
        if pev(f, mid * mid) >= val: lo = mid
        else: hi = mid
    assert pev(f, lo * lo) >= val; return lo
def sqrt_up(q):
    q = F(q); K = 80; v = q * 4 ** K; n = math.isqrt(math.ceil(v)) + 1; return F(n, 2 ** K)
def sqrt_dn(q):
    q = F(q); K = 80; v = q * 4 ** K; n = math.isqrt(math.floor(v)); return F(n, 2 ** K)
def h_up(T):   # upper bound of H(phi(T),phi(T)), T >= x0 (monotone increasing in phi)
    a = phi_plus_point(T).hi; ai = I.c(a); return (2 * ai - c * ai.sq() / (1 + (2 * r + mu) * ai.sq())).hi
def hf(Tf):    # float guide only
    w = float(A) * Tf * math.exp(-Tf * Tf / 2); D = 1 - sum(float(d) * w ** e for d, e in zip(DK, EXPS)); a = w / D
    return 2 * a - float(c) * a * a / (1 + float(2 * r + mu) * a * a)
def T_for(y):
    lo, hi = 1.4, 12.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if hf(mid) > float(y): lo = mid
        else: hi = mid
    T = F(math.ceil(hi * 10**9) + 2, 10**9)
    while h_up(T) >= y: T += F(1, 10**7)
    return T
def Eerr(f, rho0, gam):
    R = 1 + DELTA; k = math.floor(R / rho0); u = rho_inv_lb(f, R - k * rho0); B = (k + 1) - u
    xd = F(2155, 1000)
    while phi_plus_point(xd + F(1, 10**5)).lo >= DELTA: xd += F(1, 10**5)
    assert phi_plus_point(xd).lo >= DELTA
    return B - xd * sqrt_dn(DELTA / gam), B, xd
def theorems():
    out = {}
    okA, fA = barrier(RHO_ALL, G_ALL); okS, fS = barrier(RHO_ASY, G_ASY); out['barrier_all'] = okA; out['barrier_asym'] = okS
    rho0 = RHO_ALL[0]; E, B, xd = Eerr(fA, rho0, G_ALL); out.update(E_all_ub=float(E), B_all_ub=float(B), xdelta_lb=float(xd))
    assert E > 0
    best = (F(0), 0); N1 = 1500
    for n in range(9, N1):
        y = rho0 - F(1, n); T = T_for(y)
        Dn = T * sqrt_up(y / G_ALL) + E * sqrt_up(F(1, n))
        if Dn > best[0]: best = (Dn, n)
    out['max_Dn_9_to_%d' % (N1 - 1)] = (float(best[0]), best[1])
    na = N1; worst = F(0); blocks = 0
    while na < 10**12:
        nb = (na * 5) // 4; T = T_for(rho0 - F(1, na))
        b = T * sqrt_up((rho0 - F(1, nb)) / G_ALL) + E * sqrt_up(F(1, na)); worst = max(worst, b); na = nb; blocks += 1
    T = T_for(rho0 - F(1, na)); b = T * sqrt_up(rho0 / G_ALL) + E * sqrt_up(F(1, na)); worst = max(worst, b)
    out['tail_blocks'] = blocks + 1; out['max_tail_bound'] = float(worst)
    out['THM1_all_n_le_1423/500'] = bool(okA and best[0] < TARGET and worst < TARGET and 8 < TARGET ** 2)
    # Theorem 2 (asymptotic + global linear)
    r0 = RHO_ASY[0]; Ea, Ba, _ = Eerr(fS, r0, G_ASY); out.update(E_asym_ub=float(Ea), B_asym_ub=float(Ba))
    T0 = T_for(r0); lim = T0 * sqrt_up(r0 / G_ASY); out['limsup_ub'] = float(lim)
    na = 401; worst = F(0)
    while na < 10**12:
        nb = (na * 9) // 8; T = T_for(r0 - F(1, na)); worst = max(worst, T * sqrt_up((r0 - F(1, nb)) / G_ASY)); na = nb
    worst = max(worst, T_for(r0 - F(1, na)) * sqrt_up(r0 / G_ASY))
    out['linear_slope_ub_n_ge_401'] = float(worst)
    out['THM2'] = bool(okS and lim < F(27936, 10000) and worst < F(2794, 1000) and Ea < F(111, 100) and TARGET * 20 <= F(2794, 1000) * 20 + F(111, 100))
    return out
def selftest():
    import random; ok = 0; tot = 0
    # exp enclosure vs math.exp
    for y in (0, F(1, 3), 2, F(181, 7), 40):
        lo, hi = exp_pos_bounds(y); tot += 1; ok += (lo <= hi and abs(float(lo) / math.exp(float(y)) - 1) < 1e-12)
    # interval derivatives of H vs finite differences of H (float)
    def Hf(a, b): return a + b - 0.74 * a * b / (1 + 0.16 * (a * a + b * b) + 0.75 * a * b)
    for _ in range(20):
        a, b = random.uniform(0.01, 3), random.uniform(0.01, 3); e = 1e-4
        h = Hpack(I.c(F(a)), I.c(F(b)))
        fa = (Hf(a + e, b) - Hf(a - e, b)) / (2 * e); faa = (Hf(a + e, b) - 2 * Hf(a, b) + Hf(a - e, b)) / e ** 2
        fab = (Hf(a + e, b + e) - Hf(a + e, b - e) - Hf(a - e, b + e) + Hf(a - e, b - e)) / (4 * e * e)
        tot += 1; ok += abs(float(h['Ha'].lo) - fa) < 1e-6 and abs(float(h['Haa_ab'].lo) - faa * a / b) < 1e-3 * (1 + a / b) and abs(float(h['Hab'].lo) - fab) < 1e-3
    # phi_plus ratios vs finite differences
    def ph(x):
        w = 91 / 80 * x * math.exp(-x * x / 2); return w / (1 - sum(float(d) * w ** k for d, k in zip(DK, EXPS)))
    for x in (1.5, 2.0, 3.3, 5.0):
        e = 1e-4; p = plus_cell(F(x), F(x)); f0 = ph(x)
        d1 = (ph(x + e) - ph(x - e)) / (2 * e) / f0; d2 = (ph(x + e) - 2 * f0 + ph(x - e)) / e ** 2 / f0
        eps = (-x * d1 - 2) - (1 - f0) * d2
        tot += 1; ok += abs(float(p['p1'].lo) - d1) < 1e-6 and abs(float(p['p2'].lo) - d2) < 1e-4 and abs(float(p['eps'].lo) - eps) < 1e-4 * (1 + abs(eps))
    # gluing: phi_- C^2 at x0 (c1,c2 vs finite differences of phi_+)
    x0 = float(X0.lo); e = 1e-5
    tot += 1; ok += abs(float(C1.lo) + x0 * (ph(x0 + e) - ph(x0 - e)) / (2 * e)) < 1e-6
    # reds: a deliberately wrong parameter must be refused
    tot += 1; ok += not barrier(RHO_ALL, G_ALL * F(105, 100))[0]       # gamma 5% too big -> barrier fails
    tot += 1; ok += not bern_pos([F(1), F(-2), F(1)])                 # (1-y)^2 has a root -> not positive
    global c
    c0 = c; c = F(99, 50)                                             # coupling c=1.98: 4r-c^2<0, 2D check must fail somewhere
    bad = any(check_ff((F(2), F(2) + F(1, 64)), (F(t), F(t) + F(1, 64))) == 'fail' for t in (2, 3, 4))
    c = c0; tot += 1; ok += bad
    print('SELFTEST %d/%d' % (ok, tot)); return ok == tot
if __name__ == '__main__':
    t0 = time.time()
    if '--selftest' in sys.argv: sys.exit(0 if selftest() else 1)
    K = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 6
    print('x0 in', float(X0.lo), float(X0.hi), 'width', float(X0.hi - X0.lo)); print('c1', float(C1.lo), float(C1.hi), 'c2', float(C2.lo), float(C2.hi))
    # analytic side conditions
    disc = (2 * C2 - C1).sq() - 12 * (C1 - 2) * C3; dphi = 4 * C2.sq() - 12 * C1 * C3
    wmax = rup(A * exp_pos_bounds(F(1, 2))[1] ** -1 * 1) if False else I(0, rup(A / exp_pos_bounds(F(1, 2))[0]))
    Dm = Dfun(I.c(wmax.hi))[0]
    side = dict(c1_gt_2=C1.lo > 2, psi_minus_disc_neg=disc.hi < 0, phi_minus_decr=(C1.lo > 0 and dphi.hi < 0), c3_pos=C3 > 0,
                D_pos_at_wmax=Dm.lo > 0, disc_H=(4 * r - c * c) > 0, c_over_2sqrt_r=(c * 5 / 4 < 1))
    tL = F(1, 2)
    while minus_cell(tL + F(1, 100), tL + F(1, 100))['a'].lo >= F(5, 2): tL += F(1, 100)
    side['tL'] = float(tL); side['phi(tL)>=5/2'] = minus_cell(tL, tL)['a'].lo >= F(5, 2)
    print('SIDE', side); assert all(v for k, v in side.items() if k != 'tL')
    print('1D', oned(), flush=True)
    if '--theorems-only' in sys.argv: th = theorems(); print('THEOREMS', th); print('RESULT A', 'PASS' if th['THM1_all_n_le_1423/500'] else 'FAIL', '(theorems only)'); sys.exit(0)
    T = 8; G = 64; edges = [X0.lo + (F(T) - X0.lo) * i / G for i in range(G + 1)]
    cells = [(edges[i], edges[i + 1]) for i in range(G)]
    jobs = [('ff', cells[i], cells[j]) for i in range(G) for j in range(i, G)]
    jobs += [('ft', cp, (F(0), F(1, T))) for cp in cells] + [('tt', (F(0), F(1, T)), (F(0), F(1, T)))]
    IE = [tL + (X0.hi - tL) * i / 8 for i in range(9)]; Ic = [(IE[i], IE[i + 1]) for i in range(8)]
    jobs += [('If', u, v) for u in Ic for v in cells] + [('It', u, (F(0), F(1, T))) for u in Ic]
    from multiprocessing import Pool
    tot = {}; fails = []
    with Pool(K) as pool:
        for res in pool.imap_unordered(solve, jobs, chunksize=4):
            for k, v in res['cnt'].items(): tot[k] = tot.get(k, 0) + v
            if res['fail']: fails.append(res['fail'])
    print('2D cells', tot, 'fails', len(fails), fails[:3])
    th = theorems(); print('THEOREMS', th)
    allok = not fails and th['THM1_all_n_le_1423/500']
    print('RESULT A', 'PASS' if allok else 'FAIL', 'THM2', 'PASS' if th['THM2'] else 'FAIL', '%.0f s' % (time.time() - t0))
