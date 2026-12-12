# prog_a.py - 50a (teorth/optimizationproblems PR #667): rigorous re-derivation of the edgewise bound
# R_lb(s) >= alpha on s in [-1, 1/3] (Lemma 4.1 of Eriksson's paper), written from the paper's statements only.
# Method (ours, not the paper's): the three correlation functions F(s) = E[V(g1).V(g2)] (g2 = s g1 + sqrt(1-s^2) g3,
# V 0-homogeneous) are expanded in SPHERICAL HARMONICS of degree l: F(s) = sum_l w_l K_l(s), w_l = squared norm of the
# degree-l part of V on S^2 (Legendre / associated-Legendre projections, exact rational series in eta^2 = 1-kappa^2
# with a Cauchy-Schwarz tail), K_l(s) = sum_p b_{l,p} s^(l+2p) with the closed form
# b_{l,p} = G((l+d)/2)^2 (l/2)_p^2 / (p! G(d/2) G(p+l+d/2)) (solid harmonic x Laguerre chaos; sum_p b = 1 by Gauss).
# All arithmetic: exact Fractions rounded outward to 2^-256; pi by Machin brackets; exp by Taylor with remainder;
# sqrt by integer square roots. Then an adaptive rational tiling of Regions I, II, III with monotone endpoint rules.
# usage: python3 -I prog_a.py MODE [ALPHA_NUM ALPHA_DEN] [--nocusp] [--json out.json]   MODE in {general, iso, trifree, selftest}
import sys, json
from fractions import Fraction as Fr
from math import comb, factorial, isqrt
P = 256; SC = 1 << P
def rd(q): return Fr((q.numerator * SC) // q.denominator, SC)
def ru(q): return Fr(-((-q.numerator * SC) // q.denominator), SC)
class I:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        if hi is None: hi = lo
        s.lo, s.hi = rd(Fr(lo)), ru(Fr(hi))
    def __add__(s, o): o = o if isinstance(o, I) else I(o); return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o): return s + (-(o if isinstance(o, I) else I(o)))
    def __rsub__(s, o): return I(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o); p = (s.lo*o.lo, s.lo*o.hi, s.hi*o.lo, s.hi*o.hi); return I(min(p), max(p))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o); assert o.lo > 0 or o.hi < 0; return s * I(1/o.hi, 1/o.lo) if o.lo > 0 else s * I(1/o.hi, 1/o.lo)
    def sq(s):
        a, b = abs(s.lo), abs(s.hi); m = 0 if s.lo <= 0 <= s.hi else min(a, b) ** 2; return I(m, max(a, b) ** 2)
    def __repr__(s): return '[%.17g, %.17g]' % (float(s.lo), float(s.hi))
def atan_inv(m, N=140):  # atan(1/m) bracket, alternating series
    S = Fr(0)
    for n in range(N): S += Fr((-1) ** n, (2 * n + 1) * m ** (2 * n + 1))
    e = Fr(1, (2 * N + 1) * m ** (2 * N + 1)); return S - e, S + e
a5, b5 = atan_inv(5); a239, b239 = atan_inv(239)
PI = I(16 * a5 - 4 * b239, 16 * b5 - 4 * a239)
def sqrt_I(x):
    assert x.lo >= 0
    def sl(q): return Fr(isqrt((q.numerator * SC * SC) // q.denominator), SC)
    lo = sl(x.lo); hi = sl(x.hi) + Fr(1, SC)
    assert lo * lo <= x.lo and hi * hi >= x.hi; return I(lo, hi)
def expneg_pt(y, N=48):  # e^{-y}, 0 <= y <= 1, rational y
    S = Fr(0); t = Fr(1)
    for n in range(N): S += t; t = t * (-y) / (n + 1)
    e = abs(t); return S - e, S + e
def expneg(x):  # x interval with 0 <= lo
    lo, _ = expneg_pt(x.hi); _, hi = expneg_pt(x.lo); return I(lo, hi)
# ---------- spherical-harmonic weights ----------
def legendre(L):
    Pl = [[Fr(1)], [Fr(0), Fr(1)]]
    for l in range(1, L):
        a = [Fr(0)] + [(2 * l + 1) * c for c in Pl[l]]; b = Pl[l - 1] + [Fr(0), Fr(0)]
        Pl.append([(a[j] - l * b[j]) / (l + 1) for j in range(l + 2)])
    return Pl
def mono_poly(n): return Fr(2, n + 1) if n % 2 == 0 else Fr(0)
def mono_sq(n):  # int_{-1}^1 t^n sqrt(1-t^2) dt / pi
    if n % 2: return Fr(0)
    k = n // 2; return Fr(factorial(2 * k), 2 * 4 ** k * factorial(k) * factorial(k + 1))
def weights(kind, kappa, L, R):
    """w_l (interval) for l <= L of V = u_hat^(kappa) (kind 'u', odd l) or e_theta(u_hat^(kappa)) (kind 'th', even l)."""
    eta2 = 1 - kappa * kappa; cr = [Fr(comb(2 * r, r), 4 ** r) * eta2 ** r for r in range(R)]
    delta = Fr(3, 2) * eta2 ** R / (1 - eta2)
    Pl = legendre(L); out = {}
    for l in range(L + 1):
        if (kind == 'u') != (l % 2 == 1): continue
        p = Pl[l]; dp = [j * p[j] for j in range(1, len(p))] or [Fr(0)]
        Q = [Fr(0)] * (len(dp) + 2)
        for j, c in enumerate(dp): Q[j] += c; Q[j + 2] -= c
        if kind == 'u':
            A0 = kappa * sum(cr[r] * sum(p[j] * mono_poly(2 * r + 1 + j) for j in range(len(p))) for r in range(R))
            A1 = -sum(cr[r] * sum(Q[j] * mono_poly(2 * r + j) for j in range(len(Q))) for r in range(R)); pie = 0
        else:
            A0 = -sum(cr[r] * sum(p[j] * mono_sq(2 * r + j) for j in range(len(p))) for r in range(R))
            A1 = -kappa * sum(cr[r] * sum(dp[j] * mono_sq(2 * r + 1 + j) for j in range(len(dp))) for r in range(R)); pie = 1
        N0 = Fr(2, 2 * l + 1); w = I(0)
        for A, N in ((A0, N0), (A1, Fr(2 * l * (l + 1), 2 * l + 1) if l else None)):
            if N is None: continue
            mag2 = I(A * A / N) * (PI.sq() if pie else I(1))
            a = sqrt_I(mag2) + I(-delta, delta); w = w + a.sq()
        out[l] = w * Fr(1, 2)
    return out
def G2(n):  # Gamma(n/2) = rational * sqrt(pi)^s
    if n % 2 == 0: return Fr(factorial(n // 2 - 1)), 0
    k = (n - 1) // 2; return Fr(factorial(2 * k), 4 ** k * factorial(k)), 1
def poch(a, p):
    r = Fr(1)
    for i in range(p): r *= a + i
    return r
def bcoef(d, l, p):  # b_{l,p} as interval
    g1, s1 = G2(l + d); g2, s2 = G2(d); g3, s3 = G2(2 * p + 2 * l + d)
    q = g1 * g1 * poch(Fr(l, 2), p) ** 2 / (factorial(p) * g2 * g3); e2 = 2 * s1 - s2 - s3  # power of sqrt(pi), even
    assert e2 % 2 == 0; e = e2 // 2; v = I(q)
    for _ in range(abs(e)): v = v * PI if e > 0 else v / PI
    return v
def series(kind, kappa, K, R):
    if kind == 'phi': w, d = {1: I(1)}, 2
    else: w, d = weights(kind, kappa, K, R), 3
    c = [I(0)] * (K + 1)
    for l, wl in w.items():
        for p in range((K - l) // 2 + 1): c[l + 2 * p] = c[l + 2 * p] + wl * bcoef(d, l, p)
    return c, w
class F:  # F(x) = sum c_k x^k, x in [0,1], c_k >= 0, sum c_k = 1
    def __init__(s, c):
        s.c = c; s.K = len(c) - 1; m = I(0)
        for ck in c: m = m + ck
        s.tail = Fr(1) - m.lo  # upper bound on the omitted mass
    def lo(s, x):
        v = I(0)
        for ck in reversed(s.c): v = v * x + I(max(ck.lo, 0))
        return v.lo
    def hi(s, x):
        v = I(0)
        for ck in reversed(s.c): v = v * x + I(ck.hi)
        return (v + I(s.tail) * I(x ** (s.K + 1))).hi
PARAMS = {'general': (Fr(4, 5), Fr(28, 53) ** 2, Fr(45, 53) ** 2, Fr(2 * 28 * 45, 53 ** 2), Fr(79, 1000), Fr(15539, 25000), False),
          'iso': (Fr(1), Fr(60, 109) ** 2, Fr(91, 109) ** 2, Fr(2 * 60 * 91, 109 ** 2), Fr(2, 25), Fr(497, 800), False),
          'trifree': (Fr(7, 10), Fr(1, 2), Fr(1, 2), Fr(1), Fr(31, 500), Fr(7821, 12500), True)}
def build(kappa, K=48, R=110):
    c0, w0 = series('u', kappa, K, R); ct, wt = series('th', kappa, K, R); cp, _ = series('phi', kappa, K, R)
    return F(c0), F(ct), F(cp), (c0, ct, cp, w0, wt)
def E_neg(xL, xR, f0, ft, fp, s2, c2, S2, lam, trifree, cusp=True):  # lower bound of 2E on x=-s in [xL,xR], 0<=xL
    zL = max(Fr(0), (3 * xL - 1) / 2); Uhi = lam * (1 - zL)
    e2U = expneg(I(2 * Uhi)); eU = expneg(I(Uhi))
    v = I(1) + e2U * I(f0.lo(xL))
    if not trifree:
        yl = I(-s2) * I(ft.hi(xR)) + I(c2) * I(fp.lo(xL))
        if yl.lo < 0: v = v + I(yl.lo) * (I(1) - e2U)
    if zL > 0 and cusp:
        sq = sqrt_I(I(1) - expneg(I(2 * lam * zL)))
        v = v + sq * eU * I(S2) * I(ft.lo(xL) + fp.lo(xL))
    return v
def E_pos(sL, sR, f0, ft, fp, s2, c2, lam, trifree):
    v = I(1) - I(f0.hi(sR))
    if not trifree: v = v - (I(1) - expneg(I(2 * lam))) * (I(s2) * I(ft.hi(sR)) + I(c2) * I(fp.hi(sR)))
    return v
def tile(mode, alpha, fs, cusp=True, depth=26):
    kappa, s2, c2, S2, lam, _, tf = PARAMS[mode]; f0, ft, fp = fs; cnt = {'I': 0, 'II': 0, 'III': 0}; worst = [None, None]
    def okI(a, b):
        e = E_neg(a, b, f0, ft, fp, s2, c2, S2, lam, tf, cusp); r = e.lo / (1 + 3 * b)
        if r >= alpha and (worst[0] is None or r < worst[0]): worst[0], worst[1] = r, (a, b)
        return r >= alpha
    def okIII(a, b):
        e = E_pos(a, b, f0, ft, fp, s2, c2, lam, tf); return e.lo >= alpha * (1 - 3 * a)
    for reg, a0, b0, n0, ok in (('I', Fr(1, 3), Fr(1), 64, okI), ('II', Fr(0), Fr(1, 3), 8, okI), ('III', Fr(0), Fr(1, 3), 4, okIII)):
        stack = [(a0 + (b0 - a0) * i / n0, a0 + (b0 - a0) * (i + 1) / n0, 0) for i in range(n0)][::-1]
        while stack:
            a, b, dpt = stack.pop()
            if ok(a, b): cnt[reg] += 1; continue
            if dpt >= depth: return False, cnt, (reg, float(a), float(b)), worst
            m = (a + b) / 2; stack += [(m, b, dpt + 1), (a, m, dpt + 1)]
    return True, cnt, None, worst
def curve(mode, fs, xs):  # point lower-bound curve R_lb(s) at s = -x (x>=0) and s>0
    kappa, s2, c2, S2, lam, _, tf = PARAMS[mode]; f0, ft, fp = fs; out = []
    for s in xs:
        if s <= 0: x = -s; e = E_neg(x, x, f0, ft, fp, s2, c2, S2, lam, tf); out.append(float(e.lo) / float(1 + 3 * x))
        else: e = E_pos(s, s, f0, ft, fp, s2, c2, lam, tf); out.append(float(e.lo) / float(1 - 3 * s))
    return out
def main():
    a = sys.argv[1:]; js = None
    if '--json' in a: i = a.index('--json'); js = a[i + 1]; del a[i:i + 2]
    cusp = '--nocusp' not in a; a = [t for t in a if t != '--nocusp']; mode = a[0]
    if mode == 'selftest':
        ok = 0; tot = 0
        def chk(name, cond):
            nonlocal ok, tot; tot += 1; ok += bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
        c0, w0 = series('u', Fr(1), 9, 4); ct, wt = series('th', Fr(1), 8, 4); cp, _ = series('phi', Fr(1), 9, 4)
        c1 = I(Fr(8, 3)) / PI; chk('kappa=1: w_1(u) = 1, w_3..9 = 0', w0[1].lo <= 1 <= w0[1].hi and all(w0[l].hi < Fr(1, 10 ** 60) for l in (3, 5, 7, 9)))
        chk('kappa=1: c_1(u) = 8/(3 pi)', c0[1].lo <= c1.hi and c1.lo <= c0[1].hi and c0[1].hi - c0[1].lo < Fr(1, 10 ** 60))
        t = PI.sq() / 16; chk('kappa=1: c_0(theta) = pi^2/16', ct[0].lo <= t.hi and t.lo <= ct[0].hi)
        chk('c_1(phi) = pi/4', cp[1].lo <= (PI / 4).hi and (PI / 4).lo <= cp[1].hi)
        s = 0.0
        for p in range(4000): s += float(bcoef(3, 2, p).lo) if p < 60 else 0.0
        chk('sum_p b_{2,p} increases toward 1 (60 terms: %.6f)' % s, 0.9 < s < 1)
        for kap in (Fr(4, 5), Fr(7, 10)):
            for kind in ('u', 'th'):
                w = weights(kind, kap, 48, 110); m = I(0)
                for v in w.values(): m = m + v
                chk('Parseval %s kappa=%s: sum_{l<=48} w_l = %.10f <= 1' % (kind, kap, float(m.lo)), m.hi <= 1 + Fr(1, 10 ** 25) and m.lo > Fr(99, 100))
        PIf = 3.14159265358979323846
        chk('pi bracket width < 1e-70', PI.hi - PI.lo < Fr(1, 10 ** 70) and abs(float(PI.lo) - PIf) < 1e-15)
        lo, hi = expneg_pt(Fr(1, 10)); chk('exp(-1/10) bracket (true 0.904837418035959573164...)', Fr(904837418035959573, 10 ** 18) < lo <= hi < Fr(904837418035959574, 10 ** 18))
        print('SELFTEST %d/%d' % (ok, tot)); return
    kappa, s2, c2, S2, lam, alpha0, tf = PARAMS[mode]
    alpha = Fr(int(a[1]), int(a[2])) if len(a) >= 3 else alpha0
    f0, ft, fp, (c0, ct, cp, w0, wt) = build(kappa)
    print('mode=%s kappa=%s sin^2psi=%s lambda=%s alpha=%s (%.8f) cusp=%s K=48 R=110' % (mode, kappa, s2, lam, alpha, float(alpha), cusp))
    print('c_odd(u)  : ' + ' '.join('%.8f' % float(c0[k].lo) for k in (1, 3, 5, 7, 9, 11)) + '  sum_{k<=26} %.8f' % float(sum(c0[k].lo for k in range(27))))
    print('c_even(th): ' + ' '.join('%.8f' % float(ct[k].lo) for k in (0, 2, 4, 6, 8, 10)) + '  sum_{k<=26} %.8f' % float(sum(ct[k].lo for k in range(27))))
    print('c_odd(phi): ' + ' '.join('%.8f' % float(cp[k].lo) for k in (1, 3, 5, 7, 9, 11)))
    print('omitted mass bounds (K=48): u %.3e th %.3e phi %.3e' % (float(f0.tail), float(ft.tail), float(fp.tail)))
    xs = [-1 + i * 1.33 / 2660 for i in range(2661)] + [-0.69 + i * 0.04 / 400 for i in range(401)]
    cv = curve(mode, (f0, ft, fp), [Fr(x).limit_denominator(10 ** 9) for x in xs])
    i = min(range(len(cv)), key=lambda j: cv[j]); print('point curve min R_lb = %.8f at s = %.4f (grid 1/2000 on [-1,0.33] + 1e-4 on [-0.69,-0.65])' % (cv[i], xs[i]))
    ok, cnt, bad, worst = tile(mode, alpha, (f0, ft, fp), cusp)
    print('tiles I/II/III = %d/%d/%d; smallest certified ratio on a tile = %.8f on x in [%.6f, %.6f]' % (cnt['I'], cnt['II'], cnt['III'], float(worst[0] or 0), float((worst[1] or (0, 0))[0]), float((worst[1] or (0, 0))[1])))
    if js:
        pts = [-0.9, -0.8, -0.7, -0.6701, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0.1, 0.2, 0.3]; rec = {}
        for s in pts:
            x = Fr(s).limit_denominator(10 ** 6); xa = abs(x)
            rec[str(s)] = {'F0': [float(f0.lo(xa)), float(f0.hi(xa))], 'Fth': [float(ft.lo(xa)), float(ft.hi(xa))], 'Gphi': [float(fp.lo(xa)), float(fp.hi(xa))]}
        json.dump({'mode': mode, 'points': rec, 'curve_min': cv[i], 'curve_argmin': xs[i]}, open(js, 'w'), indent=1)
    print(('RESULT PASS: R_lb(s) >= %s on all of [-1, 1/3] (Lemma 4.1(i) covers [1/3, 1])' % alpha) if ok else ('RESULT FAIL: bound %s not certified; first failing tile %s' % (alpha, bad,)))
if __name__ == '__main__': main()
