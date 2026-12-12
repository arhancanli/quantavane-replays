r"""PROGRAM B2 (D4 step 56, 12 Dec 2026) for the BHH neighbour-split gap term (GAP_SPLIT.md, Lemma split-levels, S = {1}, atom e = 0).
Written separately from gapsplit_a.c (C) and gapsplit_b.py (arb transliteration of A). Same lemma; own derivation and code:
 * arithmetic: numpy float64 interval pairs (lo, hi); every + - * / sqrt rounded outward by np.nextafter (IEEE ops are correctly
   rounded); libm results (exp, acos, sin, cos, atan2) widened by a relative 1e-14 plus an absolute 1e-16 (assumption: libm error
   far below 45 ulp); Poisson-count DP on nonnegative numbers with a relative error budget (1 +- 1e-13 per step, <= 160 roundings).
 * areas: lens of two disks by the CLOSED FORM r1^2 acos x1 + r2^2 acos x2 - sqrt(K)/2 in intervals (A: boundary-arc formula with an
   a-priori error); triple intersections by the boundary-arc (Green) formula with interval endpoints, arc sets built by translating
   the second arc by 2 pi n, n = -1, 0, 1, and an uncertain piece unioned with 0. Self-test: triple with a huge third disk = lens.
 * geometry of the 3-point term: u-cells = uniform polar sectors; u-hat at radius m, angle centre; disk radius
   Tu = tau_m - 2 m sin(dphi/4) (exact chord; A uses (m+hu) dphi/2); membership of u in D_p by the EXACT min distance from the
   sector to p-hat (A: enclosing disks); p certainly in the true d3(u)-disk by the exact max distance at rho = m, phi = f2.
 * P0 (DOWN, p-hat at the p-bin bottom), Nlow (DOWN, u-hat at the bin top), PC (UP), Nup (UP), tail (paper's Prop gapcells bound).
usage: gapsplit_b2.py cells.txt first last hp hs0 hn h3 hs hu nphi gw1 gw2 rhobar_x16 red [det]
   all h* given as k meaning 2^-k; red 0 none; 1 = cell bound b' (d2 upper edge) raised by 1/64 in P0 only (planted error);
   2 = Tu without the chord slack (planted error).  Output: BCELL lines with the certified per-cell gain, RESULT line."""
import sys, math, time
import numpy as np
from fractions import Fraction
KAP, CC, MARG = 0.54, -0.08, 1e-12
NI, PI_ = -np.inf, np.inf
def dn(x): return np.nextafter(x, NI)
def up(x): return np.nextafter(x, PI_)
TR = 1e-14
def tlo(v): return dn(v - np.abs(v) * TR - 1e-16)
def thi(v): return up(v + np.abs(v) * TR + 1e-16)
PIL = np.float64(3.141592653589793); PIH = up(PIL)   # the double pi is below pi
def C(x): x = np.asarray(x, dtype=np.float64); return (x, x)
def add(a, b): return (dn(a[0] + b[0]), up(a[1] + b[1]))
def sub(a, b): return (dn(a[0] - b[1]), up(a[1] - b[0]))
def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (np.minimum(np.minimum(dn(p[0]), dn(p[1])), np.minimum(dn(p[2]), dn(p[3]))),
            np.maximum(np.maximum(up(p[0]), up(p[1])), np.maximum(up(p[2]), up(p[3]))))
def mulp(a, b): return (np.maximum(dn(a[0] * b[0]), 0.0), up(a[1] * b[1]))       # both nonnegative
def sq(a): m = mul(a, a); return (np.maximum(m[0], 0.0), m[1])
def divpos(a, b):   # b > 0
    lo = np.where(a[0] >= 0, a[0] / b[1], a[0] / b[0]); hi = np.where(a[1] >= 0, a[1] / b[0], a[1] / b[1]); return (dn(lo), up(hi))
def isqrt(a): return (dn(np.sqrt(np.maximum(a[0], 0.0))), up(np.sqrt(np.maximum(a[1], 0.0))))
def iacos(x):
    lo, hi = np.clip(x[0], -1, 1), np.clip(x[1], -1, 1)
    return (np.maximum(tlo(np.arccos(hi)), 0.0), np.minimum(thi(np.arccos(lo)), PIH))
def isincos(t):
    m = 0.5 * (t[0] + t[1]); r = up(np.maximum(up(t[1] - m), up(m - t[0])))
    s, c = np.sin(m), np.cos(m); es, ec = up(r + np.abs(s) * TR + 1e-16), up(r + np.abs(c) * TR + 1e-16)
    return ((np.maximum(dn(s - es), -1.0), np.minimum(up(s + es), 1.0)), (np.maximum(dn(c - ec), -1.0), np.minimum(up(c + ec), 1.0)))
def iatan2(dy, dx):
    mx, my = 0.5 * (dx[0] + dx[1]), 0.5 * (dy[0] + dy[1])
    rx = up(np.maximum(up(dx[1] - mx), up(mx - dx[0]))); ry = up(np.maximum(up(dy[1] - my), up(my - dy[0])))
    rad = up(np.hypot(rx, ry) * (1 + 1e-15)); w = dn(np.hypot(mx, my) * (1 - 1e-15))
    err = np.where(w > 2 * rad, up(1.6 * rad / np.where(w > 0, w, 1.0)), 4.0)
    a = np.arctan2(my, mx); return (dn(a - err - np.abs(a) * TR - 1e-16), up(a + err + np.abs(a) * TR + 1e-16))
def dist(c1, c2):
    dx, dy = sub(C(c2[0]), C(c1[0])), sub(C(c2[1]), C(c1[1])); return isqrt(add(sq(dx), sq(dy))), dx, dy
def lens(d, r1, r2):
    """closed form area of B(c1,r1) n B(c2,r2), d = |c1-c2| interval > 0, r1, r2 exact float arrays."""
    ok = (r1 > 0) & (r2 > 0); r1s, r2s = np.where(ok, r1, 1.0), np.where(ok, r2, 1.0)
    R1, R2 = C(r1s), C(r2s); R1q, R2q, d2 = sq(R1), sq(R2), sq(d)
    x1 = divpos(sub(add(d2, R1q), R2q), mulp(C(2.0), mulp(d, R1))); x2 = divpos(sub(add(d2, R2q), R1q), mulp(C(2.0), mulp(d, R2)))
    b1, b2 = iacos(x1), iacos(x2); s = add(R1, R2); df = sub(R1, R2)
    K = mul(mul(sub(s, d), add(d, df)), mul(sub(d, df), add(d, s))); sk = isqrt((np.maximum(K[0], 0.0), np.maximum(K[1], 0.0)))
    v = sub(add(mulp(R1q, b1), mulp(R2q, b2)), (sk[0] * 0.5, sk[1] * 0.5))
    cap = up(PIH * up(np.minimum(r1s, r2s) ** 2))
    lo = np.where(ok, np.clip(v[0], 0.0, None), 0.0); hi = np.where(ok, np.minimum(np.maximum(v[1], 0.0), cap), 0.0)
    return (np.minimum(lo, hi), hi)
TWO_PI = (2 * PIL, 2 * PIH)
def triple(cs, rs):
    """Green (boundary arc) area of the intersection of three disks; cs = 3 centres (float arrays), rs = 3 radii (float arrays)."""
    E = np.broadcast(rs[0], rs[1], rs[2]).shape; ok = (rs[0] > 0) & (rs[1] > 0) & (rs[2] > 0)
    rr = [np.where(ok, r, 1.0) for r in rs]; tot = (np.zeros(E), np.zeros(E)); AB = {}
    for i in range(3):
        for j in range(3):
            if i == j: continue
            d, dx, dy = dist(cs[i], cs[j]); Ri = C(rr[i])
            x = divpos(sub(add(sq(d), sq(Ri)), sq(C(rr[j]))), mulp(C(2.0), mulp(d, Ri)))
            AB[i, j] = (iatan2(dy, dx), iacos(x))
    for i in range(3):
        j, k = [q for q in range(3) if q != i]; (aj, bj), (ak, bk) = AB[i, j], AB[i, k]
        w = np.round((0.5 * (ak[0] + ak[1]) - 0.5 * (aj[0] + aj[1])) / (2 * math.pi))
        base = sub(ak, mul(C(w), TWO_PI)); sj, tj = sub(aj, bj), add(aj, bj)
        R = C(rr[i]); Rq = sq(R); Rx, Ry = mul(R, C(cs[i][0] + 0.0 * rr[i])), mul(R, C(cs[i][1] + 0.0 * rr[i]))
        for n in (-1.0, 0.0, 1.0):
            sh = add(base, mul(C(n), TWO_PI)); sk, tk = sub(sh, bk), add(sh, bk)
            s = (np.maximum(sj[0], sk[0]), np.maximum(sj[1], sk[1])); t = (np.minimum(tj[0], tk[0]), np.minimum(tj[1], tk[1]))
            (st, ct), (ss, cs_) = isincos(t), isincos(s)
            v = add(mul(Rq, sub(t, s)), sub(mul(Rx, sub(st, ss)), mul(Ry, sub(ct, cs_)))); v = (v[0] * 0.5, v[1] * 0.5)
            empty, full = t[1] <= s[0], t[0] >= s[1]
            lo = np.where(empty, 0.0, np.where(full, v[0], np.minimum(v[0], 0.0)))
            hi = np.where(empty, 0.0, np.where(full, v[1], np.maximum(v[1], 0.0)))
            tot = add(tot, (lo, hi))
    return (np.where(ok, np.maximum(tot[0], 0.0), 0.0), np.where(ok, np.maximum(tot[1], 0.0), 0.0))
def disk(T): T = np.maximum(T, 0.0); return mulp(C(PIL) if False else (PIL, PIH), sq(C(T)))
def clamp0(a): return (np.maximum(a[0], 0.0), np.maximum(a[1], 0.0))
def conv(st, A, ino, inp, inu):
    if A[1].max() <= 0: return st
    e = (np.maximum(tlo(np.exp(-A[1])), 0.0), np.minimum(thi(np.exp(-A[0])), 1.0))
    p1 = mulp(e, A); p2 = mulp(p1, A); p2 = (p2[0] * 0.5, p2[1] * 0.5); p3 = mulp(p2, A); p3 = (dn(p3[0] / 3), up(p3[1] / 3))
    s = add(add(e, p1), add(p2, p3)); q4 = (np.maximum(dn(1 - s[1]), 0.0), np.minimum(up(1 - s[0]), 1.0))
    ps = (e, p1, p2, p3, q4); new = {}
    for (a, b, c), (lo, hi) in st.items():
        for n in range(5):
            c2 = c + n if inu else c
            if c2 > 2: continue
            key = (min(a + n, 3) if ino else a, min(b + n, 3) if inp else b, c2)
            if key in new: new[key][0] = new[key][0] + lo * ps[n][0]; new[key][1] = new[key][1] + hi * ps[n][1]
            else: new[key] = [lo * ps[n][0], hi * ps[n][1]]
    return {k: (v[0] * (1 - 1e-13), v[1] * (1 + 1e-13) + 1e-300) for k, v in new.items()}
def prob(Rs, los, his, Dp=None, Lp=None, Du=None, Hu=None):
    """P(lo_k <= #Phi n B(o,R_k) [+ det. points already subtracted] <= hi_k for all k; #Phi n Dp >= Lp; #Phi n Du <= Hu); rows sorted
    per element by R.  Dp, Du = (cx, cy, T) float arrays."""
    E, K = Rs.shape; idx = np.argsort(Rs, axis=1, kind='stable')
    Rs, los, his = [np.take_along_axis(x, idx, axis=1) for x in (Rs, los, his)]
    st = {(0, 0, 0): (np.ones(E), np.ones(E))}; Z = (np.zeros(E), np.zeros(E)); pD = pF = pG = pH = Z; o = (np.zeros(E), np.zeros(E))
    if Dp is not None and Du is not None: dpu = dist((Dp[0], Dp[1]), (Du[0], Du[1]))[0]
    if Dp is not None: dop = dist(o, (Dp[0], Dp[1]))[0]
    if Du is not None: dou = dist(o, (Du[0], Du[1]))[0]
    for k in range(K + 1):
        inner = k < K
        if inner:
            R = Rs[:, k]; D = disk(R)
            F = lens(dop, R, Dp[2]) if Dp is not None else Z
            G = lens(dou, R, Du[2]) if Du is not None else Z
            H = triple([o, (Dp[0], Dp[1]), (Du[0], Du[1])], [R, Dp[2], Du[2]]) if (Dp is not None and Du is not None) else Z
        else:
            F = disk(Dp[2]) if Dp is not None else Z; G = disk(Du[2]) if Du is not None else Z
            H = lens(dpu, Dp[2], Du[2]) if (Dp is not None and Du is not None) else Z
        dF, dG, dH = sub(F, pF), sub(G, pG), sub(H, pH)
        if inner: st = conv(st, clamp0(add(sub(sub(sub(D, pD), dF), dG), dH)), 1, 0, 0); pD = D
        if Dp is not None: st = conv(st, clamp0(sub(dF, dH)), inner, 1, 0)
        if Du is not None: st = conv(st, clamp0(sub(dG, dH)), inner, 0, 1)
        if Dp is not None and Du is not None: st = conv(st, clamp0(dH), inner, 1, 1)
        pF, pG, pH = F, G, H
        if inner:
            lo_k, hi_k = los[:, k], his[:, k]; nst = {}
            for (a, b, c), (vl, vh) in st.items():
                m = ((a >= lo_k) & (a <= hi_k)).astype(np.float64)
                if m.max() > 0: nst[(a, b, c)] = (vl * m, vh * m)
            st = nst
    tl, th = np.zeros(E), np.zeros(E)
    for (a, b, c), (vl, vh) in st.items():
        m = np.ones(E, dtype=bool)
        if Lp is not None: m &= (b >= Lp)
        if Hu is not None: m &= (c <= Hu)
        tl += vl * m; th += vh * m
    return tl * (1 - 1e-13), np.minimum(th * (1 + 1e-13) + 1e-300, 1.0)
def rows(cell, first, pts, sg0, sg1, upw, E):
    """cell constraint rows; first = 'd1' or ('empty', r0 array); pts = list of (rl, rh) arrays of deterministic points."""
    a, a1, b, b1, s, s1 = cell; L = []
    if first == 'd1': base = [(a, None, 0), (a1, 1, None)]
    else: L.append((np.broadcast_to(first[1], E).astype(np.float64), np.zeros(E, int), np.zeros(E, int))); base = []
    base += [(b, None, 1), (b1, 2, None), (sg0, None, 2), (sg1, 3, None)]
    for (R, lo, hi) in base:
        R = np.broadcast_to(np.asarray(R, dtype=np.float64), (E,)); inn = np.zeros(E, int); unk = np.zeros(E, int)
        for (rl, rh) in pts:
            i_ = (rh <= R); o_ = (rl >= R); inn += i_; unk += ~(i_ | o_)
        if hi is not None: L.append((R, np.full(E, -9), hi - inn - (0 if upw else unk)))
        else: L.append((R, lo - inn - (unk if upw else 0), np.full(E, 99)))
    return (np.stack([x[0] for x in L], 1), np.stack([x[1] for x in L], 1), np.stack([x[2] for x in L], 1))
def fsum_up(x): return float(up(np.float64(math.fsum(x.tolist())) * (1 + 1e-15)))
def fsum_dn(x): return float(dn(np.float64(math.fsum(x.tolist())) * (1 - 1e-15)))
def levels():
    L = [0.0]
    while L[-1] < 0.03125: L.append(L[-1] + 2.0 ** -10)
    while L[-1] < 0.125: L.append(L[-1] + 2.0 ** -9)
    while len(L) < 200: L.append(L[-1] + 2.0 ** -8)
    return L
def selftest():
    rng = np.random.default_rng(5); E = 2000
    c1 = (rng.uniform(-1, 1, E), rng.uniform(-1, 1, E)); r1 = rng.uniform(0.1, 1.5, E); c2 = (rng.uniform(-1, 1, E), rng.uniform(-1, 1, E)); r2 = rng.uniform(0.1, 1.5, E)
    L = lens(dist(c1, c2)[0], r1, r2); T = triple([c1, c2, (np.zeros(E), np.zeros(E))], [r1, r2, np.full(E, 50.0)])
    gap = max(np.max(L[0] - T[1]), np.max(T[0] - L[1])); wid = max(np.max(L[1] - L[0]), np.max(T[1] - T[0]))
    print("SELFTEST lens(closed form) vs triple(Green, huge third disk): max separation %.2e (<=0 means overlap) max width %.2e -> %s" % (gap, wid, "OK" if gap <= 0 and wid < 1e-9 else "BAD"), flush=True)
    return gap <= 0
def main():
    av = sys.argv; cells = [tuple(map(int, l.split()[:3])) for l in open(av[1]) if l.strip()][int(av[2]):int(av[3])]
    hp, hs0, hn, h3, hs, hu = [2.0 ** -int(x) for x in av[4:10]]; nphi = int(av[10]); gw1, gw2 = 2.0 ** -int(av[11]), 2.0 ** -int(av[12])
    RHOBAR = int(av[13]) / 16.0; red = int(av[14]); det = open(av[15], 'w') if len(av) > 15 else None
    if not selftest(): print("RESULT gapsplit_b2 ABORT selftest"); return
    LEV = levels(); total = Fraction(0); t00 = time.time()
    for (i1, i2, i3) in cells:
        t0 = time.time(); a, b, s = i1 / 16, i2 / 16, i3 / 16; cell = (a, a + 1 / 16, b, b + 1 / 16, s, s + 1 / 16); a1, b1, s1 = cell[1], cell[3], cell[5]
        cellP0 = (a, a1, b, b1 + (1 / 64 if red == 1 else 0), s, s1)
        Rr, lo_, hi_ = rows(cell, 'd1', [], s, s1, True, 1); PCup = float(prob(Rr, lo_, hi_)[1][0])
        nl, nsg = int(round((a1 - a) / hp)), int(round((s1 - s) / hs0))
        lgrid = a + hp * np.repeat(np.arange(nl), nsg); sgrid = s + hs0 * np.tile(np.arange(nsg), nl); E0 = lgrid.size
        R0, lo0, hi0 = rows(cellP0, ('empty', lgrid + hp), [(lgrid, lgrid + hp)], sgrid, sgrid + hs0, False, E0)
        wP0 = PIL * ((lgrid + hp) ** 2 - lgrid ** 2) * (1 - 1e-15)
        mN = np.arange(a, RHOBAR - 1e-15, hn); nN = int(round((s1 - s) / hn))
        lN = np.repeat(mN, nN); sN = s + hn * np.tile(np.arange(nN), mN.size); EN = lN.size
        RN, loN, hiN = rows(cell, 'd1', [(lN, lN + hn)], sN, sN + hn, False, EN); wN = PIL * ((lN + hn) ** 2 - lN ** 2) * (1 - 1e-15)
        NUP = {}; gain = Fraction(0); npairs = 0
        for j in range(1, len(LEV)):
            xi, dxi = LEV[j], LEV[j] - LEV[j - 1]
            T = (lgrid - CC - xi) / KAP - (sgrid + hs0) - MARG; ok = T > 0; Tq = np.where(ok, T, 0.0)
            oin = (lgrid <= T - MARG).astype(int)
            pv = prob(R0, lo0, hi0, Dp=(lgrid, np.zeros(E0), Tq), Lp=3 - oin)[0]
            P0lo = fsum_dn(np.where(ok, wP0 * pv[0] if False else wP0 * pv, 0.0) * (1 - 1e-15))
            if P0lo <= 0: continue
            gw = gw1 if xi <= 0.125 + 1e-15 else gw2; glo = math.floor((xi - 1e-15) / gw) * gw; ghi = glo + gw
            if xi <= 0.125 + 1e-15 and ghi > 0.125: ghi = 0.125
            if (glo, ghi) not in NUP: NUP[(glo, ghi)] = nup(cell, glo, ghi, h3, hs, hu, nphi, RHOBAR, red, det)
            Nup = NUP[(glo, ghi)]
            T0 = P0lo - Nup / 2
            if T0 <= 0:
                if det: det.write("%d %d %d xi=%.10f P0lo=%.9e Nup=%.9e T0<=0\n" % (i1, i2, i3, xi, P0lo, Nup))
                continue
            TN = (lN + hn - CC - xi) / KAP - sN + MARG; oinN = (lN + hn <= TN + MARG).astype(int)
            pn = prob(RN, loN, hiN, Du=(lN + hn, np.zeros(EN), TN), Hu=2 - oinN)[0]
            Nlow = fsum_dn(wN * pn * (1 - 1e-15)); U = max(0.0, float(up(np.float64(PCup) - dn(np.float64(Nlow) / 2))))
            gp = Fraction(dxi) * (Fraction(P0lo) - Fraction(Nup) / 2 - Fraction(U)) - Fraction(1, 10 ** 30)
            if det: det.write("%d %d %d xi=%.10f P0lo=%.9e Nup=%.9e PCup=%.9e Nlow=%.9e U=%.3e gain=%.6e\n" % (i1, i2, i3, xi, P0lo, Nup, PCup, Nlow, U, max(float(gp), 0)))
            if gp > 0: gain += gp; npairs += 1
        total += gain
        print("BCELL %d %d %d PCup=%.10e gain_lo=%.17e pairs=%d cum=%.10e sec=%.0f" % (i1, i2, i3, PCup, float(gain) * (1 - 1e-15), npairs, float(total), time.time() - t0), flush=True)
        if det: det.flush()
    print("RESULT gapsplit_b2 cells=%d red=%d certified_gain_lo=%.17e sec=%.0f" % (len(cells), red, float(total) * (1 - 1e-15), time.time() - t00), flush=True)
def nup(cell, glo, ghi, h3, hs, hu, nphi, RHOBAR, red, det):
    a, a1, b, b1, s, s1 = cell; N = 0.0; dphi = math.pi / nphi
    for l in np.arange(a, a1 - 1e-15, h3):
        pr = l + h3; ms, hms = [], []; m = l
        while m < RHOBAR - 1e-15:
            hm = hs if m < s1 - 1e-15 else hu; ms.append(m); hms.append(hm); m += hm
        nsg = int(round((s1 - s) / hs)); ms, hms = np.array(ms), np.array(hms); nm = ms.size
        SG = s + hs * np.repeat(np.arange(nsg), nm * nphi); M = np.tile(np.repeat(ms, nphi), nsg); HM = np.tile(np.repeat(hms, nphi), nsg)
        Q = np.tile(np.arange(nphi), nsg * nm); f1 = Q * dphi; f2 = f1 + dphi; fc = f1 + dphi / 2; E = SG.size
        Tp = (pr - CC - glo) / KAP - SG + MARG; taum = (M - CC - ghi) / KAP - (SG + hs)
        Tu = taum - (0.0 if red == 2 else 1.0) * 2 * M * math.sin(dphi / 4) - MARG
        ux, uy = M * np.cos(fc), M * np.sin(fc)
        c1 = np.cos(f1); rs = np.clip(pr * c1, M, M + HM); dmin = np.sqrt(np.maximum((rs - pr * c1) ** 2 + pr ** 2 * (1 - c1 * c1), 0.0)) - 1e-9
        c2 = np.cos(f2); dmax = np.sqrt(np.maximum(np.maximum(M * M + l * l - 2 * M * l * c2, M * M + pr * pr - 2 * M * pr * c2), 0.0)) + 1e-9
        Lp = 3 - (pr <= Tp + MARG).astype(int) - (dmin <= Tp + MARG).astype(int)
        Hu = 2 - (M <= taum - MARG).astype(int) - (dmax <= taum - MARG).astype(int)
        Rr, lo_, hi_ = rows(cell, ('empty', np.full(E, l)), [(np.full(E, l), np.full(E, pr)), (M, M + HM)], SG, SG + hs, True, E)
        pv = prob(Rr, lo_, hi_, Dp=(np.full(E, pr), np.zeros(E), np.full(E, Tp) if np.ndim(Tp) == 0 else Tp), Lp=Lp,
                  Du=(ux, uy, np.maximum(Tu, 0.0)), Hu=Hu)[1]
        w = PIL * (pr * pr - l * l) * ((M + HM) ** 2 - M * M) * dphi * (1 + 1e-14)
        N += fsum_up(w * pv * (1 + 1e-15))
    g = (RHOBAR - CC - ghi) / KAP - s1; x0 = math.pi * g * g; rat = max(KAP, RHOBAR / g)
    tail = KAP * rat * math.exp(-x0) * (x0 * x0 / 2 + 2 * x0 + 3) * 1.01
    Nup = float(up(np.float64(N + tail) * (1 + 1e-15)))
    if det: det.write("GROUP %.6f %.6f Nup=%.9e tail=%.2e\n" % (glo, ghi, Nup, tail))
    return Nup
if __name__ == '__main__':
    main()
