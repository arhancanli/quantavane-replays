# Program B (own, does not use the PR's checker code): prove |h(x)| <= B for all x >= 0 (h is even), where
#   h(x) = F(x) + sum_k a_k 1{|x| < y_k},  F(x) = int_{-T}^{T} psiEff(t) cos(2 pi x t) dt,
#   psiEff = psiCore - psiTail on |t| < T (PiecewiseDual.lean defs, read as text), plus exact dual feasibility of the data.
# Method: arb ball arithmetic (python-flint, 256 bits). On [0, X0]: cells of width <= 1/32 split at every y_k; exact Taylor
#   polynomial of F at the rational cell centre (closed form: hCore = 2[(1-p0) sin w/w + pM sin(wT)/w + sum_j d_j cos(w t_j)/w^2],
#   d_j = slope jumps; tail = sum_k a_k/pi (Si(2piT(y+x)) + Si(2piT(y-x)))), Lagrange remainder from |F^(L)| <= (2pi)^L mu_L,
#   mu_L <= 2 Cpsi T^(L+1)/(L+1), Cpsi = 3 + sum|a_k| 2 y_k; polynomial bounded by mean-value form + bisection.
#   On [X0, oo): |hCore| <= (2/w)(|1-p0| + |pM| + sum_j min(|dp_j|, 2|s_j|/w)), |Si(u1)-Si(u2)| <= 2/u2 (no step terms: x > y_k).
# Usage: python3 -I progB_taylor.py cert97a.json [red] [X0]     red in {none, lowB, bump_a}
import sys, json, time
from flint import arb, arb_series, arb_mat, fmpq, ctx
ctx.prec = 256; L = 28; ctx.cap = L
c = json.load(open(sys.argv[1])); red = sys.argv[2] if len(sys.argv) > 2 else 'none'
X0 = int(sys.argv[3]) if len(sys.argv) > 3 and red != 'point' else 64
M, K, DT, DP = c['M'], c['K'], c['DT'], c['DP']; tI, pI, yI, aI = c['t'], c['p'], c['y'], list(c['a'])
Bq = fmpq(11750175505, 10**10)
if red == 'lowB': Bq = fmpq(11750175495, 10**10)          # target lowered by 1e-9: must FAIL
if red == 'bump_a': aI[3] += 10**7                         # a_3 changed by 1e-6: must FAIL
if red == 'drop_a': aI[K-1] = 0                            # last tail term dropped: must FAIL
t0 = time.time(); fails = []
# ---- part 1: exact dual feasibility (integers) ----
feas = [tI[0] == DT, all(tI[j] < tI[j+1] for j in range(M)), tI[M] == 24 * DT, all(-3 * DP <= v <= DP for v in pI),
        all(v > 0 for v in yI), sum(abs(v) for v in aI) <= 72 * DP]   # 72 = 3*24 < pi*T; then |psiTail| <= 72/(pi*24) < 1 on |t| >= T
print('FEAS', feas)
if not all(feas): fails.append('feas')
pi = arb.pi(); B = arb(Bq)
t = [arb(fmpq(v, DT)) for v in tI]; p = [arb(fmpq(v, DP)) for v in pI]
y = [fmpq(v, DP) for v in yI]; a = [arb(fmpq(v, DP)) for v in aI]; T = arb(24)
sq = [fmpq(pI[j+1] - pI[j], DP) / fmpq(tI[j+1] - tI[j], DT) for j in range(M)]         # exact slopes
dq = [-sq[0]] + [sq[j-1] - sq[j] for j in range(1, M)] + [sq[M-1]]                       # exact slope jumps
W = arb_mat(L, M + 1)
for j in range(M + 1):
    dj, tj, pw = arb(dq[j]), t[j], arb(1)
    for m in range(L):
        W[m, j] = dj * pw; pw = pw * tj
fact = [arb(1)]
for m in range(1, L + 1): fact.append(fact[-1] * m)
Cpsi = 3 + sum(abs(a[k]) * 2 * arb(y[k]) for k in range(K))
muL = 2 * Cpsi * T ** (L + 1) / (L + 1)
def taylor(cq):
    cc = arb(cq); cv, sv = arb_mat(M + 1, 1), arb_mat(M + 1, 1)
    for j in range(M + 1):
        s_, c_ = (2 * cc * t[j]).sin_cos_pi(); cv[j, 0] = c_; sv[j, 0] = s_
    Wc, Ws = W * cv, W * sv; co = []; tp = arb(1)
    for m in range(L):
        v = [Wc[m, 0], -Ws[m, 0], -Wc[m, 0], Ws[m, 0]][m % 4]
        co.append(tp / fact[m] * v); tp = tp * 2 * pi
    S = arb_series(co); w = arb_series([2 * pi * cc, 2 * pi])
    core = 2 * ((1 - p[0]) * w.sin() / w + p[M] * (w * T).sin() / w + S / (w * w))
    tail = arb_series([0])
    for k in range(K):
        yk = arb(y[k])
        tail = tail + a[k] / pi * (arb_series([2 * pi * T * (yk + cc), 2 * pi * T]).si() + arb_series([2 * pi * T * (yk - cc), -2 * pi * T]).si())
    return (core - tail).coeffs()
if red == 'point':                                         # sanity mode: h at given rational x (cross-check with mpcheck97a.py)
    for xs in sys.argv[3:]:
        xq = fmpq(*map(int, xs.split('/'))); st = sum((a[k] for k in range(K) if y[k] > xq), arb(0))
        print('POINT x', xs, 'h', (taylor(xq)[0] + st).str(16))
    sys.exit(0)
def horner(co, z):
    r = arb(0)
    for v in reversed(co): r = r * z + v
    return r
ncell = nsplit = 0; worst = None; INFL = fmpq(2**200 + 1, 2**200)
def check(co, step, rem, s0, rho, depth):
    global nsplit, worst
    val = horner(co, arb(s0)) + step
    rr = rho * INFL                                           # radius inflated by 2^-200 so the ball surely contains [s0-rho, s0+rho]
    der = horner([m * co[m] for m in range(1, len(co))], arb(s0, rr))
    ub = abs(val) + abs(der) * rr + rem
    if ub < B:
        gap = (B - ub).lower()
        if worst is None or gap < worst[0]: worst = (gap, s0)
        return True
    if abs(val) + (-rem) > B or depth >= 44: return False
    nsplit += 1
    return check(co, step, rem, s0 - rho / 2, rho / 2, depth + 1) and check(co, step, rem, s0 + rho / 2, rho / 2, depth + 1)
xlo, xhi = fmpq(*map(int, sys.argv[4].split('/'))) if len(sys.argv) > 4 else fmpq(0), fmpq(*map(int, sys.argv[5].split('/'))) if len(sys.argv) > 5 else fmpq(X0)
bps = sorted(set([xlo, xhi] + [v for v in y if xlo < v < xhi]))
for u, v in zip(bps[:-1], bps[1:]):
    q32 = (v - u) * 32; n = int(-(-int(q32.p) // int(q32.q)))
    for i in range(n):
        lo, hi = u + (v - u) * i / n, u + (v - u) * (i + 1) / n
        cq, rq = (lo + hi) / 2, (hi - lo) / 2
        step = sum((a[k] for k in range(K) if y[k] >= hi), arb(0))
        co = taylor(cq); r = arb(rq)
        rem = (2 * pi * r) ** L / fact[L] * muL
        ncell += 1
        if not check(co, step, rem, 0, rq, 0):
            fails.append(('cell', str(lo), str(hi))); print('FAIL cell', lo, hi, flush=True)
            if red != 'none' or len(fails) > 5: break
    if fails and (red != 'none' or len(fails) > 5): break
print('cells', ncell, 'splits', nsplit, 'worst gap', worst[0].str(5) if worst else None, 'time %.0f s' % (time.time() - t0), flush=True)
# ---- tail x >= X0 ----
if xhi == X0:
    w0 = 2 * pi * X0
    tv = abs(1 - p[0]) + abs(p[M])                      # first-order IBP: |s_j (cos w t_j+1 - cos w t_j)|/w^2 <= min(|dp_j|, 2|s_j|/w)/w
    for j in range(M):
        tv = tv + arb(abs(fmpq(pI[j+1] - pI[j], DP))).min(arb(2 * abs(sq[j])) / w0)
    sib = sum((abs(a[k]) / pi * 2 / (2 * pi * T * (X0 - arb(y[k]))) for k in range(K)), arb(0))
    tb = 2 / w0 * tv + sib
    ok = (tb < B) and all(X0 > v for v in y)
    print('TAIL x>=%d: |h| <= %s  (TV term %s, Si term %s) %s' % (X0, tb.str(6), (2 / w0 * tv).str(6), sib.str(6), 'OK' if ok else 'FAIL'))
    if not ok: fails.append('tail')
print('RESULT B', 'PASS' if not fails else 'FAIL', len(fails), 'failures', 'red=' + red, 'range [%s,%s]' % (xlo, xhi))
