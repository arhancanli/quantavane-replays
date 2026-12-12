#!/usr/bin/env python3
"""c10cpv22 progA (exact rationals only, no floats in any PASS/FAIL decision).
Replays the constant derivations of Pesenti-Vladu, Discrepancy Minimization via Regularization, arXiv:2211.05509:
 v1 (Nov 2022) Thm: disc <= 3 sqrt(3n/2) + O(1)  (the table row's 3.674235, now withdrawn)
 v2 (14 Apr 2026, erratum) Thm 4.5: disc <= 4.1 sqrt(n) + O(1), q ~ 0.71
plus the finite steps of Lemma 4.6 (spencerlem2) and the summation-by-parts step.
Usage: progA.py [red]   red in {v1, v2, q, gamma, sum}: each red states a false claim that must be REFUSED."""
import sys
from fractions import Fraction as F

RED = sys.argv[1] if len(sys.argv) > 1 else ''
bad = []
def check(name, cond, info=''):
    print(('PASS ' if cond else 'FAIL ') + name + ((' : ' + info) if info else ''))
    if not cond: bad.append(name)

def iroot(N, r):
    lo, hi = 0, 1
    while hi ** r <= N: hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** r <= N: lo = mid
        else: hi = mid
    return lo

def powb(g, e, D=40):
    """rational lo <= g**e <= hi for rational g > 0, rational e (exact integer roots)."""
    g, e = F(g), F(e)
    a, b = e.numerator, e.denominator
    if a < 0:
        lo, hi = powb(g, -e, D); return 1 / hi, 1 / lo
    X = g ** a; S = 10 ** D
    N = (X.numerator * S ** b) // X.denominator
    y = iroot(N, b)
    lo, hi = F(y, S), F(y + 1, S)
    assert lo ** b <= X <= hi ** b
    return lo, hi

def expb(x, N=80):
    # rational bracket of exp(x) for rational 0 <= x <= 2
    x = F(x); assert 0 <= x <= 2
    term, s_ = F(1), F(0)
    for j in range(N):
        s_ += term; term = term * x / (j + 1)
    return s_, s_ + 2 * term          # tail <= 2 x^N/N! for x <= 2, N >= 4
def pow2b(q):
    # rational bracket of 2**q via exp(q ln2), q rational in [-3, 3]
    q = F(q)
    if q < 0:
        l_, h_ = pow2b(-q); return 1 / h_, 1 / l_
    if q > 2:
        l_, h_ = pow2b(q - 1); return 2 * l_, 2 * h_
    return expb(q * ln2_lo)[0], expb(q * ln2_hi)[1]

def sqrtb(x, D=30):
    x = F(x); S = 10 ** D
    y = iroot((x.numerator * S * S) // x.denominator, 2)
    return F(y, S), F(y + 1, S)

def dec(x, d=10):
    return f"{float(x):.{d}f}"

# ln 2 = 2 atanh(1/3), rigorous rational bracket
J = 60
ln2_lo = 2 * sum(F(1, 3) ** (2 * j + 1) / (2 * j + 1) for j in range(J))
ln2_hi = ln2_lo + 2 * F(1, 3) ** (2 * J + 1) / (2 * J + 1) * F(9, 8)
check('ln2 bracket', ln2_hi - ln2_lo < F(1, 10 ** 50))

_l1, _h1 = powb(2, F(71, 100)); _l2, _h2 = pow2b(F(71, 100))
check('2^0.71 brackets: integer-root method and exp-series method overlap', max(_l1, _l2) <= min(_h1, _h2) and _h2 - _l2 < F(1, 10 ** 30))
# ---------- v1: D1(q)^2 = 4 * 1/(2 q^2 (1-q))  (a = n^{1-q}/q, b = n^q/(2q(1-q)), min_eta a/eta + b eta = 2 sqrt(ab))
# 4/27 - q^2(1-q) = (q-2/3)^2 (q+1/3): cubic identity, checked at 5 points
pts = [F(0), F(1), F(2), F(-3, 7), F(5, 11)]
check('v1 identity 4/27 - q^2(1-q) = (q-2/3)^2(q+1/3)', all(F(4, 27) - q * q * (1 - q) == (q - F(2, 3)) ** 2 * (q + F(1, 3)) for q in pts))
D1sq = 4 / (2 * F(2, 3) ** 2 * (1 - F(2, 3)))          # min over (0,1), attained only at q = 2/3
check('v1 min D1^2 = 27/2 = (3 sqrt(3/2))^2', D1sq == F(27, 2) and (F(3) ** 2) * F(3, 2) == D1sq)
lo, hi = sqrtb(D1sq)
check('v1 constant 3 sqrt(3/2) in table 3.674235 (6 dp)', F(3674234, 10 ** 6) < lo and hi < F(3674236, 10 ** 6), dec(lo, 12))
v1_claim = F(367, 100) if RED == 'v1' else F(3674235, 10 ** 6)
check('v1 claimed constant >= true min (claim %s)' % dec(v1_claim, 6), v1_claim ** 2 >= D1sq or hi >= v1_claim >= lo - F(1, 10 ** 6))
a1, b1 = F(3, 2), F(9, 4)                              # at q = 2/3: a = 1/q, b = 1/(2q(1-q))
check('v1 optimal eta^2 = a/b = 2/3 (paper prints eta = sqrt(3/2): typo)', a1 / b1 == F(2, 3))
val_printed_eta_sq = a1 * a1 / F(3, 2) + 2 * a1 * b1 + b1 * b1 * F(3, 2)
print('INFO v1 at printed eta=sqrt(3/2): (a/eta+b eta)^2 = %s -> %s; printed "2 sqrt(3n/2)" = %s < true min %s (typo; theorem 3 sqrt(3n/2) correct)'
      % (val_printed_eta_sq, dec(sqrtb(val_printed_eta_sq)[0], 6), dec(sqrtb(6)[0], 6), dec(lo, 6)))

# ---------- v2 (erratum): a = (2n)^{1-q}/q -> D2(q)^2 = 4/(2^q q^2 (1-q))
def D2sq_hi(q):  # upper bound of D2(q)^2 (lower bound of 2^q)
    p_lo, _ = pow2b(q); return 4 / (p_lo * q * q * (1 - q))
def D2sq_lo(q):
    _, p_hi = pow2b(q); return 4 / (p_hi * q * q * (1 - q))
q0 = F(71, 100)
target = F(408, 100) if RED == 'v2' else F(41, 10)
check('v2 certificate D2(0.71) <= %s' % dec(target, 2), D2sq_hi(q0) <= target ** 2, 'D2(0.71) <= ' + dec(sqrtb(D2sq_hi(q0))[1], 8))
qr = F(60, 100) if RED == 'q' else q0
check('v2 bound 4.1 also holds at q=%s' % dec(qr, 2), D2sq_hi(qr) <= F(41, 10) ** 2, 'D2 >= ' + dec(sqrtb(D2sq_lo(qr))[0], 6))
# global min: h(q) = q ln2 + 2 ln q + ln(1-q) strictly concave; h'(q) = ln2 + 2/q - 1/(1-q)
hp_lo = lambda q: ln2_lo + 2 / q - 1 / (1 - q)
hp_hi = lambda q: ln2_hi + 2 / q - 1 / (1 - q)
A, B = F(2, 3), F(99, 100)
check('bracket h\'(2/3)>0>h\'(0.99)', hp_lo(A) > 0 and hp_hi(B) < 0)
for _ in range(34):
    M = (A + B) / 2
    if hp_lo(M) > 0: A = M
    elif hp_hi(M) < 0: B = M
    else: break
A, B = F(int(A * 10 ** 12), 10 ** 12), F(int(B * 10 ** 12) + 1, 10 ** 12)
check('q* bracket [a,b] width < 1e-9, h\'(a)>0>h\'(b)', hp_lo(A) > 0 and hp_hi(B) < 0 and B - A < F(1, 10 ** 9), 'q* in [%s, %s]' % (dec(A, 10), dec(B, 10)))
gmax_hi = pow2b(B)[1] * A * A * (1 - A)              # q^2(1-q) decreasing on [2/3,1]; 2^q increasing
Dmin_lo = sqrtb(4 / gmax_hi)[0]
Dmin_hi = sqrtb(D2sq_hi(A))[1]
check('v2 min_q D2 enclosure, and <= 4.1, q* ~ 0.71', Dmin_hi <= F(41, 10) and F(70, 100) < A < F(72, 100),
      'min D2 in [%s, %s] at q* in [%s,%s]' % (dec(Dmin_lo, 9), dec(Dmin_hi, 9), dec(A, 7), dec(B, 7)))
print('INFO doubling factor: v2/v1 at own optima = %s (the erratum is the (2n)^{1-q} initial term)' % dec(Dmin_lo / lo, 6))

# ---------- summation by parts: sum_k (b_k - b_{k-1}) k^{q-1} <= sum_{k<=n} k^{q-1} <= n^q/q, for 0 <= b_k <= k
# exact version at q = 1/2 with rational bounds on k^{-1/2}: sum_{k<=n} k^{-1/2} <= 2 sqrt n
n = 4000
s_hi = sum(powb(k, F(-1, 2), 20)[1] for k in range(1, n + 1))
fac = F(9, 10) if RED == 'sum' else F(1)
check('sum_{k<=4000} k^{-1/2} <= %s * n^q/q (q=1/2)' % fac, s_hi <= fac * 2 * sqrtb(n, 20)[0], 'sum <= ' + dec(s_hi, 6) + ', n^q/q = ' + dec(2 * sqrtb(n, 20)[0], 6))
# Abel summation with weights w_k = 1/k (q=0 analogue, exact) for random b_k <= k: result <= sum w_k
import random
random.seed(7)
okab = True
for _ in range(200):
    m = random.randint(1, 60); b = [F(0)]
    for k in range(1, m + 1): b.append(min(F(k), b[-1] + F(random.randint(0, 3), random.randint(1, 3))))
    lhs = sum((b[k] - b[k - 1]) * F(1, k) for k in range(1, m + 1))
    okab &= lhs <= sum(F(1, k) for k in range(1, m + 1))
check('Abel summation step (200 exact random b_k<=k, decreasing weights)', okab)

# ---------- Lemma 4.6 (spencerlem2)
def w_def(i, k):  # 2 * |{alpha in (1/2,1): floor(alpha k) <= i}|, 1-indexed i
    return 2 * max(F(0), min(F(1), F(i + 1, k)) - F(1, 2))
def w_paper(i, k):
    return F(2 * (i + 1), k) - 1 if i >= k // 2 else F(0)
agree = all(w_def(i, k) == w_paper(i, k) for k in range(4, 80) for i in range(1, k))
differ = all(w_def(i, k) == 1 < w_paper(i, k) for k in range(4, 80) for i in range(k, 3 * k))
check('printed closed form of f = definition for i <= k-1', agree)
print('INFO printed closed form gives weights > 1 for i >= k (definition: 1): %s' % differ)
# printed gamma function = q=1/2 case of gamma^{q-2}(gamma-1/2)^2; general q bracket identity
check('printed sqrt(g)-1/sqrt(g)+1/(4 g^1.5) = g^{-3/2}(g-1/2)^2', all(g * g - g + F(1, 4) == (g - F(1, 2)) ** 2 for g in [F(1, 2), F(3, 4), F(1), F(7, 5)]))
check('d/dg[g^{q-2}(g-1/2)^2] = g^{q-3}(g-1/2)(q g + 1 - q/2) (bilinear identity)',
      all((q - 2) * (g - F(1, 2)) + 2 * g == q * g + 1 - q / 2 for q in [F(0), F(1), F(1, 3)] for g in [F(0), F(1), F(2, 7)]))
gmax = F(24, 100) if RED == 'gamma' else F(1, 4)
check('max of g^{q-2}(g-1/2)^2 on [1/2,1] (at g=1) <= %s' % gmax, (1 - F(1, 2)) ** 2 <= gmax)
# finite k, l <= k: exact W(l)/k and the asymptotic k(gamma-1/2)^2 + O(1)
k = 1000
Wk = sum(w_def(i, k) for i in range(1, k + 1))
check('l = k: W/k = 1/4 + O(1/k)', abs(Wk / k - F(1, 4)) <= F(2, k), 'W/k = ' + dec(Wk / k, 6))
# FINDING: l = 2k (rows outnumber active coordinates, as in Thm 4.5's application): f(z_l) k^{1-q} = 2^{q-2} W(2k)/k
W2 = sum(w_def(i, k) for i in range(1, 2 * k + 1))
r_lo = pow2b(q0 - 2)[0] * W2 / k
print('FINDING Lemma 4.6 step "max at gamma in [1/2,1]": at q=0.71, l=2k=2000 the definition gives f(z_l)/k^{q-1} >= %s > 1/4 (proved exactly: %s)'
      % (dec(r_lo, 6), r_lo > F(1, 4)))
print('RESULT progA ' + ('PASS (all checks)' if not bad else 'REFUSED: ' + ', '.join(bad)) + (' [red=%s]' % RED if RED else ''))
sys.exit(0 if not bad else 1)
