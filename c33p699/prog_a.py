"""33a (PR #699) partial replay, program A (Fractions; GF(2^r) polynomial basis; direct (x,y) point count).
Checks (1) the base curve H: y^2 + (x^3+x+1) y = x^2 + x over F2: smoothness at the roots of h, point counts
N_r (r <= RMAX), genus-2 L-polynomial fit, numbers of places of degree d; (2) the arithmetic of the PR:
conductor-discriminant genus, d, A, and the final Corollary-5.5 fraction.  Env QV_T4 (66495), QV_N42 (27)."""
import os
from fractions import Fraction as F
RMAX = int(os.environ.get('QV_RMAX', '8'))
MOD = {1: 0b10, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011, 7: 0b10000011, 8: 0b100011011}
def mul(a, b, r):
    p = 0
    while b:
        if b & 1: p ^= a
        b >>= 1; a <<= 1
        if a >> r & 1: a ^= MOD[r]
    return p
def h(x, r): return mul(mul(x, x, r), x, r) ^ x ^ 1
def f(x, r): return mul(x, x, r) ^ x
def count(r):
    q = 1 << r; n = 2  # Y^2 + Y = 0 at infinity (deg h = 3 = g+1, leading coefficient 1, deg f < 6): 2 points
    for x in range(q):
        hx, fx = h(x, r), f(x, r)
        for y in range(q):
            if mul(y, y, r) ^ mul(hx, y, r) == fx: n += 1
    return n
N = {r: count(r) for r in range(1, RMAX + 1)}
# smoothness: singular affine point iff h(x)=0 and h'(x) y + f'(x) = 0 (h' = x^2 + 1, f' = 1 in char 2)
sing = 0
for x in range(8):
    if h(x, 3) == 0:
        for y in range(8):
            if mul(y, y, 3) == f(x, 3) and (mul(mul(x, x, 3) ^ 1, y, 3) ^ 1) == 0: sing += 1
print('roots of h in F8 checked; singular affine points: %d' % sing)
print('N_r:', N)
q = 2; a1 = N[1] - q - 1; s2 = q * q + 1 - N[2]; e1 = -a1; e2 = (e1 * e1 - s2) // 2
# L(T) = 1 - e1 T + e2 T^2 - q e1 T^3 + q^2 T^4; power sums of the four roots by Newton
e = [1, e1, e2, q * e1, q * q]; p = {}
for k in range(1, 11):
    s = sum((-1) ** (i - 1) * e[i] * p[k - i] for i in range(1, min(k, 4) + 1) if k - i >= 1)
    if k <= 4: s += (-1) ** (k - 1) * k * e[k]
    p[k] = s
pred = {k: q ** k + 1 - p[k] for k in range(1, 11)}
print('L-poly fit from N1,N2 predicts N_r:', pred, '; counted agree for r<=%d:' % RMAX, all(pred[r] == N[r] for r in N))
def mob(n):
    m, k = 1, 2
    while k * k <= n:
        if n % (k * k) == 0: return 0
        if n % k == 0: m, n = -m, n // k
        k += 1
    return -m if n > 1 else m
B = {d: sum(mob(d // t) * pred[t] for t in range(1, d + 1) if d % t == 0) // d for d in range(1, 11)}
print('places of degree d (d<=10, from the L-polynomial):', B)
ok = [sing == 0, N[1] == 6, all(pred[r] == N[r] for r in N), B[5] == 6]
# arithmetic of the PR
T4 = int(os.environ.get('QV_T4', '66495')); n42 = int(os.environ.get('QV_N42', '27'))
hist = {(4, 0): 1, (2, 2): 3, (4, 2): n42}
cond = sum(c * (a * 3 + b * 4) for (a, b), c in hist.items())
gk = F(32 * (2 * 2 - 2) + cond + 2, 2)
print('characters %d, sum deg f_chi = %d, g(k) = %s' % (sum(hist.values()), cond, gk))
d = 1 - 192 + 1 + (3 * 2 + 8 * 1 + 26 * 10)
Aval = 84 + 191 + 21 + 36 + 26 * 55
val = F(192) / (329 + F(357, 64) + F(255, 32) + F(T4, 256))
print('d = %d, A = %d, bound = %s = %.17f; minus Feng2026: %.12f; minus MXX2026: %.12f' % (d, Aval, val, val, val - F(1572864, 4949243), val - F(65536, 206231)))
print('Q8: 32/(16*2) = %s place(s) above P4; deg-10 places above deg-5 places: 6*32/2 = %d; |T_k| = 6*32 = %d' % (F(32, 32), 6 * 16, 6 * 32))
ok += [cond == 594, gk == 330, d == 84, Aval == 1762, val == F(49152, 154187), val > F(1572864, 4949243)]
print('checks:', ok); print('RESULT A ' + ('ALL PASS' if all(ok) else 'FAIL'))
