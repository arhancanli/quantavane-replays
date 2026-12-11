#!/usr/bin/env python3
"""Independent check (Quantavane, 12 Dec 2026) of the ARITHMETIC of PR #680 (49a, Sparks): from the stated port
counts (a,b,c,d) of the 54-point block, the glued chain of k blocks has 1^T M^(k-1) v members on 52k+2 points,
M = [[b,a],[d,c]], v = (a+b, c+d); its growth rate per point is lambda^(1/52), lambda = Perron root of M.
Method A: exact rationals, lambda > T  <=>  sqrt(Delta) > 2T - (b+c), squared when the right side is >= 0.
Method B: integers only, isqrt bracket of lambda scaled by 10^200, then the 52nd power compared with (q/D)^52.
Also the explicit chain sizes for k = 1..6 and their per-point rates (finite, exact integers)."""
from fractions import Fraction as F
from math import isqrt
a, b, c, d = 4397947596, 7212127346, 7211954490, 11504691990
q, D = 15678684781350837082, 10**19
prev = F("1.567868436047630")
assert a + b + c + d == 30326721422
T = F(q, D) ** 52
tr, Delta = b + c, (b - c) ** 2 + 4 * a * d
rhs = 2 * T - tr
A = rhs < 0 or Delta > rhs * rhs
# B: lambda in [lo, hi] with lo = (tr*S + isqrt(Delta*S^2))/(2S) style integer bracket
S = 10 ** 200
r = isqrt(Delta * S * S)                       # r <= sqrt(Delta)*S < r+1
lo_num, hi_num = tr * S + r, tr * S + r + 1    # 2 S lambda in [lo_num, hi_num)
Bres = lo_num ** 52 * D ** 52 > (2 * S) ** 52 * q ** 52      # (lo/2S)^52... compare lambda_lo > (q/D)^52 is wrong
# correct: lambda > (q/D)^52  <=  lambda_lo = lo_num/(2S) > (q/D)^52  <=>  lo_num * D^52 > 2S * q^52
Bres = lo_num * D ** 52 > 2 * S * q ** 52
prevB = lo_num * prev.denominator ** 52 > 2 * S * prev.numerator ** 52
# rate to 30 digits: 52nd root of lambda by integer bisection at scale 10^40
def root52(num, den, scale=10**40):
    lo, hi = 0, 2 * scale
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m ** 52 * den <= num * scale ** 52: lo = m
        else: hi = m
    return lo
rate_lo = root52(lo_num, 2 * S)
print(f"Perron root lambda in [{lo_num/(2*S):.6f}...] ; rate lambda^(1/52) >= 1.{str(rate_lo)[1:31]}")
v0, v1 = a + b, c + d
for k in range(1, 7):
    size = v0 + v1; n = 52 * k + 2
    print(f"  k={k}: n={n} size={size} size^(1/n) ~ {size ** (1.0 / n):.15f}")
    v0, v1 = b * v0 + a * v1, d * v0 + c * v1
print(f"RESULT rate_check: total=30326721422 A(exact rationals)={A} B(integer isqrt)={Bres} beats_prev_1.567868436047630={prevB}")
