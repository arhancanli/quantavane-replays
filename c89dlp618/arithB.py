"""Arithmetic B (own, Fractions only): min over t in [0,1] of p(t) = x t^7 + y (1-t)^7 bounded below exactly by
convexity: bisect p' to [t1,t2] with p'(t1) < 0 < p'(t2); then min p >= p(t1) + p'(t1)(t2 - t1). Applied twice.
Usage: arithB.py [six_num six_den target_num target_den]. RESULT B_ARITH PASS/FAIL."""
import sys
from fractions import Fraction as F
six = F(8280981029, 250000000000000) if len(sys.argv) < 3 else F(int(sys.argv[1]), int(sys.argv[2]))
target = F(42389, 25000000000000) if len(sys.argv) < 5 else F(int(sys.argv[3]), int(sys.argv[4]))
a = F(19779979, 10**11) / F(982563, 10**4)
def minlow(x, y, m=7, steps=80):
    p = lambda t: x * t**m + y * (1 - t)**m
    dp = lambda t: m * x * t**(m - 1) - m * y * (1 - t)**(m - 1)
    lo, hi = F(0), F(1); assert dp(lo) < 0 < dp(hi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        if dp(mid) < 0: lo = mid
        else: hi = mid
    # p convex on [0,1]; decreasing on [0,lo], increasing on [hi,1]; on [lo,hi] above tangent at lo
    bound = p(lo) + dp(lo) * (hi - lo)
    assert bound <= p(lo) and bound <= p(hi)
    return F(bound.numerator * 10**30 // bound.denominator, 10**30)   # round down
c67 = minlow(a, six); c77 = minlow(c67, c67)
print('F67 >=', float(c67), ' C89d >=', float(c77), ' target', float(target), ' (2^-6 F67 =', float(c67 / 64), ')')
ok = c67 >= F(108516174651, 10**18) and c77 >= target
print('RESULT B_ARITH', 'PASS' if ok else 'FAIL', f'six={six} target={target}')
sys.exit(0 if ok else 1)
