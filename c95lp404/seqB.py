# Program B (sequence constant beta): exact decision by dynamic programming over prefix sums, no enumeration of z.
# For a total T and threshold a: reachable prefix sets R_k = (R_{k-1}+v_k) u (R_{k-1}-u_k), cut to |2p - T| <= a for k in K;
# feasible iff T in R_m. alpha_K = least integer a (units 1/16) that is feasible for some reachable total T.
# Data typed in from the README of Thanh-Van-2001/ring-loading-9-8 @58dd7e8d and from issue #12 (independent of seqA's JSON route).
import sys
from fractions import Fraction as Fr
def feasible(u, v, K, a):
    m = len(u); Ks = set(K); tots = {0}
    for i in range(m): tots = {t + v[i] for t in tots} | {t - u[i] for t in tots}
    for T in sorted(tots):
        if 0 in Ks and abs(T) > a: continue
        R = {0}
        for k in range(1, m + 1):
            R = {p + v[k-1] for p in R} | {p - u[k-1] for p in R}
            if k in Ks: R = {p for p in R if abs(2 * p - T) <= a}
            if not R: break
        if T in R: return True
    return False
def alpha(u, v, K):
    lo, hi = 0, 16 * 2 * len(u)
    while lo < hi:
        mid = (lo + hi) // 2
        if feasible(u, v, K, mid): hi = mid
        else: lo = mid + 1
    assert feasible(u, v, K, lo) and (lo == 0 or not feasible(u, v, K, lo - 1))
    return lo
red = sys.argv[1] if len(sys.argv) > 1 else ""
txt_u = "3/4 5/16 1/4 11/16 1/8 1/2 3/4 5/16 1/4 1/4 3/4 1/16 3/4 1/2 0"
txt_v = "1/8 11/16 1/4 5/16 3/4 1/2 1/8 11/16 1/4 3/4 0 15/16 1/8 1/2 7/8"
to16 = lambda s: [int(Fr(t) * 16) for t in s.split()]
u15, v15 = to16(txt_u), to16(txt_v)
if red == "perturb": v15[14] -= 1
U14 = "6 3 12 8 2 11 4 5 12 8 2 13 2 12"; V14 = "2 13 2 8 12 5 4 11 2 8 12 3 6 4"
u14 = [int(t) for t in U14.split()]; v14 = [int(t) for t in V14.split()]
u12 = [int(t) for t in "4 5 12 8 2 11 4 5 12 8 2 11".split()]; v12 = [int(t) for t in "4 11 2 8 12 5 4 11 2 8 12 5".split()]
cases = [("N2026 m15 k=1..m-1", u15, v15, range(1, 15)), ("N2026 m15 k=0..m", u15, v15, range(0, 16)),
         ("Maks23 m14 k=1..m", u14, v14, range(1, 15)), ("Maks23 m14 k=1..m-1", u14, v14, range(1, 14)),
         ("Maks23 padded m16 k=1..m-1", [0]+u14+[0], [0]+v14+[0], range(1, 16)),
         ("Daubel m12 k=1..m", u12, v12, range(1, 13))]
want = {0: 18, 1: 18, 2: 18, 3: 12, 4: 18, 5: 18}
if red == "claim": want = {0: 19, 1: 19, 2: 19, 3: 12, 4: 19, 5: 19}
ok = True
for i, (nm, u, v, K) in enumerate(cases):
    a = alpha(u, v, K); print(f"{nm}: alpha = {Fr(a, 16)}"); ok &= (a == want[i])
print(f"RESULT seqB{(' red=' + red) if red else ''} {'PASS' if ok else 'FAIL'}")
