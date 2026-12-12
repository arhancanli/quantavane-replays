"""Replay A of teorth/optimizationproblems #518 (10c, ternary n=13, [Leo2026]): closed-form binomial sums, exact ints.
Written from the 10c.md text only. Red controls: QV_RED in {count,V,triple,budget,thresh}."""
import os, sys
from math import comb
from itertools import product
RED = os.environ.get("QV_RED", "")
N = 13; T = 6 if RED == "thresh" else 7           # a row rules out x when |signed sum| >= T
BUDGET = 8100 if RED == "budget" else 2 ** N
# claims typed from the page text
CL_count = {7: 128, 8: 64, 9: 320, 10: 176, 11: 536, 12: 316, 13: 756}
if RED == "count": CL_count[13] = 755
CL_V = {0: 756, 13: 756, 1: 316, 2: 316, 11: 316, 12: 316, 3: 136, 4: 136, 9: 136, 10: 136, 5: 40, 6: 40, 7: 40, 8: 40}
if RED == "V": CL_V[6] = 41
CL_tri = {"all_light": 2, "one136": 8, "all136": 44}
if RED == "triple": CL_tri["all_light"] = 1
ok = True
def check(name, cond, info=""):
    global ok
    print(("PASS " if cond else "FAIL ") + name, info); ok &= bool(cond)
R = max(r for r in range(N + 1) if N - 2 * r >= T)
def count(s):  # signings ruled out by a row of support s: |s-2d|>=T on the support
    if s < T: return 0
    r = max(u for u in range(s + 1) if s - 2 * u >= T) if s >= T else -1
    return 2 ** (N - s) * 2 * sum(comb(s, u) for u in range(r + 1))
cnt = {s: count(s) for s in range(N + 1)}
check("counts s<7 are 0", all(cnt[s] == 0 for s in range(7)))
check("counts s=7..13", all(cnt[s] == CL_count[s] for s in range(7, 14)), str([cnt[s] for s in range(7, 14)]))
partial_max = max(cnt[s] for s in range(N))
check("non-full max = 536 (s=11)", partial_max == 536, str(partial_max))
def inball(dist): return dist <= R or dist >= N - R
def V(d):  # common signings of two full rows differing in d columns: count over (i flips in diff cols, j in same cols)
    return sum(comb(d, i) * comb(N - d, j) for i in range(d + 1) for j in range(N - d + 1)
               if inball(i + j) and inball(d - i + j))
Vd = {d: V(d) for d in range(N + 1)}
check("V(d) table", all(Vd[d] == CL_V[d] for d in range(N + 1)), str([Vd[d] for d in range(N + 1)]))
check("V(13)=|B| full", Vd[0] == cnt[13])
light = min(Vd.values()); print("light value", light)
def Tri(n00, n10, n01, n11):  # 4-fold sum: classes by (y differs from x, z differs from x)
    t = 0
    for i00 in range(n00 + 1):
        for i10 in range(n10 + 1):
            for i01 in range(n01 + 1):
                for i11 in range(n11 + 1):
                    dx = i00 + i10 + i01 + i11
                    dy = i00 + (n10 - i10) + i01 + (n11 - i11)
                    dz = i00 + i10 + (n01 - i01) + (n11 - i11)
                    if inball(dx) and inball(dy) and inball(dz):
                        t += comb(n00, i00) * comb(n10, i10) * comb(n01, i01) * comb(n11, i11)
    return t
mx = {"all_light": 0, "one136": 0, "all136": 0}; min168 = 10 ** 9; min228 = 10 ** 9; ncfg = 0
for n10, n01, n11 in product(range(N + 1), repeat=3):
    n00 = N - n10 - n01 - n11
    if n00 < 0: continue
    ncfg += 1
    t = Tri(n00, n10, n01, n11)
    vxy, vxz, vyz = Vd[n10 + n11], Vd[n01 + n11], Vd[n10 + n01]
    vs = sorted([vxy, vxz, vyz])
    if vs == [light] * 3: mx["all_light"] = max(mx["all_light"], t)
    if vs == [light, light, 136]: mx["one136"] = max(mx["one136"], t)
    if vs == [136] * 3: mx["all136"] = max(mx["all136"], t); min228 = min(min228, 2 * 136 - t)
    # x new row, y heavy partner of x, z light with y: |B(x) & (B(y)|B(z))| = vxy + vxz - t
    if vxy > light and vyz == light: min168 = min(min168, vxy + vxz - t)
print("triple configs", ncfg, "max", mx, "min168", min168, "min228", min228)
check("triple bounds", all(mx[k] <= CL_tri[k] for k in mx), str(mx))
check("shares >= 168", min168 >= 168, str(min168))
check("shares >= 228", min228 >= 228, str(min228))
full = cnt[N]; tl = mx["all_light"]; worst = []
for n in range(0, N + 1):          # n = number of full rows
    if n <= 5:
        worst.append((n * full + (N - n) * partial_max, n, "n<=5")); continue
    for k in range(2, n + 1):      # largest pairwise-light set L
        bon = full * k - light * comb(k, 2) + tl * comb(k, 3)
        worst.append((bon + (n - k) * (full - min168) + (N - n) * partial_max, n, "k=%d" % k))
    hv = sorted(v for v in set(Vd.values()) if v > light)   # heavy values
    big = [v for v in hv if v > 136]
    worst.append((2 * full - min(big) + (n - 2) * (full - 136) + (N - n) * partial_max, n, "k=1 big"))
    worst.append((2 * full - 136 + (n - 2) * (full - min228) + (N - n) * partial_max, n, "k=1 all136"))
w = max(worst); print("largest bound", w, "budget", BUDGET)
check("n<=5 bound 8068", max(x for x in worst if x[2] == "n<=5")[0] == 8068)
check("k>=2 max 8104", max(x for x in worst if x[2].startswith("k=") and x[2] != "k=1 big" and x[2] != "k=1 all136")[0] == 8104)
check("every bound < budget", w[0] < BUDGET)
print("RESULT A", "PASS" if ok else "FAIL")
