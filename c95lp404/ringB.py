# Program B (ring loading): a different exact method, written separately from ringA.py.
#  Integers: every demand times the lcm of the denominators. Edge e joins e and e+1; "forward" route of (a,b) = edges a..b-1.
#  Unsplit optimum, vectorised over all 2^q routings of the demands of length >= 2 (numpy int64):
#    a demand of length 1 on edge e taken the long way removes it from e and adds it to all other edges. With l_e the long
#    part on e: load_e = a_e - 2 l_e + sum_g l_g (a_e = forced load + all length-1 demand on e). For a fixed level t, the
#    cheapest choice with a_e - 2 l_e <= t takes on every edge the least subset sum l_e >= (a_e - t)/2; any routing with
#    max_e(a_e - 2 l_e) = t is dominated by it. So L(routing) = min over integers t of [sum_e l_e(t) + max_e(a_e - 2 l_e(t))].
#  L*: Okamura-Seymour (cycle, all terminals on the outer face): split routing exists at load x iff every 2-edge cut
#    carries separated demand <= 2x. So L* = max over edge pairs of separated demand / 2 (theorem used, not re-proved here).
#  Self-test: 300 random small rings against a separately written exhaustive enumeration.
#  Usage: ringB.py inst.json Lstar L [red]
import sys, json, math, random
import numpy as np
from fractions import Fraction as Fr
def read(path):
    raw = json.load(open(path)); n = raw["ring_nodes"] if "ring_nodes" in raw else raw["n"]
    return n, [(int(p[0]) % n, int(p[1]) % n, Fr(str(p[2]))) for p in raw["demands"]]
def fwd(n, a, b):
    v = np.zeros(n, dtype=np.int64); e = a
    while e != b: v[e] = 1; e = (e + 1) % n
    return v
def unsplit_opt(n, dd):  # dd: integer demands
    """Demands with a route of 1 or 2 edges ('near') are handled exactly by a min-cost cover DP; the rest by enumeration."""
    def near_arc(a, b):
        d = (b - a) % n
        return (a, d) if d <= 2 else ((b, n - d) if n - d <= 2 else None)
    near = [(near_arc(a, b), s) for a, b, s in dd if near_arc(a, b) is not None]
    rest = [(a, b, s) for a, b, s in dd if near_arc(a, b) is None]
    q = len(rest); R = 1 << q
    bits = ((np.arange(R)[:, None] >> np.arange(q)[None, :]) & 1).astype(np.int64)
    Fm = np.array([fwd(n, a, b) * s for a, b, s in rest], dtype=np.int64).reshape(q, n)
    Bm = np.array([(1 - fwd(n, a, b)) * s for a, b, s in rest], dtype=np.int64).reshape(q, n)
    A = bits @ Fm + (1 - bits) @ Bm
    s1 = [[] for _ in range(n)]; s2 = [[] for _ in range(n)]
    for (e0, ln), s in near:
        for t in range(ln): A[:, (e0 + t) % n] += s          # a_e = load with every near demand on its short arc
        (s1 if ln == 1 else s2)[e0].append(s)
    def sums(xs):
        out = {0}
        for x in xs: out = out | {y + x for y in out}
        return np.array(sorted(out), dtype=np.int64)
    S1 = [sums(x) for x in s1]; S2 = [sums(x) for x in s2]
    INF = 10 ** 12; tot = sum(s for _, s in near); best = np.full(R, INF, dtype=np.int64)
    # load_e = a_e - 2 cov_e + W. For a level t (all a_e - 2 cov_e <= t) the least W is a covering problem along the ring;
    # L(routing) = min over t of [t + least W at level t].
    for t in range(int(A.min()) - 2 * tot - 1, int(A.max()) + 1):
        need = np.maximum(0, -((t - A) // 2))
        bestW = np.full(R, INF, dtype=np.int64)
        for x0 in S2[n - 1]:
            dp = {int(x0): np.zeros(R, dtype=np.int64)}
            for e in range(n):
                ys = [int(x0)] if e == n - 1 else [int(y) for y in S2[e]]
                new = {}
                for cin, cost in dp.items():
                    for y in ys:
                        k = np.searchsorted(S1[e], need[:, e] - y - cin)   # least length-1 long sum still needed
                        ok = k < len(S1[e]); add = S1[e][np.minimum(k, len(S1[e]) - 1)]
                        cand = np.where(ok & (cost < INF), cost + add + y, INF)
                        new[y] = np.minimum(new[y], cand) if y in new else cand
                dp = new
            bestW = np.minimum(bestW, dp[int(x0)])
        best = np.minimum(best, np.where(bestW < INF, bestW + t, INF))
    return int(best.min()), int((best == best.min()).sum()), best
def brute(n, dd):
    best = None
    for mk in range(1 << len(dd)):
        load = [0] * n
        for i, (a, b, s) in enumerate(dd):
            e, stop = (a, b) if (mk >> i) & 1 else (b, a)
            while e != stop: load[e] += s; e = (e + 1) % n
        best = max(load) if best is None else min(best, max(load))
    return best
def cut_value(n, dd):
    V = np.array([fwd(n, a, b) for a, b, s in dd]); S = np.array([s for a, b, s in dd])
    best = 0
    for i in range(n):
        sep = (V[:, i][:, None] != V).astype(np.int64)  # demand separated by edges i and j
        best = max(best, int((S[:, None] * sep).sum(0).max()))
    return Fr(best, 2)
def selftest():
    rng = random.Random(7)
    for _ in range(300):
        n = rng.randint(3, 8); m = rng.randint(1, 10); dd = []
        for _ in range(m):
            a = rng.randrange(n); b = (a + rng.randint(1, n - 1)) % n
            if rng.random() < .5: b = (a + 1) % n if rng.random() < .5 else (a - 1) % n
            dd.append((a, b, rng.randint(1, 8)))
        if unsplit_opt(n, dd)[0] != brute(n, dd): return False
    return True
path, Ls, Lu = sys.argv[1], Fr(sys.argv[2]), Fr(sys.argv[3]); red = sys.argv[4] if len(sys.argv) > 4 else ""
n, dem = read(path)
if red == "dem": a, b, s = dem[1]; dem[1] = (a, b, s - Fr(1, 8))
D = max(s for *_, s in dem); ok = D == 1 and min(s for *_, s in dem) > 0
st = selftest(); print("selftest vs exhaustive (300 rings):", st); ok &= st
K = math.lcm(*[s.denominator for *_, s in dem]); dd = [(a, b, int(s * K)) for a, b, s in dem]
Lint, nbest, _ = unsplit_opt(n, dd); L = Fr(Lint, K); Lstar = cut_value(n, dd) / K
print(f"n={n} demands={len(dem)} D={D} scale={K}: L = {L} (attained by {nbest} of the long-demand routings), L* (cut, Okamura-Seymour) = {Lstar}, L - L* = {L - Lstar}")
ok &= (L == Lu and Lstar == Ls)
print(f"RESULT ringB {path.split('/')[-1]}{(' red=' + red) if red else ''} {'PASS' if ok else 'FAIL'}")
