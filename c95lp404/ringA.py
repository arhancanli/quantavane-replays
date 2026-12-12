# Program A (ring loading, N2026 instances): exact L* and L, theorem-free.
#  L* >= max over edge pairs {j,j'} of (demand separated by {j,j'})/2   (load_j + load_j' >= separated demand);
#  L* <= value of an explicit split routing (HiGHS LP for a guess, then every fraction rationalised and re-checked in Fractions);
#  L: all 2^q routings of the non-adjacent demands; adjacent demands (edge j) routed "long" add their size to every edge but j.
#     With l_j = long part on edge j, W = sum l_j: load_j = c_j + f_j + W - 2 l_j. Filter: max c_j, and (a_j + a_j')/2 with
#     a = c + f (valid since W >= l_j + l_j'); survivors by exact subset-sum bitset DP over W. Witness routing re-checked naively.
# Self-test: 300 random small rings against full 2^m enumeration.  Usage: ringA.py inst.json Lstar L [red]
import sys, json, random, math
from fractions import Fraction as Fr
def parse(path):
    d = json.load(open(path)); n = d.get("ring_nodes", d.get("n"))
    return n, [(int(a), int(b), Fr(s)) for a, b, s in d["demands"]]
def cw_edges(n, a, b): return [(a + t) % n for t in range((b - a) % n)]
def route_loads(n, dem, dirs):
    load = [Fr(0)] * n
    for (a, b, s), cw in zip(dem, dirs):
        E = cw_edges(n, a, b) if cw else cw_edges(n, b, a)
        for e in E: load[e] += s
    return load
def local_arc(n, a, b):
    """Demands whose one route has 1 or 2 edges are 'local': return (first edge, length) of that short route, else None."""
    d = (b - a) % n
    if d <= 2: return (a, d)
    if n - d <= 2: return (b, n - d)
    return None
def subset_sums(xs):
    S = {0}
    for x in xs: S |= {s + x for s in S}
    return sorted(S)
def min_unsplit(n, dem, Lam, want_witness=False, use_filter=True):
    """Is there an unsplit routing with every load <= Lam (integers)? Returns (feasible, filter survivors, witness dirs).
    Local demand g with short arc of 1 or 2 edges, routed long, adds s_g to every edge off its short arc. With cov_e = long
    local demand whose short arc contains e and W = all long local demand: load_e = c_e + f_e + W - 2 cov_e."""
    loc = [(i, local_arc(n, a, b)) for i, (a, b, s) in enumerate(dem)]
    far = [i for i, x in loc if x is None]
    one = [[] for _ in range(n)]; two = [[] for _ in range(n)]   # two[e]: short arc = edges e, e+1
    for i, x in loc:
        if x is not None: (one if x[1] == 1 else two)[x[0]].append(i)
    f = [0] * n
    for i, x in loc:
        if x is not None:
            for t in range(x[1]): f[(x[0] + t) % n] += dem[i][2]
    S1 = [subset_sums([dem[i][2] for i in one[e]]) for e in range(n)]
    S2 = [subset_sums([dem[i][2] for i in two[e]]) for e in range(n)]
    Wtot = sum(dem[i][2] for i, x in loc if x is not None)
    cwv = {i: set(cw_edges(n, dem[i][0], dem[i][1])) for i in far}
    surv = 0
    for mask in range(1 << len(far)):
        c = [0] * n
        for t, i in enumerate(far):
            cwset = cwv[i]; s = dem[i][2]; cw = (mask >> t) & 1
            for e in range(n):
                if (e in cwset) == bool(cw): c[e] += s
        a = [c[e] + f[e] for e in range(n)]
        if use_filter:
            if max(c) > Lam: continue
            # e, e' not neighbours: no local short arc holds both, so W >= cov_e + cov_e' and load_e + load_e' >= a_e + a_e'
            if any(a[e] + a[g] > 2 * Lam for e in range(n) for g in range(e + 1, n) if (g - e) % n not in (1, n - 1)): continue
        surv += 1
        for W in range(Wtot + 1):
            req = [-((Lam - a[e] - W) // 2) for e in range(n)]   # cov_e >= ceil((a_e + W - Lam)/2)
            for x0 in S2[n - 1]:
                layers = [{x0: 1}]
                for e in range(n):
                    nxt = {}
                    ys = [x0] if e == n - 1 else S2[e]
                    for cin, bits in layers[-1].items():
                        for y in ys:
                            for s1 in S1[e]:
                                if s1 + y + cin >= req[e]: nxt[y] = nxt.get(y, 0) | (bits << (s1 + y))
                    layers.append(nxt)
                if (layers[-1].get(x0, 0) >> W) & 1:
                    if not want_witness: return True, surv, None
                    choice = [None] * n; rem = W; y = x0
                    for e in range(n - 1, -1, -1):
                        found = False
                        for cin, bits in layers[e].items():
                            for s1 in S1[e]:
                                if s1 + y + cin >= req[e] and rem - s1 - y >= 0 and (bits >> (rem - s1 - y)) & 1:
                                    choice[e] = (s1, y); rem -= s1 + y; y = cin; found = True; break
                            if found: break
                        assert found
                    assert rem == 0 and y == x0
                    dirs = [None] * len(dem)
                    for t, i in enumerate(far): dirs[i] = bool((mask >> t) & 1)
                    for e in range(n):
                        for ids, amt in ((one[e], choice[e][0]), (two[e], choice[e][1])):
                            for sub in range(1 << len(ids)):
                                if sum(dem[ids[k]][2] for k in range(len(ids)) if (sub >> k) & 1) == amt: break
                            else: raise AssertionError
                            for k, i in enumerate(ids):
                                a0, b0, _ = dem[i]; short_cw = (local_arc(n, a0, b0)[0] == a0 and (b0 - a0) % n <= 2)
                                dirs[i] = (not short_cw) if (sub >> k) & 1 else short_cw
                    return True, surv, dirs
    return False, surv, None
def scale_of(dem): return math.lcm(*[s.denominator for _, _, s in dem])
def exact_L(n, dem):
    k = scale_of(dem); di = [(a, b, int(s * k)) for a, b, s in dem]
    hi = sum(s for _, _, s in di); lo = 0
    while lo < hi:
        mid = (lo + hi) // 2
        if min_unsplit(n, di, mid)[0]: hi = mid
        else: lo = mid + 1
    return Fr(lo, k)
def cut_lower(n, dem):
    best = Fr(0)
    sets = [(set(cw_edges(n, a, b)), s) for a, b, s in dem]
    for j in range(n):
        for jj in range(j + 1, n):
            sep = sum(s for E, s in sets if (j in E) != (jj in E))
            best = max(best, sep / 2)
    return best
def split_upper(n, dem):
    import numpy as np
    from scipy.optimize import linprog
    m = len(dem); A = np.zeros((n, m + 1)); bvec = np.zeros(n)
    for i, (a, b, s) in enumerate(dem):
        E = set(cw_edges(n, a, b))
        for e in range(n):
            if e in E: A[e, i] += 1
            else: A[e, i] -= 1; bvec[e] -= float(s)
    A[:, m] = -1
    res = linprog(np.r_[np.zeros(m), 1.0], A_ub=A, b_ub=bvec, bounds=[(0, float(s)) for _, _, s in dem] + [(0, None)], method="highs")
    for den in (8, 16, 32, 48, 64, 96, 128, 256, 1024):
        x = [min(max(Fr(xi).limit_denominator(den), Fr(0)), s) for xi, (_, _, s) in zip(res.x[:m], dem)]
        load = [Fr(0)] * n
        for xi, (a, b, s) in zip(x, dem):
            E = set(cw_edges(n, a, b))
            for e in range(n): load[e] += xi if e in E else s - xi
        val = max(load)
        if val <= Fr(res.x[m]).limit_denominator(den) + Fr(0) and val == Fr(round(res.x[m] * den), den): return val, x
    return max(load), x
def selftest(trials=300):
    rng = random.Random(1)
    for _ in range(trials):
        n = rng.randint(3, 7); m = rng.randint(1, 9); dem = []
        for _ in range(m):
            a = rng.randrange(n); b = (a + rng.choice([1, n - 1] if rng.random() < .5 else range(1, n))) % n
            dem.append((a, b, Fr(rng.randint(1, 8), 8)))
        brute = min(max(route_loads(n, dem, [(mk >> i) & 1 for i in range(m)])) for mk in range(1 << m))
        if exact_L(n, dem) != brute: return False
    return True
if __name__ == "__main__":
    path, Ls, Lu = sys.argv[1], Fr(sys.argv[2]), Fr(sys.argv[3]); red = sys.argv[4] if len(sys.argv) > 4 else ""
    n, dem = parse(path)
    if red == "dem": dem[1] = (dem[1][0], dem[1][1], dem[1][2] - Fr(1, 8))
    D = max(s for _, _, s in dem); ok = (D == 1 and all(0 < s <= 1 for _, _, s in dem) and all(0 <= a < n and 0 <= b < n and a != b for a, b, _ in dem))
    st = selftest(); print("selftest vs brute force (300 rings):", st); ok &= st
    cl = cut_lower(n, dem); su, x = split_upper(n, dem)
    print(f"n={n} demands={len(dem)} D={D}  L* cut lower bound = {cl}, explicit split routing max load = {su}")
    ok &= (cl == Ls == su)
    k = scale_of(dem); di = [(a, b, int(s * k)) for a, b, s in dem]; Lam0 = int(Lu * k)
    f0, surv0, _ = min_unsplit(n, di, Lam0 - 1)
    f1, surv1, dirs = min_unsplit(n, di, Lam0, want_witness=True)
    wl = max(route_loads(n, dem, dirs)) if dirs else None
    print(f"unsplit load <= {Fr(Lam0 - 1, k)}: feasible={f0} (survivors of filter {surv0});  <= {Lu}: feasible={f1}, witness max load (naive) = {wl}")
    ok &= (not f0) and f1 and wl == Lu
    print(f"claimed L - L* = {Lu - Ls} (= {(Lu - Ls) / D} D); PASS below means both claimed values were confirmed")
    print(f"RESULT ringA {path.split('/')[-1]}{(' red=' + red) if red else ''} {'PASS' if ok else 'FAIL'}")
