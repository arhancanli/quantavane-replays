"""5b (PR #706) small-case check, program B (written apart from A: tuple edges, pair-usage sets,
branching transversal, union-find components, 3-regular test by edge-subset size with degree Counter,
(4,5) test by difference multiplicities, APs by midpoint dictionary).  Same parts H and S as A.
Env: QV_VMAX (8), QV_N (20), QV_COEF (13), QV_CT (1)."""
import os, time
from collections import Counter
from itertools import combinations
VMAX = int(os.environ.get('QV_VMAX', '8')); N = int(os.environ.get('QV_N', '20'))
COEF = int(os.environ.get('QV_COEF', '13')); CT = int(os.environ.get('QV_CT', '1'))
def transversal(E):
    # smallest hitting set by branching on the vertices of the first unhit edge
    best = [len({x for e in E for x in e})]
    def go(rest, k):
        if k >= best[0]: return
        if not rest: best[0] = k; return
        for x in rest[0]: go([e for e in rest if x not in e], k + 1)
    go(list(E), 0); return best[0]
def ncomp(E):
    par = {}
    def f(x):
        while par.setdefault(x, x) != x: x = par[x]
        return x
    for a, b, c in E: par[f(b)] = f(a); par[f(c)] = f(a)
    return len({f(x) for e in E for x in e})
def threereg(E):
    for k in range(1, len(E) + 1):
        for sub in combinations(E, k):
            cnt = Counter(x for e in sub for x in e)
            if set(cnt.values()) == {3}: return True
    return False
NOF7 = os.environ.get('QV_NOF7') == '1'
def f7copy(E):
    # written apart from A: two disjoint edges e, f and a vertex x outside them joined to e and f by
    # three edges {x,u,w} (u in e, w in f) that match e onto f.  Same pattern as A / OPL26 F7Free.
    if NOF7: return False
    Es = set(frozenset(t) for t in E); V = {x for t in E for x in t}
    for e, f in combinations(E, 2):
        if set(e) & set(f): continue
        for x in V - set(e) - set(f):
            M = [(u, w) for u in e for w in f if frozenset((x, u, w)) in Es]
            for trio in combinations(M, 3):
                if len({p[0] for p in trio}) == 3 and len({p[1] for p in trio}) == 3: return True
    return False
def linear_ok(E):
    return all(len(set(e) & set(f)) <= 1 for e, f in combinations(E, 2))
def partH():
    for v in range(3, VMAX + 1):
        trip = list(combinations(range(v), 3)); tot = inK = outK = tight = bad = 0; mx = None
        stack = [(0, (), frozenset())]
        while stack:
            i, E, used = stack.pop()
            if i == len(trip):
                if len({x for e in E for x in e}) != v: continue
                tot += 1
                if threereg(E) or f7copy(E): outK += 1; continue
                inK += 1
                ex = COEF * transversal(E) - 3 * v - 3 * len(E) - CT * ncomp(E)
                mx = ex if mx is None else max(mx, ex); tight += ex == 0; bad += ex > 0
                if ex > 0 and bad <= 3: print('VIOLATION', v, E)
                continue
            t = trip[i]; pr = {(t[0], t[1]), (t[0], t[2]), (t[1], t[2])}
            stack.append((i + 1, E, used))
            if not (pr & used): stack.append((i + 1, E + (t,), used | pr))
        print('H v=%d all=%d K=%d notK=%d tight=%d viol=%d maxexcess=%s' % (v, tot, inK, outK, tight, bad, mx), flush=True)
def ok45(B):
    # a (4,5)-set: no four elements with two coincidences among their six differences
    for q in combinations(B, 4):
        if len(Counter(abs(a - b) for a, b in combinations(q, 2))) < 5: return False
    return True
def partS():
    nsets = viol = notK = bfail = 0; ms = mr = None; minh = {}
    stack = [(0,)]
    while stack:
        A = stack.pop(); nsets += 1; S = set(A)
        E = [(a, (a + c) // 2, c) for a, c in combinations(A, 2) if (a + c) % 2 == 0 and (a + c) // 2 in S]
        V = {x for e in E for x in e}; n = len(V); m = len(E); c = ncomp(E) if E else 0
        if E and (not linear_ok(E) or threereg(E) or f7copy(E)): notK += 1
        if E and m > n - 2 * c: bfail += 1
        t = transversal(E) if E else 0; h = len(A) - t
        s1 = 6 * n - 5 * c - 13 * t; s2 = 13 * h - 7 * len(A)
        ms = s1 if ms is None else min(ms, s1); mr = s2 if mr is None else min(mr, s2)
        if s1 < 0 or s2 < 0: viol += 1; print('VIOLATION S', A)
        if len(A) not in minh or h < minh[len(A)]: minh[len(A)] = h
        for x in range(A[-1] + 1, N):
            if ok45(A[-3:] + (x,)) and all(ok45(q + (x,)) for q in combinations(A, 3)): stack.append(A + (x,))
    print('S N=%d sets=%d viol=%d notK=%d bridgefail=%d min(6n-5c-13tau)=%d min(13h-7|A|)=%d' % (N, nsets, viol, notK, bfail, ms, mr))
    for k in sorted(minh): print('S minh |A|=%d h=%d' % (k, minh[k]))
if __name__ == '__main__':
    t0 = time.time(); partH(); partS(); print('RESULT B done %.1f s' % (time.time() - t0))
