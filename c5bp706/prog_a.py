"""5b (PR #706) small-case check, program A (bitmask DFS, brute-force transversal).
Part H: every linear 3-uniform hypergraph whose vertex set is exactly [v], v <= VMAX: decide membership
in class K (no nonempty 3-regular subhypergraph; F7 is 3-regular so F7-free follows) and test
COEF*tau <= 3n + 3m + CT*c.  Part S: every (4,5)-set A of integers with min 0 and max < N: test
13*tau(H_A) <= 6 n(H_A) - 5 c(H_A), m <= n - 2c, H_A in K, and 13 h(A) >= 7 |A| (h = |A| - tau).
Env: QV_VMAX (8), QV_N (20), QV_COEF (13), QV_CT (1), QV_SELFTEST (0)."""
import itertools, os, sys, time
VMAX = int(os.environ.get('QV_VMAX', '8')); N = int(os.environ.get('QV_N', '20'))
COEF = int(os.environ.get('QV_COEF', '13')); CT = int(os.environ.get('QV_CT', '1'))
def popc(x): return bin(x).count('1')
def tau(edges, vmask):
    vs = [i for i in range(vmask.bit_length()) if vmask >> i & 1]
    for k in range(len(vs) + 1):
        for S in itertools.combinations(vs, k):
            s = 0
            for i in S: s |= 1 << i
            if all(e & s for e in edges): return k
def comps(edges):
    left = list(edges); c = 0
    while left:
        c += 1; cur = left.pop(); grow = True
        while grow:
            grow = False
            for e in left[:]:
                if e & cur: cur |= e; left.remove(e); grow = True
    return c
def has3reg(edges):
    m = len(edges)
    for sub in range(1, 1 << m):
        deg = {}
        for j in range(m):
            if sub >> j & 1:
                e = edges[j]
                for i in range(e.bit_length()):
                    if e >> i & 1: deg[i] = deg.get(i, 0) + 1
        if all(d == 3 for d in deg.values()): return True
    return False
NOF7 = os.environ.get('QV_NOF7') == '1'
def hasF7(edges):
    # F7 = AG(2,3) minus two points: edges {0,1,2},{0,3,4},{0,5,6},{1,3,5},{2,4,6} (as in OPL26 HenningYeo/Basic.lean).
    # Centre x with three edges x+P1, x+P2, x+P3; two more edges take one point of each pair, complementary.
    if NOF7: return False
    S = set(edges)
    for x in range(max(e.bit_length() for e in edges) if edges else 0):
        th = [e & ~(1 << x) for e in edges if e >> x & 1]
        for P in itertools.combinations(th, 3):
            ps = [[1 << i for i in range(p.bit_length()) if p >> i & 1] for p in P]
            for s in itertools.product((0, 1), repeat=3):
                e1 = ps[0][s[0]] | ps[1][s[1]] | ps[2][s[2]]
                e2 = ps[0][1 - s[0]] | ps[1][1 - s[1]] | ps[2][1 - s[2]]
                if e1 in S and e2 in S: return True
    return False
def partH():
    out = []
    for v in range(3, VMAX + 1):
        T = [(1 << a) | (1 << b) | (1 << c) for a, b, c in itertools.combinations(range(v), 3)]
        full = (1 << v) - 1; stats = dict(all=0, K=0, notK=0, tight=0, viol=0, maxex=None)
        def rec(i, edges, cover):
            if i == len(T):
                if cover != full: return
                stats['all'] += 1
                if has3reg(edges) or hasF7(edges): stats['notK'] += 1; return
                stats['K'] += 1
                t = tau(edges, cover); n = popc(cover); m = len(edges); c = comps(edges)
                ex = COEF * t - (3 * n + 3 * m + CT * c)
                if stats['maxex'] is None or ex > stats['maxex']: stats['maxex'] = ex
                if ex == 0: stats['tight'] += 1
                if ex > 0:
                    stats['viol'] += 1
                    if stats['viol'] <= 3: print('VIOLATION', v, [sorted(i for i in range(v) if e >> i & 1) for e in edges], t, n, m, c)
                return
            rec(i + 1, edges, cover)
            e = T[i]
            if all(popc(e & f) <= 1 for f in edges): rec(i + 1, edges + [e], cover | e)
        rec(0, [], 0)
        out.append((v, stats)); print('H v=%d all=%d K=%d notK=%d tight=%d viol=%d maxexcess=%s' % (v, stats['all'], stats['K'], stats['notK'], stats['tight'], stats['viol'], stats['maxex']), flush=True)
    return out
def is45_add(A, x):
    for a, b, c in itertools.combinations(A, 3):
        p = (a, b, c, x); d = set(abs(p[i] - p[j]) for i in range(4) for j in range(i + 1, 4))
        if len(d) < 5: return False
    return True
def partS():
    st = dict(sets=0, minh={}, viol=0, bridgefail=0, notK=0, minslack=None, minratio_slack=None)
    def check(A):
        st['sets'] += 1; Aset = set(A)
        aps = [(1 << A.index(a)) | (1 << A.index(b)) | (1 << A.index(2 * b - a)) for a, b in itertools.combinations(A, 2) if 2 * b - a in Aset]
        cover = 0
        for e in aps: cover |= e
        n = popc(cover); m = len(aps); c = comps(aps) if aps else 0
        if any(popc(e & f) > 1 for e, f in itertools.combinations(aps, 2)) or (aps and (has3reg(aps) or hasF7(aps))): st['notK'] += 1
        if aps and m > n - 2 * c: st['bridgefail'] += 1
        t = tau(aps, cover) if aps else 0; h = len(A) - t
        sl = 6 * n - 5 * c - 13 * t; rs = 13 * h - 7 * len(A)
        if st['minslack'] is None or sl < st['minslack']: st['minslack'] = sl
        if st['minratio_slack'] is None or rs < st['minratio_slack']: st['minratio_slack'] = rs
        if sl < 0 or rs < 0:
            st['viol'] += 1; print('VIOLATION S', A, t, n, c)
        k = len(A)
        if k not in st['minh'] or h < st['minh'][k][0]: st['minh'][k] = (h, A[:])
    def rec(A):
        check(A)
        for x in range(A[-1] + 1, N):
            if is45_add(A, x): A.append(x); rec(A); A.pop()
    rec([0])
    print('S N=%d sets=%d viol=%d notK=%d bridgefail=%d min(6n-5c-13tau)=%d min(13h-7|A|)=%d' % (N, st['sets'], st['viol'], st['notK'], st['bridgefail'], st['minslack'], st['minratio_slack']))
    for k in sorted(st['minh']): print('S minh |A|=%d h=%d example=%s' % (k, st['minh'][k][0], st['minh'][k][1]))
    return st
def partR(trials, seed=1):
    # random search (NOT exhaustive): random maximal hypergraphs in K on v = 9..13 vertices, every prefix tested
    import random
    rnd = random.Random(seed); worst = None
    for t in range(trials):
        v = 9 + t % 5; T = [(1 << a) | (1 << b) | (1 << c) for a, b, c in itertools.combinations(range(v), 3)]
        rnd.shuffle(T); edges = []
        for e in T:
            if any(popc(e & f) > 1 for f in edges): continue
            cand = edges + [e]
            if has3reg_fast(cand) or hasF7(cand): continue
            edges = cand; cover = 0
            for f in edges: cover |= f
            ex = COEF * tau(edges, cover) - (3 * popc(cover) + 3 * len(edges) + CT * comps(edges))
            if worst is None or ex > worst: worst = ex
            if ex > 0: print('VIOLATION R', v, edges)
    print('R trials=%d (v=9..13, seed %d) max excess over all prefixes=%d' % (trials, seed, worst))
def has3reg_fast(edges):
    # a 3-regular subhypergraph has k edges on k vertices with all degrees 3, so k >= 7: test only if m >= 7,
    # by peeling: repeatedly drop edges through a vertex of degree < 3, then test subsets of the core
    E = list(edges)
    while True:
        deg = {}
        for e in E:
            for i in range(e.bit_length()):
                if e >> i & 1: deg[i] = deg.get(i, 0) + 1
        bad = {i for i, d in deg.items() if d < 3}
        F = [e for e in E if not any(e >> i & 1 for i in bad)]
        if len(F) == len(E): break
        E = F
    return len(E) >= 7 and has3reg(E)
if __name__ == '__main__':
    t0 = time.time()
    if os.environ.get('QV_SELFTEST') == '1':
        fano = [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
        fm = [sum(1 << i for i in e) for e in fano]
        print('SELFTEST fano has3reg', has3reg(fm), 'tau', tau(fm, 127), '(expect True 3)')
        f7 = [sum(1 << i for i in e) for e in [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(2,4,6)]]
        print('SELFTEST F7 hasF7', hasF7(f7), 'has3reg', has3reg(f7), 'tau', tau(f7, 127), '(expect True False 3); fano hasF7', hasF7(fm), '(expect False)')
        print('SELFTEST is45 {0,1,2,3}:', is45_add([0, 1, 2], 3), '(expect False); {0,1,3}+7:', is45_add([0, 1, 3], 7), '(expect True)')
    partH(); partS()
    if int(os.environ.get('QV_R', '0')): partR(int(os.environ['QV_R']))
    print('RESULT A done %.1f s' % (time.time() - t0))
