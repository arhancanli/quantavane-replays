"""Program A (own, Python/numpy): exact check of R5 + gamma*B7 >= L + S(H) on every 8-vertex graph H.
Hosts: networkx atlas 7-vertex graphs + one new vertex (all 128 neighbourhoods), deduplicated by invariant buckets + VF2.
S(H): ordered roots x ordered tail set partitions, weight (h!)^2; flag looked up by min-over-tail-orderings code.
Usage: progA_hosts.py JSON.gz [Lnum gammanum dropone]   (defaults 19779979 982563 0). Prints RESULT PASS/FAIL."""
import sys, gzip, json, itertools, math
from fractions import Fraction
import numpy as np
import networkx as nx

path = sys.argv[1]
Lnum = int(sys.argv[2]) if len(sys.argv) > 2 else 19779979      # L = Lnum/10^11
Gnum = int(sys.argv[3]) if len(sys.argv) > 3 else 982563        # gamma = Gnum/10^4
drop = int(sys.argv[4]) if len(sys.argv) > 4 else 0
d = json.load(gzip.open(path))

def edges_of(label):
    n, w = label.split(':'); w = w.split('(')[0]
    assert len(w) % 2 == 0
    es = set()
    for a, b in zip(w[::2], w[1::2]):
        i, j = int(a) - 1, int(b) - 1
        assert 0 <= i < j < int(n); es.add((i, j))
    return int(n), es

def code(adj, roots, tail):
    # bits: for each tail position j, adjacency to roots 0..k-1; then tail-tail pairs (a<b) in position order
    bits = [adj(r, t) for t in tail for r in roots] + [adj(tail[a], tail[b]) for a in range(len(tail)) for b in range(a + 1, len(tail))]
    return sum(int(x) << i for i, x in enumerate(bits))

def nbits(k, h): return k * h + h * (h - 1) // 2

types = {}; Glist = []; FL = []; KOF = []
maxabs = 0
for tl, fls, R in zip(d['types'], d['flags'], d['r_matrices']):
    k, tes = edges_of(tl); h = (8 - k) // 2
    tcode = sum(1 << b for b, (i, j) in enumerate(itertools.combinations(range(k), 2)) if (i, j) in tes)
    assert (k, tcode) not in types; types[(k, tcode)] = len(Glist)
    rows = [[round(Fraction(v) * 10**7) if v else 0 for v in row] for row in R]
    assert len(rows) == len(fls)
    G = [[sum(a * b for a, b in zip(r1, r2)) for r2 in rows] for r1 in rows]
    maxabs = max(maxabs, max(abs(x) for r in G for x in r))
    tab = np.full(1 << nbits(k, h), -1, dtype=np.int64); seen = {}
    for fi, fl in enumerate(fls):
        n, es = edges_of(fl); assert n == k + h
        assert {(i, j) for (i, j) in es if j < k} == tes, 'flag roots != type'
        adj = lambda a, b: (min(a, b), max(a, b)) in es
        c = min(code(adj, list(range(k)), list(p)) for p in itertools.permutations(range(k, n)))
        assert c not in seen, 'duplicate flag'; seen[c] = fi
        for p in itertools.permutations(range(k, n)):
            tab[code(adj, list(range(k)), list(p))] = fi
    Glist.append(np.array(G, dtype=np.int64)); FL.append(tab); KOF.append(k)
assert maxabs < 2**55, maxabs  # split below into hi*2^31+lo so int64 sums of <= 2^17 terms are exact
print('types', len(Glist), 'flags', sum(len(f) for f in d['flags']), 'max|Gram|', maxabs)

# ---- hosts: augmentation of the atlas 7-vertex graphs
cands = []
for g in nx.graph_atlas_g():
    if g.number_of_nodes() != 7: continue
    for S in range(128):
        h2 = nx.Graph(g); h2.add_node(7)
        h2.add_edges_from((7, v) for v in range(7) if S >> v & 1); cands.append(h2)
def inv(g):
    tri = nx.triangles(g)
    return tuple(sorted((g.degree(v), tri[v], tuple(sorted(g.degree(u) for u in g[v]))) for v in g))
buckets = {}; hosts = []
for g in cands:
    b = buckets.setdefault(inv(g), [])
    if any(nx.is_isomorphic(g, x) for x in b): continue
    b.append(g); hosts.append(g)
print('candidates', len(cands), 'classes', len(hosts))
if drop: hosts = hosts[:-1]
complete = len(hosts) == 12346  # = A000088(8); completeness itself is by the augmentation argument
if not complete:
    print('RESULT A_HOSTS FAIL host set incomplete:', len(hosts)); sys.exit(1)

# ---- combos per k: ordered roots, ordered partition (T1,T2) of the rest; all tail orderings for the min-code
D = math.factorial(8) * 10**14
excess = []
pairs8 = list(itertools.combinations(range(8), 2))
combo = {}
for k in (0, 2, 4, 6):
    h = (8 - k) // 2
    rootsl, T1l, T2l = [], [], []
    for r in itertools.permutations(range(8), k):
        rest = [v for v in range(8) if v not in r]
        for T1 in itertools.combinations(rest, h):
            T2 = tuple(v for v in rest if v not in T1)
            rootsl.append(r); T1l.append(T1); T2l.append(T2)
    # type code index pairs
    tp = list(itertools.combinations(range(k), 2))
    TX = np.array([[r[i] for (i, j) in tp] for r in rootsl], dtype=np.int64).reshape(len(rootsl), len(tp))
    TY = np.array([[r[j] for (i, j) in tp] for r in rootsl], dtype=np.int64).reshape(len(rootsl), len(tp))
    def tailidx(Tl):
        X, Y = [], []
        for r, T in zip(rootsl, Tl):
            xs, ys = [], []
            for p in itertools.permutations(T):
                xx = [rr for t in p for rr in r] + [p[a] for a in range(h) for b in range(a + 1, h)]
                yy = [t for t in p for rr in r] + [p[b] for a in range(h) for b in range(a + 1, h)]
                xs.append(xx); ys.append(yy)
            X.append(xs); Y.append(ys)
        return np.array(X, dtype=np.int64), np.array(Y, dtype=np.int64)
    combo[k] = (TX, TY, tailidx(T1l), tailidx(T2l), h)
tidx = {k: np.full(1 << (k * (k - 1) // 2), -1, dtype=np.int64) for k in (0, 2, 4, 6)}
for (k, tc), t in types.items(): tidx[k][tc] = t
FLall = np.full(len(FL) * 512, -1, dtype=np.int64)
for t, tab in enumerate(FL):
    assert len(tab) <= 512; FLall[t * 512: t * 512 + len(tab)] = tab
NF = np.array([g.shape[0] for g in Glist], dtype=np.int64)
BASE = np.concatenate([[0], np.cumsum(NF * NF)[:-1]]).astype(np.int64)
Gflat = np.concatenate([g.ravel() for g in Glist])
Ghi = Gflat >> 31; Glo = Gflat - (Ghi << 31)
assert (Ghi * 2**31 + Glo == Gflat).all() and Glo.min() >= 0 and Glo.max() < 2**31

LIMIT = int(sys.argv[5]) if len(sys.argv) > 5 else 0
import time; T0 = time.time()
for gi, g in enumerate(hosts[:LIMIT] if LIMIT else hosts):
    if gi % 2000 == 0: print("progress", gi, round(time.time() - T0, 1), flush=True)
    A = nx.to_numpy_array(g, nodelist=range(8), dtype=np.int64)
    ind5 = sum(1 for s in itertools.combinations(range(8), 5) if not any(A[a, b] for a, b in itertools.combinations(s, 2)))
    cl7 = sum(1 for s in itertools.combinations(range(8), 7) if all(A[a, b] for a, b in itertools.combinations(s, 2)))
    Ssum = 0
    for k in (0, 2, 4, 6):
        TX, TY, (X1, Y1), (X2, Y2), h = combo[k]
        w = 1 << np.arange(TX.shape[1], dtype=np.int64)
        tcodes = (A[TX, TY] * w).sum(axis=1) if TX.shape[1] else np.zeros(TX.shape[0], dtype=np.int64)
        t = tidx[k][tcodes]
        wb = 1 << np.arange(X1.shape[2], dtype=np.int64)
        c1 = (A[X1, Y1] * wb).sum(axis=2).min(axis=1); c2 = (A[X2, Y2] * wb).sum(axis=2).min(axis=1)
        tt = np.where(t >= 0, t, 0)
        f1 = FLall[tt * 512 + c1]; f2 = FLall[tt * 512 + c2]
        ok = (t >= 0) & (f1 >= 0) & (f2 >= 0)
        ix = (BASE[tt] + f1 * NF[tt] + f2)[ok]; assert len(ix) < 2**17
        tot = int(Ghi[ix].sum()) * 2**31 + int(Glo[ix].sum())
        Ssum += math.factorial(h) ** 2 * tot
    N = ind5 * (D // 56) + Gnum * cl7 * (D // 8) // 10**4 - Lnum * D // 10**11 - Ssum
    assert (Gnum * cl7 * (D // 8)) % 10**4 == 0 and (Lnum * D) % 10**11 == 0
    excess.append(N)
mn = min(excess); print('sum of excess', sum(excess))
import hashlib
hsh = hashlib.sha256(' '.join(map(str, sorted(excess))).encode()).hexdigest()[:16]
print(f'hosts {len(hosts)} min excess {mn}/{D} = {Fraction(mn, D)} ~ {mn / D:.6e}; sorted-excess sha {hsh}; negatives {sum(x < 0 for x in excess)}')
ok = complete and mn >= 0
print('RESULT A_HOSTS', 'PASS' if ok else 'FAIL', f'L={Lnum}e-11 gamma={Gnum}e-4 hosts={len(hosts)} min={mn}')
sys.exit(0 if ok else 1)
