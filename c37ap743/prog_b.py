# Program B (own code, independent of prog_a): multilinear coefficients by explicit inclusion-exclusion over submasks,
# Walsh coefficients by the direct sum, composite functions as evaluation trees; degree of each composite certified
# from above by the recursive block bound and from below by a nonzero top coefficient of P(t*y) (exact integers, random y).
# Usage: prog_b.py TABLE TERMS [--claims 13:60,...] [--perm i,j] [--flip-h K]. Exit 0 = PASS, 1 = REFUSED.
import sys, random, hashlib
from fractions import Fraction
args = sys.argv[1:]
tab = open(args[0]).read().strip(); terms_file = args[1]
claims = {13: 60, 14: 68, 16: 84}; perm = None; fliph = None
for k in range(2, len(args)):
    if args[k] == "--claims": claims = dict(tuple(map(int, c.split(":"))) for c in args[k+1].split(","))
    if args[k] == "--perm": perm = list(map(int, args[k+1].split(",")))
    if args[k] == "--flip-h": fliph = int(args[k+1])
bad = []
def need(c, msg):
    print(("ok   " if c else "FAIL ") + msg)
    if not c: bad.append(msg)
def bits(y, n): return tuple((y >> i) & 1 for i in range(n))
def coeffs(f, n):  # c_S = sum_{T subset S} (-1)^{|S|-|T|} f(T)
    out = {}
    for S in range(1 << n):
        T, acc = S, 0
        while True:
            acc += (-1) ** (bin(S).count("1") - bin(T).count("1")) * f[T]
            if T == 0: break
            T = (T - 1) & S
        if acc: out[S] = acc
    return out
H = [int(c) for c in tab]
if perm:
    i, j = perm; H2 = []
    for y in range(512):
        b = list(bits(y, 9)); b[i], b[j] = b[j], b[i]; H2.append(H[sum(v << k for k, v in enumerate(b))])
    H = H2
print("table sha256", hashlib.sha256(tab.encode()).hexdigest()[:16])
cH = coeffs(H, 9)
lean_terms = {int(a): int(b) for a, b in (l.split() for l in open(terms_file) if l.strip())}
need(cH == lean_terms, f"our {len(cH)} coefficients equal the {len(lean_terms)} listed terms of h9Terms")
need(max(bin(S).count("1") for S in cH) == 4, "deg H9 = 4")
need(sum(H) == 224 and len(cH) == 126 and set(cH.values()) == {1, -1}, f"weight {sum(H)}, {len(cH)} monomials, values {sorted(set(cH.values()))}")
sens = [sum(1 for i in range(9) if H[x] != H[x ^ (1 << i)]) for x in range(512)]
need(sens[0] == 9 and max(sens) == 9 and sens.count(9) == 1, f"s(H9,0)={sens[0]}, s(H9)={max(sens)}, #argmax={sens.count(9)}")
def spectrum(f, n):
    sp = {}
    for a in range(1 << n):
        w = abs(sum((-1) ** (f[x] + bin(a & x).count("1")) for x in range(1 << n)))
        sp[w] = sp.get(w, 0) + 1
    return sorted(sp.items())
def nae(a, b, c): return int(not (a == b == c))
GG = [nae(nae(*bits(y, 9)[0:3]), nae(*bits(y, 9)[3:6]), nae(*bits(y, 9)[6:9])) for y in range(512)]
s1, s2 = spectrum(H, 9), spectrum(GG, 9)
need(s1 == [(0, 460), (64, 48), (128, 4)] and s2 == [(0, 475), (64, 28), (128, 9)] and s1 != s2, f"direct |W| spectra {s1} vs g.g {s2}")
# h typed as a monomial list (37a.md): +z_i, -z_iz_j, + ten triples
hm = {frozenset([i]): 1 for i in range(1, 7)}
for i in range(1, 7):
    for j in range(i + 1, 7): hm[frozenset([i, j])] = -1
for t in ["134", "125", "145", "234", "235", "126", "136", "246", "356", "456"]: hm[frozenset(map(int, t))] = 1
Ktab = [sum(c for m, c in hm.items() if all((y >> (v - 1)) & 1 for v in m)) for y in range(64)]
need(set(Ktab) <= {0, 1}, "h polynomial is 0/1-valued")
if fliph is not None: Ktab[fliph] ^= 1
Gtab = [nae(*bits(y, 3)) for y in range(8)]
# tree: ("leaf", table, n) or ("node", outer_table, outer_n, [children])
def leaf(T, n): return ("leaf", T, n, coeffs(T, n))
X, Gl, Kl, Hl = leaf([0, 1], 1), leaf(Gtab, 3), leaf(Ktab, 6), leaf(H, 9)
def node(outer, kids): return ("node", outer, kids)
def nvars(t): return t[2] if t[0] == "leaf" else sum(nvars(k) for k in t[2])
def evalb(t, x):  # x: tuple of bits
    if t[0] == "leaf": return t[1][sum(v << i for i, v in enumerate(x))]
    o, pos, y = t[1], 0, 0
    for k, kid in enumerate(t[2]):
        n = nvars(kid); y |= evalb(kid, x[pos:pos + n]) << k; pos += n
    return evalb(o, tuple((y >> k) & 1 for k in range(len(t[2]))))
def degbound(t):
    if t[0] == "leaf": return max(bin(S).count("1") for S in t[3])
    db = [degbound(k) for k in t[2]]
    return max(sum(db[i] for i in range(len(db)) if S >> i & 1) for S in t[1][3])
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b): r[i + j] += u * v
    return r
def padd(a, b): return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(max(len(a), len(b)))]
def tpoly(t, y):  # coefficients in t of P(t*y), P the multilinear polynomial of tree t
    if t[0] == "leaf":
        r = [0] * (t[2] + 1)
        for S, c in t[3].items():
            pr = c
            for i in range(t[2]):
                if S >> i & 1: pr *= y[i]
            r[bin(S).count("1")] += pr
        return r
    kp, pos = [], 0
    for kid in t[2]:
        n = nvars(kid); kp.append(tpoly(kid, y[pos:pos + n])); pos += n
    r = [0]
    for S, c in t[1][3].items():
        pr = [c]
        for i in range(len(kp)):
            if S >> i & 1: pr = pmul(pr, kp[i])
        r = padd(r, pr)
    return r
def check(name, t, d, s):
    n = nvars(t); ub = degbound(t); z = (0,) * n
    norm = evalb(t, z) == 0 and all(evalb(t, tuple(int(k == i) for k in range(n))) == 1 for i in range(n))
    rng = random.Random(743 + n); lowok = True; agree = True
    for trial in range(3):
        y = [rng.randint(1, 10**6) for _ in range(n)]
        p = tpoly(t, y)
        while len(p) > 1 and p[-1] == 0: p.pop()
        lowok &= (len(p) - 1 == ub)
    for trial in range(60):
        xb = tuple(rng.randint(0, 1) for _ in range(n))
        agree &= (sum(tpoly(t, list(xb))) == evalb(t, xb))
    need(norm and ub <= d and lowok and agree and n >= s,
         f"{name}: n={n}, deg <= {ub} (block bound) and = {ub} (top coeff of P(ty) nonzero), Boolean eval: F(0)=0, all {n} unit flips -> s(F,0)={n if norm else 'n/a'}; poly==tree on 60 random points: {agree}; claim deg<={d}, s>={s}")
F5 = node(Hl, [Gl, Gl] + [X] * 7); F6 = node(Gl, [Kl] * 3)
check("x", X, 1, 1); check("g", Gl, 2, 3); check("h", Kl, 3, 6); check("H9", Hl, 4, 9); check("F5=H9(g,g,x^7)", F5, 5, 13); check("F6=g(h,h,h)", F6, 6, 18)
rec = {13: node(Hl, [Hl, Hl] + [Kl] * 7), 14: node(Hl, [F5, F5] + [Kl] * 7), 16: node(Hl, [F6, F6, Hl, Hl] + [Kl] * 5)}
for d, s in sorted(claims.items()):
    if d in rec: check(f"B_{d} >= {s}", rec[d], d, s)
    else: need(False, f"no recipe for degree {d}")
print("RESULT prog_b", "PASS" if not bad else f"REFUSED ({len(bad)} failed)")
sys.exit(1 if bad else 0)
