# Program A (own code): truth tables + fast Mobius/Walsh transforms + the disjoint-composition degree lemma.
# Usage: prog_a.py TABLE [--claims 13:60,14:68,16:84] [--perm i,j] [--flip-h K]
# Every check is exact integer arithmetic. Exit 0 = PASS, 1 = REFUSED.
import sys, itertools, hashlib
args = sys.argv[1:]
tab = open(args[0]).read().strip()
claims = {13: 60, 14: 68, 16: 84}; perm = None; fliph = None
for k in range(1, len(args)):
    if args[k] == "--claims": claims = {int(a): int(b) for a, b in (c.split(":") for c in args[k+1].split(","))}
    if args[k] == "--perm": perm = tuple(map(int, args[k+1].split(",")))
    if args[k] == "--flip-h": fliph = int(args[k+1])
fails = []
def chk(c, msg):
    print(("ok   " if c else "FAIL ") + msg)
    if not c: fails.append(msg)
def mobius(T, n):
    a = list(T)
    for i in range(n):
        b = 1 << i
        for y in range(1 << n):
            if y & b: a[y] -= a[y ^ b]
    return a
def deg_of(coef): return max((bin(y).count("1") for y, c in enumerate(coef) if c), default=-1)
def sens(T, n, x): return sum(T[x] != T[x ^ (1 << i)] for i in range(n))
def norm(T, n): return T[0] == 0 and all(T[1 << i] == 1 for i in range(n))
H = [int(ch) for ch in tab]; assert len(H) == 512
if perm:  # red: swap two outer coordinates
    i, j = perm
    def sw(y):
        bi, bj = (y >> i) & 1, (y >> j) & 1
        y &= ~((1 << i) | (1 << j)); return y | (bi << j) | (bj << i)
    H = [H[sw(y)] for y in range(512)]
print("table sha256", hashlib.sha256(tab.encode()).hexdigest()[:16])
# ---- H9 itself
cH = mobius(H, 9); mons = [(y, c) for y, c in enumerate(cH) if c]
chk(norm(H, 9), "H9(0)=0 and H9(e_i)=1 for all 9 i (s(H9,0)=9)")
chk(deg_of(cH) == 4, f"deg H9 = {deg_of(cH)} (claim 4)")
chk(sum(H) == 224, f"weight {sum(H)} (claim 224)")
chk(len(mons) == 126 and all(abs(c) == 1 for _, c in mons), f"{len(mons)} monomials, coefficients in {sorted(set(c for _, c in mons))} (claim 126, all +-1)")
bydeg = [sum(1 for y, _ in mons if bin(y).count('1') == k) for k in range(10)]
print("     monomials by degree 0..9:", bydeg)
sv = [sens(H, 9, x) for x in range(512)]
chk(max(sv) == 9 and sv.count(9) == 1 and sv[0] == 9, f"max sensitivity {max(sv)}, attained at {sv.count(9)} input(s) (claim 9, unique at 0)")
def walsh_spec(T, n):
    a = [1 - 2 * v for v in T]; h = 1
    while h < (1 << n):
        for s in range(0, 1 << n, 2 * h):
            for y in range(s, s + h): a[y], a[y + h] = a[y] + a[y + h], a[y] - a[y + h]
        h *= 2
    sp = {}
    for v in a: sp[abs(v)] = sp.get(abs(v), 0) + 1
    return sorted(sp.items())
nae = lambda a, b, c: 0 if a == b == c else 1
GG = [nae(nae(y & 1, y >> 1 & 1, y >> 2 & 1), nae(y >> 3 & 1, y >> 4 & 1, y >> 5 & 1), nae(y >> 6 & 1, y >> 7 & 1, y >> 8 & 1)) for y in range(512)]
sH, sG = walsh_spec(H, 9), walsh_spec(GG, 9)
print("     |W| H9:", sH, " g.g:", sG, " weight g.g", sum(GG))
chk(sH == [(0, 460), (64, 48), (128, 4)] and sG == [(0, 475), (64, 28), (128, 9)], "spectra as stated; they differ, so H9 is not equivalent to g.g (|W| multiset is invariant under input flips, permutations, output complement)")
# ---- inner library from explicit definitions (37a.md formulas), as truth tables
def tab_from(fn, n): return [fn([(y >> i) & 1 for i in range(n)]) for y in range(1 << n)]
X = [0, 1]
G = tab_from(lambda z: z[0] + z[1] + z[2] - z[0]*z[1] - z[0]*z[2] - z[1]*z[2], 3)
def hpoly(z):
    s1 = sum(z); s2 = sum(z[i]*z[j] for i in range(6) for j in range(i+1, 6))
    t = [(1,3,4),(1,2,5),(1,4,5),(2,3,4),(2,3,5),(1,2,6),(1,3,6),(2,4,6),(3,5,6),(4,5,6)]
    return s1 - s2 + sum(z[a-1]*z[b-1]*z[c-1] for a, b, c in t)
K = tab_from(hpoly, 6)
chk(set(K) <= {0, 1} and set(G) <= {0, 1}, "g and h formulas are Boolean-valued on {0,1}^n")
if fliph is not None: K[fliph] ^= 1
lib = {"x": (X, 1), "g": (G, 3), "h": (K, 6), "H9": (H, 9)}
info = {}
for nm, (T, n) in lib.items():
    info[nm] = (n, deg_of(mobius(T, n)), norm(T, n))
    print(f"     inner {nm}: n={n} deg={info[nm][1]} normalized={info[nm][2]}")
chk(info["x"][1:] == (1, True) and info["g"][1:] == (2, True) and info["h"][1:] == (3, True), "x, g, h: degrees 1,2,3, all normalized (f(0)=0, f(e_i)=1)")
# ---- composition: outer on disjoint blocks. Lemma: deg = max over outer monomials S of sum_{i in S} deg(inner_i),
# exactly (top parts of distinct S live on distinct block sets, so no cancellation); normalized inner+outer -> s(F,0)=sum n_i.
def comp_table(outer, outer_n, inners):  # full truth table (only for small total n)
    ns = [n for _, n in inners]; N = sum(ns); out = []
    for y in range(1 << N):
        o, sh = 0, 0
        for k, (T, n) in enumerate(inners):
            o |= T[(y >> sh) & ((1 << n) - 1)] << k; sh += n
        out.append(outer[o])
    return out, N
def lemma(outer_mons, degs): return max(sum(degs[i] for i in range(9) if y >> i & 1) for y, _ in outer_mons)
gm = [(y, c) for y, c in enumerate(mobius(G, 3)) if c]
F5, n5 = comp_table(H, 9, [(G, 3)] * 2 + [(X, 1)] * 7)
d5 = deg_of(mobius(F5, n5))
chk(n5 == 13 and d5 == 5 and norm(F5, 13) and lemma(mons, [2, 2] + [1] * 7) == 5, f"F5 = H9(g,g,x^7): n={n5}, deg by full 2^13 Mobius {d5}, lemma 5, normalized (B_5 >= 13)")
F6, n6 = comp_table(G, 3, [(K, 6)] * 3)
d6 = deg_of(mobius(F6, n6))
chk(n6 == 18 and d6 == 6 and norm(F6, 18) and max(sum(3 for i in range(3) if y >> i & 1) for y, _ in gm) == 6, f"F6 = g(h,h,h): n={n6}, deg by full 2^18 Mobius {d6}, lemma 6, normalized")
info["F5"] = (13, d5, norm(F5, 13)); info["F6"] = (18, d6, norm(F6, 18))
recipes = {13: ["H9", "H9", "h", "h"] + ["h"] * 5, 14: ["F5", "F5", "h", "h"] + ["h"] * 5, 16: ["F6", "F6", "H9", "H9"] + ["h"] * 5}
okH = norm(H, 9)
for d, s in sorted(claims.items()):
    if d not in recipes: chk(False, f"no recipe for degree {d}"); continue
    r = recipes[d]; N = sum(info[k][0] for k in r); D = lemma(mons, [info[k][1] for k in r])
    allnorm = okH and all(info[k][2] for k in r)
    chk(D <= d and allnorm and N >= s, f"B_{d} >= {s}: H9({','.join(r)}) on N={N} bits, exact degree {D}, s(F,0)={N if allnorm else 'n/a'}")
# ---- ablation (extra): best NAE3(NAE3,NAE3,NAE3) composition over the library (deg,s) in {(1,1),(2,3),(3,6),(4,9),(5,13),(6,18),(7,22)}
L = [(1, 1), (2, 3), (3, 6), (4, 9), (5, 13), (6, 18), (7, 22)]
top2 = lambda ds: sum(sorted(ds)[-2:])
blocks = {}
for c in itertools.combinations_with_replacement(L, 3):
    dd, ss = top2([a for a, _ in c]), sum(b for _, b in c)
    blocks[dd] = max(blocks.get(dd, 0), ss)
for d in sorted(claims):
    best = max(sum(blocks[b] for b in c) for c in itertools.combinations_with_replacement(blocks, 3) if top2(c) <= d)
    print(f"     g.g outer over library, deg <= {d}: best s = {best}")
print("RESULT prog_a", "PASS" if not fails else f"REFUSED ({len(fails)} failed)")
sys.exit(1 if fails else 0)
