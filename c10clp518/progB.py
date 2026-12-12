"""Replay B of teorth/optimizationproblems #518 (10c, ternary n=13, [Leo2026]): explicit sets of signings over all
2^13 sign vectors (numpy bool arrays), every overlap counted directly, no binomial formula. Written separately from A.
Red controls: QV_RED in {count,V,triple,budget,thresh}. Positive control: the n=8 Hamming matrix covers all 256 signings."""
import os, numpy as np
RED = os.environ.get("QV_RED", ""); rng = np.random.default_rng(518)
TH = 6 if RED == "thresh" else 7
def signs(n):  # all sign vectors as rows of a (2^n, n) +-1 matrix
    return 1 - 2 * ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1)
X13 = signs(13)
def ruled(row, X=X13, th=TH):  # boolean mask of signings x with |<row,x>| >= th
    return np.abs(X @ np.asarray(row)) >= th
bad = []
def chk(name, c, info=""):
    print(("PASS " if c else "FAIL ") + name, info)
    if not c: bad.append(name)
claim_counts = [128, 64, 320, 176, 536, 316, 756] if RED != "count" else [128, 64, 320, 176, 536, 316, 755]
claim_V = [756, 316, 316, 136, 136, 40, 40, 40, 40, 136, 136, 316, 316, 756]
if RED == "V": claim_V[7] = 41
claim_tri = (1 if RED == "triple" else 2, 8, 44)
BUDGET = 8100 if RED == "budget" else 2 ** 13
# counts per support size: every support of size s, 40 random sign patterns each; must be invariant
cs = {}
for s in range(14):
    vals = set()
    for _ in range(40):
        sup = rng.permutation(13)[:s]; row = np.zeros(13, int); row[sup] = rng.choice([-1, 1], s)
        vals.add(int(ruled(row).sum()))
    cs[s] = vals
chk("count invariant under support/signs", all(len(v) == 1 for v in cs.values()))
cnt = [min(cs[s]) for s in range(14)]
chk("counts s<7 zero", all(cnt[s] == 0 for s in range(7)))
chk("counts s=7..13", cnt[7:] == claim_counts, str(cnt[7:]))
PM = max(cnt[:13]); FULL = cnt[13]
# full-row sets: row = sign vector; index full rows by an integer mask m (bit j set -> entry -1)
def frow(m): return 1 - 2 * ((m >> np.arange(13)) & 1)
Bset = {}
def B(m):
    if m not in Bset: Bset[m] = ruled(frow(m))
    return Bset[m]
Vd = []
for d in range(14):
    vals = {int((B(0) & B((1 << d) - 1)).sum())}
    for _ in range(20):  # random pairs at distance d
        a = int(rng.integers(8192)); flip = rng.permutation(13)[:d]; b = a ^ int(sum(1 << int(j) for j in flip))
        vals.add(int((B(a) & B(b)).sum()))
    chk("V(%d) invariant" % d, len(vals) == 1)
    Vd.append(min(vals))
chk("V(d) table", Vd == claim_V, str(Vd))
dist = lambda a, b: bin(a ^ b).count("1")
LIGHT = min(Vd)
# all triples with x = 0: y, z given by masks; reduce by column order to class sizes, but count with the explicit sets
mxL = mx1 = mx3 = 0; m168 = m228 = 10 ** 9; seen = 0
for a in range(14):
    for b in range(14 - a):
        for c in range(14 - a - b):
            # columns: first a in y only, next b in z only, next c in both
            y = sum(1 << j for j in list(range(a)) + list(range(a + b, a + b + c)))
            z = sum(1 << j for j in range(a, a + b + c))
            seen += 1
            vxy, vxz, vyz = Vd[dist(0, y)], Vd[dist(0, z)], Vd[dist(y, z)]
            t = int((B(0) & B(y) & B(z)).sum())
            v = sorted((vxy, vxz, vyz))
            if v == [LIGHT] * 3: mxL = max(mxL, t)
            if v == [LIGHT, LIGHT, 136]: mx1 = max(mx1, t)
            if v == [136] * 3:
                mx3 = max(mx3, t); m228 = min(m228, int((B(0) & (B(y) | B(z))).sum()))
            # each role assignment: new row r, heavy partner p, p light with q; overlap of B(r) with B(p)|B(q)
            for r, p, q in ((0, y, z), (0, z, y), (y, 0, z), (y, z, 0), (z, 0, y), (z, y, 0)):
                if Vd[dist(r, p)] > LIGHT and Vd[dist(p, q)] == LIGHT:
                    m168 = min(m168, int((B(r) & (B(p) | B(q))).sum()))
print("configs", seen, "max triples", (mxL, mx1, mx3), "min168", m168, "min228", m228)
chk("triple bounds", mxL <= claim_tri[0] and mx1 <= claim_tri[1] and mx3 <= claim_tri[2], str((mxL, mx1, mx3)))
chk("shares >= 168", m168 >= 168, str(m168)); chk("shares >= 228", m228 >= 228, str(m228))
# case analysis by explicit accumulation (row by row), not closed forms
worst = 0
for n in range(14):
    tot_rest = sum(PM for _ in range(13 - n))
    if n <= 5:
        worst = max(worst, sum(FULL for _ in range(n)) + tot_rest); continue
    for k in range(2, n + 1):
        u = 0
        for i in range(k):  # Bonferroni: i-th member of L adds |B| - i*light + C(i,2)*maxtriple at most
            u += FULL - i * LIGHT + (i * (i - 1) // 2) * mxL
        for _ in range(n - k): u += FULL - m168
        worst = max(worst, u + tot_rest)
    hv = sorted(set(Vd)); start_big = [v for v in hv if v > 136]
    u = 2 * FULL - min(start_big)
    for _ in range(n - 2): u += FULL - 136
    worst = max(worst, u + tot_rest)
    u = 2 * FULL - 136
    for _ in range(n - 2): u += FULL - m228
    worst = max(worst, u + tot_rest)
print("largest bound", worst, "budget", BUDGET)
chk("every bound < budget", worst < BUDGET)
# positive control: n=8 Hamming [7,4] matrix (column 8 zero) rules out every signing at threshold 5
G = [0b1000110, 0b0100101, 0b0010011, 0b0001111]
code = {0}
for g in G: code |= {c ^ g for c in code}
rows = [c for c in sorted(code) if not (c >> 6) & 1]  # one of each complementary pair -> 8 rows
X8 = signs(8); cov = np.zeros(256, bool)
for c in rows:
    cov |= ruled(np.append(1 - 2 * ((c >> np.arange(7)) & 1), 0), X8, 5)
chk("control: Hamming n=8 covers all 256 signings", len(rows) == 8 and cov.all(), "%d/256" % cov.sum())
print("RESULT B", "PASS" if not bad else "FAIL")
