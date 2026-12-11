#!/usr/bin/env python3
"""Program A (D4, 12 Dec 2026): exact check of the 54-point family of PR #680 (Sparks, 49a), written from the
README's description of the representation and from Roehrig's c49.json 'representation' field only. verify.cjs was
neither read nor run.  Usage: python3 -I family_a.py BASE_C49_JSON DELTA_JSON [--control NAME]
Family = union over products P of L_P x R_P; a half is a union of boxes [m,i,j] = {m} x D[i] x D[j] on three
disjoint coordinate blocks (core: 10-bit K5-edge mask, left uses bits 0,4..9, right bits 1,4..9; two 10-bit pendants).
Checked exhaustively: (1) Sperner: no X proper subset of Y, and no member twice (boxes/products pairwise disjoint);
(2) no three pairwise distinct members with equal pairwise intersections (3-sunflower). Method: per coordinate block,
the achievable relations of a pair (eq / proper sub / proper sup) and the achievable separation patterns of an
IE triple (bit0: 1!=2, bit1: 1!=3, bit2: 2!=3); blocks are independent inside a box and the halves inside a product,
so patterns combine by OR and the union over boxes is exact. Then counts by port bits (left core bit 0, right bit 1).
"""
import itertools, json, sys
import numpy as np
base, delta = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
CONTROL = sys.argv[sys.argv.index("--control") + 1] if "--control" in sys.argv else ""
D = [list(f) for f in base["pendant_families"]]
prods = [p for k, p in enumerate(base["products"]) if k not in set(delta["remove"])] + list(delta["add"])
assert len(set(delta["remove"])) == 31 and len(delta["add"]) == 30 and len(prods) == 458, len(prods)
if CONTROL == "dup":          # red: a product repeated
    prods.append(prods[7])
if CONTROL == "pendant":      # red: a pendant family gets a member containing another member
    x = D[1][0]; fr = 1023 & ~x; y = x | (fr & -fr); assert y not in D[1]; D[1] = D[1] + [y]
if CONTROL == "core":         # red: a left box with core 0 added to product 0 (contained in many members)
    prods[0] = [prods[0][0] + [[0, 0, 0]], prods[0][1]]
for f in D:
    assert len(set(f)) == len(f) and all(0 <= x < 1024 for x in f)
for P in prods:
    for b in P[0]: assert b[0] & 0b1110 == 0, b
    for b in P[1]: assert b[0] & 0b1101 == 0, b
EQ, SUB, SUP = 1, 2, 4
def rel_pair(A, B):
    r = 0
    for x in A:
        for y in B:
            if x == y: r |= EQ
            elif x & y == x: r |= SUB
            elif x & y == y: r |= SUP
    return r
def pat_triple(A, B, C):
    """bitmask over the 8 separation patterns achievable by x in A, y in B, z in C with IE (z & (x|y) == x & y)."""
    out = 0
    Cs = np.array(C, dtype=np.int64)
    for x in A:
        for y in B:
            u, v = x | y, x & y
            zs = Cs[(Cs & u) == v]
            for z in set(zs.tolist()):
                p = (x != y) | ((x != z) << 1) | ((y != z) << 2)
                out |= 1 << p
    return out
# OR-combination of two pattern sets (8-bit masks over patterns)
ORT = np.zeros((256, 256), dtype=np.int64)
for s in range(256):
    for t in range(256):
        r = 0
        for a in range(8):
            if s >> a & 1:
                for b in range(8):
                    if t >> b & 1: r |= 1 << (a | b)
        ORT[s, t] = r
def rel_comb(r1, r2):  # pair relations of a product of two independent coordinate sets
    r = 0
    if r1 & EQ and r2 & EQ: r |= EQ
    if (r1 & (EQ | SUB)) and (r2 & (EQ | SUB)) and ((r1 & SUB) or (r2 & SUB)): r |= SUB
    if (r1 & (EQ | SUP)) and (r2 & (EQ | SUP)) and ((r1 & SUP) or (r2 & SUP)): r |= SUP
    return r
bad = []
side_out = []
for side in (0, 1):
    labels = sorted({tuple(b) for P in prods for b in P[side]})
    idx = {b: k for k, b in enumerate(labels)}
    n = len(labels)
    comps = [lambda b: [b[0]], lambda b: D[b[1]], lambda b: D[b[2]]]
    RP, PT = {}, {}
    def crel(c, A, B):
        key = (c, tuple(A), tuple(B))
        if key not in RP: RP[key] = rel_pair(A, B)
        return RP[key]
    def cpat(c, A, B, C):
        key = (c, tuple(A), tuple(B), tuple(C))
        if key not in PT: PT[key] = pat_triple(A, B, C)
        return PT[key]
    BR = np.zeros((n, n), dtype=np.int64)
    for a, b in itertools.product(range(n), repeat=2):
        r = EQ | SUB | SUP
        r = crel(0, comps[0](labels[a]), comps[0](labels[b]))
        for c in (1, 2): r = rel_comb(r, crel(c, comps[c](labels[a]), comps[c](labels[b])))
        BR[a, b] = r
    BP = np.zeros((n, n, n), dtype=np.int64)
    for a, b, c in itertools.product(range(n), repeat=3):
        s = 1
        for k in range(3):
            s = ORT[s, cpat(k, comps[k](labels[a]), comps[k](labels[b]), comps[k](labels[c]))]
            if s == 0: break
        BP[a, b, c] = s
    # boxes inside one half must be pairwise disjoint (distinct boxes never share a member)
    for P in prods:
        h = [idx[tuple(b)] for b in P[side]]
        assert len(set(h)) == len(h)
        for a, b in itertools.permutations(h, 2):
            if BR[a, b] & EQ: bad.append(("half overlap", side, a, b))
    MEM = np.zeros((len(prods), n), dtype=bool)
    for k, P in enumerate(prods):
        for b in P[side]: MEM[k, idx[tuple(b)]] = True
    side_out.append((labels, BR, BP, MEM))
    print(f"side {side}: {n} box labels, {len(RP)} block pair relations, {len(PT)} block triple pattern sets", flush=True)
(labL, BRL, BPL, ML), (labR, BRR, BPR, MR) = side_out
NP = len(prods)
def half_rel(BRs, M, p, q):
    X, Y = np.nonzero(M[p])[0], np.nonzero(M[q])[0]
    return int(np.bitwise_or.reduce(BRs[np.ix_(X, Y)].ravel()))
npairs = 0
for p in range(NP):
    for q in range(p, NP):
        rl, rr = half_rel(BRL, ML, p, q), half_rel(BRR, MR, p, q)
        r = rel_comb(rl, rr); npairs += 1
        if r & (SUB | SUP): bad.append(("containment", p, q))
        if p != q and r & EQ: bad.append(("shared member", p, q))
print(f"pairs checked {npairs}, violations so far {len(bad)}", flush=True)
# triples: for each p<=q, vector over boxes c of OR_{a in L_p, b in L_q} BP[a,b,c], then per product r
bits = np.array([1 << k for k in range(8)], dtype=np.int64)
seven = np.array([[1 if any((s >> a & 1) and (t >> b & 1) and (a | b) == 7 for a in range(8) for b in range(8)) else 0
                   for t in range(256)] for s in range(256)], dtype=bool)
ntri = 0
for p in range(NP):
    for q in range(p, NP):
        vL = np.bitwise_or.reduce(BPL[np.ix_(np.nonzero(ML[p])[0], np.nonzero(ML[q])[0])].reshape(-1, BPL.shape[2]), axis=0)
        vR = np.bitwise_or.reduce(BPR[np.ix_(np.nonzero(MR[p])[0], np.nonzero(MR[q])[0])].reshape(-1, BPR.shape[2]), axis=0)
        bL = ((vL[:, None] & bits[None, :]) > 0).astype(np.int64)          # labels x 8
        bR = ((vR[:, None] & bits[None, :]) > 0).astype(np.int64)
        sL = ((ML[q:].astype(np.int64) @ bL) > 0) @ bits                    # pattern set per product r >= q
        sR = ((MR[q:].astype(np.int64) @ bR) > 0) @ bits
        hit = seven[sL, sR]
        ntri += len(hit)
        for r in np.nonzero(hit)[0]: bad.append(("sunflower", p, q, q + int(r)))
print(f"product triples checked {ntri}, violations {len(bad)}", flush=True)
# counts by port bits
cnt = {(a, b): 0 for a in (0, 1) for b in (0, 1)}
for P in prods:
    for lb in P[0]:
        for rb in P[1]:
            cnt[lb[0] & 1, rb[0] >> 1 & 1] += len(D[lb[1]]) * len(D[lb[2]]) * len(D[rb[1]]) * len(D[rb[2]])
c4 = [cnt[0, 0], cnt[0, 1], cnt[1, 0], cnt[1, 1]]
print("counts 00,01,10,11 =", c4, "sum", sum(c4), "stated", delta["counts"], "match", c4 == list(delta["counts"]))
for v in bad[:5]: print("VIOLATION", v)
ok = not bad and c4 == list(delta["counts"])
print(f"RESULT A{(' control ' + CONTROL) if CONTROL else ''}: products={NP} pairs={npairs} triples={ntri} violations={len(bad)} counts={c4} {'PASS' if ok else 'REFUSED'}")
