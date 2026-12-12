#!/usr/bin/env python3
"""Program B (finite part) for teorth/optimizationproblems#712 (100a). Written without the
checker's tree code. Reads certificate.txt with its own reader and proves, for every block,

   max over all 0/1 assignments x of  sum_rows (row polynomial)(x)  <=  block bound,

by a dense subset-sum (zeta) transform of the multilinear coefficient vector, exact in integers
(coefficients split into 30-bit limbs held in int64 numpy arrays, carries normalised, compared
lexicographically). Blocks with more than 20 variables are split on the top variables, so the
arrays stay at 2^20 entries. Also: every variable is a listed site (< number of points, < depth),
every triangle row is a unit equilateral triangle, every transfer row maps a list onto an
isometric list (all pairwise squared distances equal, exact in Z[sqrt 33]), and the sums
(single coefficients = K, bounds = B, shell weights = G, pair coefficients regrouped by exact
squared distance = shell coefficients) hold. A float cross-check computes real coordinates.

usage: progB_finite.py certificate.txt [red]   (reds as in progA_finite.py, same file order)
"""
import sys, time, math
import numpy as np

K, B, G = 3259431439498837553, 1774026108646060329, 25766807536488664
LB, LIM = 30, 20

def read(path):
    lines = open(path).read().split('\n')
    scale = int(lines[0]); blocks = []; shells = []
    for ln in lines[1:]:
        if not ln: continue
        f = ln.split(' ')
        if f[0] == 'P':
            blocks.append(dict(depth=int(f[1]), sx=int(f[2]), sy=int(f[3]), bound=int(f[4]), pts=[], terms=[], tri=[], move=[]))
        elif f[0] == 'W':
            shells.append(((int(f[1]), int(f[2])), int(f[3])))
        elif f[0] == 'S':
            ids = tuple(int(x) for x in f[2:]); blocks[-1]['terms'].append((ids, int(f[1])))
            if len(ids) == 3: blocks[-1]['tri'].append(ids)
        elif f[0] == 'M':
            code = [ord(c) - ord('A') for c in f[2]]
            assert len(code) % 2 == 0 and min(code) >= 0, 'odd or bad move code'
            h = len(code) // 2; blocks[-1]['move'].append((tuple(code[:h]), tuple(code[h:]), int(f[1])))
        else:
            assert len(f) == 4; blocks[-1]['pts'].append(tuple(int(x) for x in f))
    return scale, blocks, shells

def sq(bl, i, j):
    """exact squared distance * scale, as (rational part, coefficient of sqrt 33)"""
    p, q = bl['pts'][i], bl['pts'][j]
    u = (p[0] - q[0], p[1] - q[1]); v = (p[2] - q[2], p[3] - q[3])
    # (u0 + u1 r)^2 = u0^2 + 33 u1^2 + 2 u0 u1 r, r = sqrt 33
    return (bl['sx'] * (u[0]**2 + 33*u[1]**2) + bl['sy'] * (v[0]**2 + 33*v[1]**2),
            2 * bl['sx'] * u[0] * u[1] + 2 * bl['sy'] * v[0] * v[1])

def limbs(vals, nl):
    out = []
    for k in range(nl):
        out.append(np.array([(v >> (LB*k)) & ((1 << LB) - 1) if k < nl - 1 else v >> (LB*k) for v in vals], dtype=np.int64))
    return out

def zeta(a, L):
    for i in range(L):
        v = a.reshape(-1, 2, 1 << i); v[:, 1, :] += v[:, 0, :]

def block_max(coef, n):
    """exact max over x in {0,1}^n of sum_{m subset of x} coef[m]"""
    masks = np.array(list(coef.keys()), dtype=np.int64); vals = list(coef.values())
    nl = max(2, (max(abs(v) for v in vals).bit_length() + 1) // LB + 2)
    lw = limbs(vals, nl)
    L = min(n, LIM); H = n - L; low = (1 << L) - 1; best = None
    hi = masks >> L; lo = masks & low
    for h in range(1 << H):
        sel = (hi & ~h) == 0
        arrs = []
        for k in range(nl):
            a = np.zeros(1 << L, dtype=np.int64); np.add.at(a, lo[sel], lw[k][sel]); zeta(a, L); arrs.append(a)
        for k in range(nl - 1):                      # normalise carries
            c = arrs[k] >> LB; arrs[k] -= c << LB; arrs[k + 1] += c
        idx = np.arange(1 << L)
        for k in range(nl - 1, -1, -1):             # lexicographic max, top limb first
            m = arrs[k][idx].max(); idx = idx[arrs[k][idx] == m]
        x = int(idx[0]); v = sum(int(arrs[k][x]) << (LB*k) for k in range(nl))
        if best is None or v > best[0]: best = (v, (h << L) | x)
    return best

def main():
    path = sys.argv[1]; red = sys.argv[2] if len(sys.argv) > 2 else ''
    t0 = time.time(); scale, blocks, shells = read(path)
    if red == 'tri':
        bl = blocks[0]; ti = next(k for k, (ids, w) in enumerate(bl['terms']) if len(ids) == 3); ids, w = bl['terms'][ti]
        alt = next(x for x in range(len(bl['pts'])) if x not in ids)
        bl['terms'][ti] = ((ids[0], ids[1], alt), w); bl['tri'][0] = (ids[0], ids[1], alt)
    elif red.startswith('tight'):
        _, b, delta = red.split(':'); blocks[int(b)]['bound'] -= int(delta); blocks[0]['bound'] += int(delta)
    ok = scale > 0
    single = sum(w for bl in blocks for ids, w in bl['terms'] if len(ids) == 1)
    pairs = {}
    for bl in blocks:
        for ids, w in bl['terms']:
            if len(ids) == 2:
                key = sq(bl, *ids); pairs[key] = pairs.get(key, 0) + w
    sh = {}
    for key, w in shells: sh[key] = sh.get(key, 0) + w
    regroup = {k: v for k, v in pairs.items() if v} == {k: v for k, v in sh.items() if v}
    sums = (single == K, sum(bl['bound'] for bl in blocks) == B, sum(w for _, w in shells) == G, regroup)
    print(f'scale={scale} blocks={len(blocks)} shells={len(shells)} distinct pair keys={len(pairs)}; K,B,G,regroup: {sums}')
    ok = ok and all(sums)
    rt = math.sqrt(33)
    for bi, bl in enumerate(blocks):
        t1 = time.time(); n = bl['depth']; npt = len(bl['pts'])
        used = {i for ids, _ in bl['terms'] for i in ids} | {i for s, t, _ in bl['move'] for i in s + t}
        sites = max(used) < min(n, npt)
        tri_ok = all(sq(bl, a, b) == (scale, 0) for (i, j, k) in bl['tri'] for a, b in ((i, j), (j, k), (k, i)))
        # float cross-check of the triangles with real coordinates
        xy = [((p[0] + p[1]*rt) * math.sqrt(bl['sx']/scale), (p[2] + p[3]*rt) * math.sqrt(bl['sy']/scale)) for p in bl['pts']]
        tri_f = max([abs(math.dist(xy[a], xy[b]) - 1) for (i, j, k) in bl['tri'] for a, b in ((i, j), (j, k), (k, i))] or [0])
        iso = all(sq(bl, s[a], s[b]) == sq(bl, t[a], t[b]) for s, t, _ in bl['move'] for a in range(len(s)) for b in range(a + 1, len(s)))
        coef = {}
        def add(ids, w):
            m = 0
            for i in ids: m |= 1 << i
            coef[m] = coef.get(m, 0) + w
        for ids, w in bl['terms']: add(ids, w)
        for s, t, w in bl['move']: add(s, w); add(t, -w)
        coef = {m: v for m, v in coef.items() if v}
        mx, arg = block_max(coef, n)
        good = sites and tri_ok and iso and mx <= bl['bound']
        print(f'block {bi}: n={n} pts={npt} tri={len(bl["tri"])} moves={len(bl["move"])} monomials={len(coef)} sites={sites} '
              f'tri={tri_ok} (float dev {tri_f:.1e}) iso={iso} max={mx} bound={bl["bound"]} slack={bl["bound"]-mx} ({time.time()-t1:.1f} s)', flush=True)
        ok = ok and good
    print(f'RESULT B-finite {"PASS" if ok else "FAIL"} red={red or "none"} {time.time()-t0:.0f} s')

if __name__ == '__main__':
    main()
