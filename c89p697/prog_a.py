"""PR #697 (89a) replay, program A (Quantavane, our own code, 12 Dec 2026).

Monochromatic K4 numerator N = sum_{x1..x4} w w w w (prod_6 P + prod_6 (D-P)) of the weighted step graphon in
cert_c89a_k4_ub.json.gz, by the 64-term expansion P = Kc + Phi (Kc = coarse value on non-neighbour coarse pairs,
diagonal included; Phi = F blocks on neighbour pairs; disjoint supports). The 64 labelled Phi-edge sets fall into 11
isomorphism types (multiplicities 1,6,12,4,3,12,4,3,12,6,1); each type has its own hand-derived contraction below.
Arithmetic: float64 numpy modulo primes p < 2^21 (every sum has < 2^11 terms below 2^42, so it is exact), 13 primes
combined by CRT (product > 2 * 2^261) plus 2 check primes.  Blue = same routine with Cc -> 1-Cc, F -> D-F.
usage: prog_a.py CERT(.json or .json.gz) [--primes k]   (k < 15: residues only, compared with the claim mod p)
"""
import gzip, json, sys, time, itertools
from fractions import Fraction
import numpy as np

def isprime(x):
    if x < 2: return False
    i = 2
    while i * i <= x:
        if x % i == 0: return False
        i += 1
    return True

def primes_below(lim, k):
    out, x = [], lim - 1
    while len(out) < k:
        if isprime(x): out.append(x)
        x -= 1
    return out

def load(path):
    raw = open(path, 'rb').read()
    if path.endswith('.gz'): raw = gzip.decompress(raw)
    return json.loads(raw)

def count_mod(c, p, colour):
    n, K, q, D = c['n'], c['K'], c['q'], c['D']
    nbarr = np.array(c['nb'], dtype=np.int64)
    Cc = np.array(c['Cc_r'], dtype=np.int64)
    Wint = np.array(c['W_q'], dtype=np.int64)
    Fint = c['_F']
    isnb = np.zeros((n, n), dtype=bool)
    kidx = -np.ones((n, n), dtype=np.int64)
    for a in range(n):
        for k in range(K):
            isnb[a, nbarr[a, k]] = True; kidx[a, nbarr[a, k]] = k
    Kint = D * (Cc if colour == 0 else 1 - Cc)
    Kint[isnb] = 0
    Fc = Fint if colour == 0 else D - Fint
    f = np.float64
    Kc = (Kint % p).astype(f); Fm = (Fc % p).astype(f); Wm = (Wint % p).astype(f)
    om = (Wint.sum(1) % p).astype(f)
    mul = lambda x, y: np.mod(x * y, p)
    def mm(x, y):
        inner = x.shape[-1]
        if inner <= 2048: return np.mod(np.matmul(x, y), p)
        acc = None
        for c0 in range(0, inner, 2048):
            t = np.mod(np.matmul(x[..., c0:c0 + 2048], y[..., c0:c0 + 2048, :]), p)
            acc = t if acc is None else np.mod(acc + t, p)
        return acc
    ssum = lambda x: int(np.mod(np.sum(x), p))   # x reduced, fewer than 2^32 entries
    T = {}
    # empty: sum_a om_a tr((diag(om o Kc[a]) Kc)^3)
    xa = mul(om[None, :], Kc)                         # (n,n) rows a
    M = mul(xa[:, :, None], Kc[None, :, :])           # M_a[b,c] = x_a[b] Kc[b,c]
    M2 = mm(M, M)
    tr = np.mod(np.sum(mul(M2, M.transpose(0, 2, 1)), axis=(1, 2)), p)
    T['empty'] = ssum(mul(om, tr))
    # R[a,k] = F_{a,nb[a][k]} @ w_{nb[a][k]}  (vector on a's fine vertices)
    R = np.mod(np.matmul(Fm, Wm[nbarr][..., None])[..., 0], p)
    g = np.mod(np.sum(mul(R, Wm[:, None, :]), axis=2), p)          # g[a,k] = w_a^T F_ab w_b
    # edge: g_ab * sum_{c,d} om_c om_d K_ac K_bc K_ad K_bd K_cd
    Y = mul(mul(Kc[:, None, :], Kc[nbarr]), om[None, None, :]).reshape(n * K, n)
    h = np.mod(np.sum(mul(mm(Y, Kc), Y), axis=1), p)
    T['edge'] = ssum(mul(g.ravel(), h))
    # P3 (centre b, ends nb[b][i], nb[b][j], free d)
    Lw = mul(R, Wm[:, None, :])
    Fmb = mm(Lw, R.transpose(0, 2, 1))
    KK = Kc[nbarr[:, :, None], nbarr[:, None, :]]
    xb = mul(om[None, :], Kc)
    Kn = Kc[nbarr]
    Zb = mm(mul(Kn, xb[:, None, :]), Kn.transpose(0, 2, 1))
    T['P3'] = ssum(mul(mul(Fmb, KK), Zb))
    # star (centre b, leaves nb[b][i,j,l])
    E3 = mul(mul(R[:, :, None, :], R[:, None, :, :]), Wm[:, None, None, :]).reshape(n, K * K, q)
    T3 = mm(E3, R.transpose(0, 2, 1)).reshape(n, K, K, K)
    K3 = mul(mul(KK[:, :, :, None], KK[:, :, None, :]), KK[:, None, :, :])
    T['star'] = ssum(mul(T3, K3))
    # labelled triangles (a,b,c): triangle type (free d) and paw (pendant d at c)
    tl = [(a, k1, nbarr[a, k1], k2, nbarr[nbarr[a, k1], k2], kidx[a, nbarr[nbarr[a, k1], k2]])
          for a in range(n) for k1 in range(K) for k2 in range(K) if kidx[a, nbarr[nbarr[a, k1], k2]] >= 0]
    T['tri'] = T['paw'] = 0
    for c0 in range(0, len(tl), 2000):
        ch = np.array(tl[c0:c0 + 2000], dtype=np.int64)
        ta, k1, tb, k2, tc, k3 = ch.T
        X = mm(mul(mul(Wm[ta][:, :, None], Fm[ta, k1]), Wm[tb][:, None, :]), Fm[tb, k2])   # [s,r] a-fine, c-fine
        tau = mul(Wm[tc], np.mod(np.sum(mul(X, Fm[ta, k3]), axis=1), p))
        val = np.mod(np.sum(tau, axis=1), p)
        z = np.mod(np.sum(mul(mul(mul(Kc[ta], Kc[tb]), Kc[tc]), om[None, :]), axis=1), p)
        T['tri'] = (T['tri'] + ssum(mul(val, z))) % p
        pv = np.mod(np.matmul(R[tc], tau[:, :, None])[..., 0], p)                       # (T,K)
        dK = nbarr[tc]
        T['paw'] = (T['paw'] + ssum(mul(pv, mul(Kc[ta[:, None], dK], Kc[tb[:, None], dK])))) % p
    # 2K2: edges (a,b), (c,d); Kc on ac, ad, bc, bd
    PA = np.repeat(np.arange(n), K); PB = nbarr.ravel(); PK = np.tile(np.arange(K), n)
    S = mul(mul(Kc[np.ix_(PA, PA)], Kc[np.ix_(PA, PB)]), mul(Kc[np.ix_(PB, PA)], Kc[np.ix_(PB, PB)]))
    gv = g.ravel()
    T['2K2'] = ssum(mul(gv, mm(S, gv[:, None])[:, 0]))
    del S
    # P4 a-b-c-d (Kc on ac, bd, ad), middle pair (b,c)
    Mp = mm(mm(Lw[PA], Fm[PA, PK]), Lw[PB].transpose(0, 2, 1))
    KAC = Kc[nbarr[PA], PB[:, None]]; KBD = Kc[PA[:, None], nbarr[PB]]
    KAD = Kc[nbarr[PA][:, :, None], nbarr[PB][:, None, :]]
    T['P4'] = ssum(mul(mul(Mp, KAC[:, :, None]), mul(KBD[:, None, :], KAD)))
    # C4 a-b-c-d-a (Kc on ac, bd): path matrices F_ab W_b F_bc grouped by (a,c)
    tot = 0
    for a in range(n):
        A_ = mul(Fm[a], Wm[nbarr[a]][:, None, :])
        Pm = mm(A_[:, None], Fm[nbarr[a]])                     # (K,K,q,q) via b=nb[a][i], c=nb[b][j]
        cs = nbarr[nbarr[a]]
        for cv in np.unique(cs):
            ii, jj = np.nonzero(cs == cv)
            Ms = Pm[ii, jj].reshape(len(ii), q * q)
            ww = mul(Wm[a][:, None], Wm[cv][None, :]).ravel()
            G = mm(mul(Ms, ww[None, :]), Ms.T)
            bl = nbarr[a][ii]
            tot = (tot + int(Kc[a, cv]) * ssum(mul(G, Kc[np.ix_(bl, bl)]))) % p
    T['C4'] = tot
    # K4-e: shared edge (b,d), apexes a, c in nb(b) and nb(d); Kc on ac
    tot = 0
    for b in range(n):
        for k in range(K):
            d = nbarr[b, k]
            C = [a for a in nbarr[b] if kidx[a, d] >= 0]
            if not C: continue
            C = np.array(C, dtype=np.int64)
            H = mm(mul(Fm[b, kidx[b, C]], Wm[C][:, None, :]), Fm[C, kidx[C, d]]).reshape(len(C), q * q)
            Om = mul(mul(Wm[b][:, None], Fm[b, k]), Wm[d][None, :]).ravel()
            G = mm(mul(H, Om[None, :]), H.T)
            tot = (tot + ssum(mul(G, Kc[np.ix_(C, C)]))) % p
    T['K4e'] = tot
    # K4: unordered sets times 24
    tot = 0
    for a in range(n):
        for b, cc, d in itertools.combinations(sorted(x for x in nbarr[a] if x > a), 3):
            if not (isnb[b, cc] and isnb[b, d] and isnb[cc, d]): continue
            Ub = mul(Fm[a, kidx[a, b]], Wm[b][None, :]); Uc = mul(Fm[a, kidx[a, cc]], Wm[cc][None, :])
            Ud = mul(Fm[a, kidx[a, d]], Wm[d][None, :])
            Fbc, Fcd, Fbd = Fm[b, kidx[b, cc]], Fm[cc, kidx[cc, d]], Fm[b, kidx[b, d]]
            A1 = mul(mul(Ub[:, :, None], Fbc[None, :, :]), Uc[:, None, :])     # [sa,sb,sc]
            A2 = mm(A1, Fcd)                                                     # [sa,sb,sd]
            v = np.mod(np.sum(mul(mul(A2, Ud[:, None, :]), Fbd[None, :, :]), axis=(1, 2)), p)
            tot = (tot + 24 * ssum(mul(Wm[a], v))) % p
    T['K4'] = tot
    mult = {'empty': 1, 'edge': 6, 'P3': 12, 'tri': 4, '2K2': 3, 'P4': 12, 'star': 4, 'C4': 3, 'paw': 12, 'K4e': 6, 'K4': 1}
    assert sum(mult.values()) == 64
    return sum(mult[t] * T[t] for t in mult) % p

def schema_violations(c):
    n, K, D = c['n'], c['K'], c['D']
    nb = np.array(c['nb']); Cc = np.array(c['Cc_r']); F = c['_F']; W = np.array(c['W_q'])
    bad = int(np.sum((Cc != 0) & (Cc != 1))) + int(np.sum(Cc != Cc.T)) + int(np.sum(W < 1))
    bad += int(np.sum((F < 0) | (F > D)))
    for a in range(n):
        if len(set(nb[a].tolist())) != K or a in nb[a]: bad += 1
        for k in range(K):
            b = int(nb[a, k]); r = np.nonzero(nb[b] == a)[0]
            if len(r) != 1: bad += 1; continue
            bad += int(np.sum(F[a, k] != F[b, r[0]].T))
    return bad

def main():
    path = sys.argv[1]
    k = int(sys.argv[sys.argv.index('--primes') + 1]) if '--primes' in sys.argv else 15
    t0 = time.time()
    c = load(path)
    c['_F'] = np.array(c['F_q'], dtype=np.int64); del c['F_q']
    bad = schema_violations(c)
    print("A schema violations", bad, flush=True)
    if bad:
        print("RESULT A FAIL (schema)"); sys.exit(1)
    Wtot = sum(map(sum, c['W_q'])); den_all = Wtot ** 4 * c['D'] ** 6
    if 'claimed_c4_num' in c:
        cl = Fraction(int(c['claimed_c4_num']), int(c['claimed_c4_den'])) * den_all
        assert cl.denominator == 1, "claim * Wtot^4 D^6 is not an integer"
        target = cl.numerator; what = 'claimed fraction'
    else:
        target = int(c['brute_num']); what = 'brute-force numerator'
    ps = primes_below(1 << 21, 15)[:k]
    res = []
    for p in ps:
        r = (count_mod(c, p, 0) + count_mod(c, p, 1)) % p
        res.append(r)
        print(f"A p={p} N mod p={r} target mod p={target % p} {'ok' if r == target % p else 'MISMATCH'}  ({time.time()-t0:.0f}s)", flush=True)
    ok = all(r == target % p for r, p in zip(res, ps))
    if k == 15:
        Mo, N = 1, 0
        for r, p in zip(res[:13], ps[:13]):
            N += Mo * ((r - N) * pow(Mo, -1, p) % p); Mo *= p
        assert Mo > 2 * 2 ** 261
        ok = ok and N == target
        f = Fraction(N, den_all)
        print(f"A N = {N}\nA c4 = {f.numerator}/{f.denominator}\nA c4 ~ {f.numerator * 10**20 // f.denominator}e-20")
        print(f"A N equals {what}: {N == target}; check primes {ps[13]},{ps[14]}: {res[13:]}")
        if 'claimed_c4_num' in c:
            print("A c4 < 0.0301388301229196:", f < Fraction(301388301229196, 10 ** 16))
            ok = ok and f < Fraction(301388301229196, 10 ** 16)
    print(f"RESULT A {'PASS' if ok else 'FAIL'} ({len(ps)} primes, {time.time()-t0:.0f}s)")
    sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main()
