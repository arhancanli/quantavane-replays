#!/usr/bin/env python3
"""Program A (Quantavane, 12 Dec 2026): exact autoconvolution c = w*w of a step-function witness by a numpy
number-theoretic transform modulo 4 primes p = c*2^k+1 < 2^32 (found and Miller-Rabin-checked at run time),
Garner mixed-radix reconstruction, exact max (1a: max c_k, all w >= 0 checked; 1d: max |c_k|), O(N) re-sum at the
deciding lag with Python ints, bound = 2N*max/S^2 as a reduced fraction, compared with the claimed fraction.
Written from the constant definitions (Tao's optimizationproblems 1a/1d), not from the claimant's verifiers.
v2 (same day): same mathematics with a smaller memory peak (residues kept as uint32, Garner done in slices, exact
CRT in Python integers for the candidates); v1 was stopped by the lab's memory governor at about 4.4 GB.
usage: prog_a_ntt.py 1a|1d WITNESS.i64le.gz CLAIM_NUM CLAIM_DEN [--bump i d]"""
import sys, gzip, hashlib, time
from fractions import Fraction
import numpy as np

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def factor_small(n):
    f, d = set(), 2
    while d*d <= n:
        while n % d == 0: f.add(d); n //= d
        d += 1
    if n > 1: f.add(n)
    return f

def primitive_root(p):
    fs = factor_small(p-1)
    for g in range(2, 1000):
        if all(pow(g, (p-1)//q, p) != 1 for q in fs): return g
    raise SystemExit("no root")

def twiddles(root, h, p):
    t = np.ones(1, dtype=np.uint64)
    while len(t) < h:
        m = np.uint64(pow(root, len(t), p))
        t = np.concatenate([t, t * m % np.uint64(p)])
    return t[:h]

def ntt_square(a, p, logn):
    n = 1 << logn; P = np.uint64(p)
    g = primitive_root(p); w = pow(g, (p-1) >> logn, p); wi = pow(w, p-2, p)
    x = np.zeros(n, dtype=np.uint64); x[:len(a)] = a
    h = n >> 1
    while h >= 1:                       # DIF, natural -> bit-reversed
        y = x.reshape(-1, 2*h); u = y[:, :h].copy(); v = y[:, h:]
        tw = twiddles(pow(w, n // (2*h), p), h, p)
        y[:, :h] = (u + v) % P
        y[:, h:] = (u + P - v) % P * tw % P
        h >>= 1
    x = x * x % P
    h = 1
    while h < n:                        # DIT, bit-reversed -> natural
        y = x.reshape(-1, 2*h); u = y[:, :h].copy()
        tw = twiddles(pow(wi, n // (2*h), p), h, p)
        v = y[:, h:] * tw % P
        y[:, :h] = (u + v) % P
        y[:, h:] = (u + P - v) % P
        h <<= 1
    return x * np.uint64(pow(n, p-2, p)) % P

def main():
    kind, path, cn, cd = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    raw = gzip.open(path, "rb").read()
    print("raw sha256", hashlib.sha256(raw).hexdigest(), flush=True)
    w = np.frombuffer(raw, dtype="<i8"); N = len(w); del raw
    if len(sys.argv) > 7 and sys.argv[5] == "--bump":   # red control: entry i plus d
        w = w.copy(); w[int(sys.argv[6])] += int(sys.argv[7]); print("CONTROL bump", sys.argv[6], sys.argv[7])
    if kind == "1a": assert int(w.min()) >= 0, "negative entry in a 1a witness"
    S = sum(int(t) for t in w); assert S > 0
    M = max(abs(int(w.max())), abs(int(w.min())))
    bound = sum(int(t) * int(t) for t in w)     # |c_k| <= sum w_i^2 (Cauchy-Schwarz)
    L = 2*N - 1; logn = (L-1).bit_length(); n = 1 << logn
    primes = []
    c = ((1 << 32) - 1) >> logn
    Pp = 1
    while c > 0 and Pp <= 2*bound + 1:
        p = c * (1 << logn) + 1
        if p < (1 << 32) and is_prime(p): primes.append(p); Pp *= p
        c -= 1
    assert Pp > 2*bound + 1, "moduli too small"
    print(f"N={N} S={S} max|w|={M} primes={primes}", flush=True)
    res = []                                        # residues kept as uint32 (every p < 2^32)
    for p in primes:
        t0 = time.time()
        a = (w % np.int64(p)).astype(np.uint64)     # numpy % on int64 is floor mod: every entry in [0, p)
        res.append(ntt_square(a, p, logn)[:L].astype(np.uint32)); del a
        print(f"  prime {p} done {time.time()-t0:.0f}s", flush=True)
    U = np.uint64; K = len(primes)
    pre = [1]
    for p in primes: pre.append(pre[-1] * p)
    target = np.empty(L, dtype=float)
    B0 = 1 << 22                                    # Garner mixed radix + float value, slice by slice
    for a0 in range(0, L, B0):
        sl = slice(a0, min(L, a0 + B0)); dg = [res[0][sl].astype(U)]
        for j in range(1, K):
            pj = primes[j]; acc = dg[j-1] % U(pj)
            for i in range(j-2, -1, -1): acc = (dg[i] % U(pj) + U(primes[i] % pj) * acc % U(pj)) % U(pj)
            dg.append((res[j][sl].astype(U) + U(pj) - acc) % U(pj) * U(pow(pre[j], -1, pj)) % U(pj))
        Xf = dg[K-1].astype(float)
        for i in range(K-2, -1, -1): Xf = dg[i].astype(float) + primes[i] * Xf
        cf = np.where(Xf > Pp/2, Xf - float(Pp), Xf)
        target[sl] = cf if kind == "1a" else np.abs(cf)
    del dg, Xf, cf
    mx = target.max(); tol = 1e-9 * max(mx, 1.0) + 2.0**80
    tol = max(tol, float(Pp) * 2.0**-45)
    cand = np.nonzero(target >= mx - tol)[0]; del target
    def exact(i):                                   # exact CRT in Python integers, symmetric range
        X = 0
        for j, p in enumerate(primes):
            Mj = Pp // p; X += int(res[j][i]) * Mj * pow(Mj % p, -1, p)
        X %= Pp
        return X if X <= Pp//2 else X - Pp
    best = None
    for i in cand:
        v = exact(int(i)); key = v if kind == "1a" else abs(v)
        if best is None or key > best[0]: best = (key, int(i), v)
    del res
    key, k_star, v = best
    wl = w.tolist()
    direct = sum(wl[i]*wl[k_star-i] for i in range(max(0, k_star-N+1), min(N-1, k_star)+1))
    assert direct == v, "direct re-sum disagrees"
    B = Fraction(2*N*key, S*S); C = Fraction(cn, cd)
    print(f"candidates={len(cand)} deciding_lag={k_star} c={v} max={key}")
    print(f"bound = {B.numerator}/{B.denominator} = {float(B):.18f}")
    print(f"RESULT A {kind}: N={N} S={S} lag={k_star} max={key} bound_equals_claim={B == C} bound<=claim={B <= C}")
main()
