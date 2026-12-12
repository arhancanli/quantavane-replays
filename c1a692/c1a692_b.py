#!/usr/bin/env python3
"""Program B (Quantavane, 12 Dec 2026; v2 block-wise, same day): exact autoconvolution by Kronecker substitution in
BASE 10 with the decimal module (libmpdec number-theoretic multiplication). The witness w is cut into blocks of T
entries (env QV_BLOCK, default 2^21). For every pair of blocks j <= l, X_j = sum_i w_{jT+i} 10^(s i) (signed: Pos - Neg
as exact decimals) and Y = X_j * X_l + sum_k H 10^(s k) with H = 5*10^(s-1) > N M^2 >= every |partial c_k|, so every
s-digit slot of Y is (partial c_k) + H with no carries. Slots are read as three 18/18/rest digit chunks (uint64) and
added (weight 1 for j = l, 2 for j < l) at offset (j+l)T into exact base-10^18 limb accumulators with carries after
every product; the added H's are counted per slot and removed exactly at the end. Max / min by an exact lexicographic
order. v1 squared the whole witness in one product (peak above 5 GB; stopped by the lab's memory governor); v2 computes
the same sums block by block (peak about 1.5 GB). Shares no code with program A (no NTT, no primes, no floats in the
decision). Checks kept: direct re-sum at the deciding lag, and sum_k c_k = S^2 over all slots.
usage: prog_b_decimal.py 1a|1d WITNESS.i64le.gz CLAIM_NUM CLAIM_DEN [--bump i d]"""
import sys, os, gzip, hashlib, time
from decimal import Decimal, getcontext, MAX_PREC, MAX_EMAX, MIN_EMIN
from fractions import Fraction
import numpy as np

def main():
    kind, path, cn, cd = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    raw = gzip.open(path, "rb").read(); print("raw sha256", hashlib.sha256(raw).hexdigest(), flush=True)
    w = np.frombuffer(raw, dtype="<i8"); N = len(w); del raw
    if len(sys.argv) > 7 and sys.argv[5] == "--bump":   # red control: entry i plus d
        w = w.copy(); w[int(sys.argv[6])] += int(sys.argv[7]); print("CONTROL bump", sys.argv[6], sys.argv[7])
    if kind == "1a": assert int(w.min()) >= 0
    S = sum(int(t) for t in w)
    M = max(abs(int(w.max())), abs(int(w.min())))
    s = len(str(N * M * M)) + 2                       # slot digits: H = 5*10^(s-1) > N M^2 >= max |c_k|
    assert s > 36
    getcontext().prec = MAX_PREC; getcontext().Emax = MAX_EMAX; getcontext().Emin = MIN_EMIN
    T = int(os.environ.get("QV_BLOCK", str(1 << 21))); nb = -(-N // T)
    t0 = time.time()
    def dec(j):
        b = w[j*T:(j+1)*T]
        pos = "".join(f"{int(t):0{s}d}" if t > 0 else "0"*s for t in b[::-1])
        neg = "".join(f"{-int(t):0{s}d}" if t < 0 else "0"*s for t in b[::-1])
        return Decimal(pos) - Decimal(neg), len(b)
    D = [dec(j) for j in range(nb)]
    L = 2*N - 1
    P = np.uint64(10**18)
    ahi, amid, alo = (np.zeros(L, dtype=np.uint64) for _ in range(3)); cnt = np.zeros(L, dtype=np.int64)
    r = s - 36
    def chunk(a):
        v = np.zeros(len(a), dtype=np.uint64)
        for j in range(a.shape[1]): v = v * np.uint64(10) + a[:, j].astype(np.uint64)
        return v
    for j in range(nb):
        for l in range(j, nb):
            (Xj, nj), (Xl, nl) = D[j], D[l]; Lp = nj + nl - 1
            Y = Xj * Xl + Decimal(("5" + "0"*(s-1)) * Lp)
            ys = format(Y, "f"); del Y
            assert len(ys) <= s * Lp and len(ys) > s * (Lp-1)
            ys = ys.rjust(s * Lp, "0")
            dig = (np.frombuffer(ys.encode(), dtype=np.uint8).reshape(Lp, s) - 48)[::-1]; del ys
            hi, mid, lo = chunk(dig[:, :r]), chunk(dig[:, r:r+18]), chunk(dig[:, r+18:]); del dig
            g = np.uint64(1 if j == l else 2); o = (j + l) * T
            alo[o:o+Lp] += lo * g; amid[o:o+Lp] += mid * g; ahi[o:o+Lp] += hi * g; cnt[o:o+Lp] += int(g)
            c = alo // P; alo -= c * P; amid += c
            c = amid // P; amid -= c * P; ahi += c
    print(f"N={N} S={S} slot={s} blocks={nb}x{T} products={nb*(nb+1)//2} mult {time.time()-t0:.0f}s", flush=True)
    H = 5 * 10**(s-1); hH = 5 * 10**(s-37)              # H = hH * 10^36: only the top limb
    cm = int(cnt.max()); assert int(cnt.min()) >= 1
    ahi += (np.int64(cm) - cnt).astype(np.uint64) * np.uint64(hH)   # every slot now holds c_k + cm*H >= 0
    G = cm * H
    order = np.lexsort((alo, amid, ahi))
    def val(i): return int(ahi[i]) * 10**36 + int(amid[i]) * 10**18 + int(alo[i])
    kmax, kmin = int(order[-1]), int(order[0])
    cmax, cmin = val(kmax) - G, val(kmin) - G
    if kind == "1a" or cmax >= -cmin: key, k_star, v = cmax, kmax, cmax
    else: key, k_star, v = -cmin, kmin, cmin
    if kind == "1a": key = cmax; k_star = kmax; v = cmax
    wl = w.tolist()
    direct = sum(wl[i]*wl[k_star-i] for i in range(max(0, k_star-N+1), min(N-1, k_star)+1))
    assert direct == v, "direct re-sum disagrees"
    tot = sum(int(x) for x in ahi) * 10**36 + sum(int(x) for x in amid) * 10**18 + sum(int(x) for x in alo) - G * L
    assert tot == S * S, "sum of c_k != S^2"
    B = Fraction(2*N*key, S*S); C = Fraction(cn, cd)
    print(f"deciding_lag={k_star} c={v} max={key} cmin={cmin}")
    print(f"bound = {B.numerator}/{B.denominator} = {float(B):.18f}")
    print(f"RESULT B {kind}: N={N} S={S} lag={k_star} max={key} sum_ck=S^2 bound_equals_claim={B == C} bound<=claim={B <= C}")
main()
