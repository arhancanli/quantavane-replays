"""PR #709 (1b, Erdos minimum overlap, upper bound) - replay program A.
Method: exact autocorrelation R(k) = sum_i H_i H_{i-k} by number-theoretic transforms (numpy int64)
modulo 6 NTT primes + Chinese remaindering, checked against a 7th prime; then
T(k) = D * P(k) - R(k), P(k) = sum of H_i over the indices i with 0 <= i-k < N (prefix sums).
Never runs or imports any file of the PR. Usage: prog_a.py construction.json NUM DEN DEC | prog_a.py --selftest"""
import sys, json, hashlib, random
from fractions import Fraction
import numpy as np

PRIMES = [998244353, 469762049, 167772161, 754974721, 2013265921, 1811939329, 2113929217]

def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def prim_root(p):
    m, fac, q = p - 1, [], 2
    while q * q <= m:
        if m % q == 0:
            fac.append(q)
            while m % q == 0: m //= q
        q += 1
    if m > 1: fac.append(m)
    for g in range(2, 200):
        if all(pow(g, (p - 1) // f, p) != 1 for f in fac): return g
    raise ValueError(p)

def ntt(a, p, g, inv):
    n = len(a); bits = n.bit_length() - 1
    idx = np.arange(n); rev = np.zeros(n, dtype=np.int64)
    for b in range(bits): rev |= ((idx >> b) & 1) << (bits - 1 - b)
    a = a[rev].copy(); length = 2
    while length <= n:
        wl = pow(g, (p - 1) // length, p)
        if inv: wl = pow(wl, p - 2, p)
        half = length // 2; w = np.empty(half, dtype=np.int64); c = 1
        for j in range(half): w[j] = c; c = c * wl % p
        A = a.reshape(-1, length); u = A[:, :half].copy(); v = A[:, half:] * w % p
        A[:, :half] = (u + v) % p; A[:, half:] = (u - v) % p
        length *= 2
    if inv: a = a * pow(n, p - 2, p) % p
    return a

def autocorr_mod(H, p):
    n = len(H); L = 1
    while L < 2 * n - 1: L *= 2
    g = prim_root(p); assert is_prime(p) and (p - 1) % L == 0
    x = np.zeros(L, dtype=np.int64); y = np.zeros(L, dtype=np.int64)
    x[:n] = [h % p for h in H]; y[:n] = [h % p for h in reversed(H)]
    c = ntt(ntt(x, p, g, False) * ntt(y, p, g, False) % p, p, g, True)
    return c[:2 * n - 1]          # index j <-> shift k = j - (n-1): sum_i H_i H_{i-k}

def all_T(H, D):
    n = len(H); bound = n * D * D
    mods = PRIMES[:6]; M = 1
    for p in mods: M *= p
    assert M > bound, "CRT modulus too small"
    res = [autocorr_mod(H, p) for p in mods]
    chk = autocorr_mod(H, PRIMES[6])
    # Garner-free CRT with Python ints
    coef = []
    for p in mods:
        Mi = M // p; coef.append(Mi * pow(Mi, -1, p))
    R = []
    for j in range(2 * n - 1):
        v = sum(int(r[j]) * c for r, c in zip(res, coef)) % M
        if v % PRIMES[6] != int(chk[j]): raise ArithmeticError("7th-prime check failed")
        R.append(v)
    pre = [0]
    for h in H: pre.append(pre[-1] + h)
    T = []
    for j in range(2 * n - 1):
        k = j - (n - 1); lo, hi = max(0, k), min(n, n + k)
        T.append(D * (pre[hi] - pre[lo]) - R[j])
    return T

def brute_T(H, D):
    n = len(H)
    return [sum(H[i] * (D - H[i - k]) for i in range(max(0, k), min(n, n + k))) for k in range(-(n - 1), n)]

def selftest():
    rnd = random.Random(709); ok = 0
    cases = [(rnd.randint(1, 60), rnd.choice([1, 7, 2**8, 2**64])) for _ in range(150)] + [(2500, 2**64)]
    for n, D in cases:
        H = [rnd.randint(0, D) for _ in range(n)]
        if all_T(H, D) != brute_T(H, D): print("SELFTEST FAIL", n, D); sys.exit(1)
        ok += 1
    print(f"selftest A: {ok}/{len(cases)} random profiles, NTT+CRT T(k) == brute force O(N^2), all shifts")
    print("RESULT A SELFTEST PASS")

def main(path, num, den, dec):
    raw = open(path, 'rb').read(); print("sha256", hashlib.sha256(raw).hexdigest())
    prof = json.loads(raw); n, D, H = prof['N'], prof['D'], prof['H']
    def refuse(why): print("RESULT A REFUSED:", why); sys.exit(1)
    if not (type(n) is int and type(D) is int and n >= 1 and D >= 1 and len(H) == n): refuse("dimensions")
    if any(type(h) is not int or h < 0 or h > D for h in H): refuse("height outside [0, D]")
    if Fraction(2 * sum(H), n * D) != 1: refuse("mass != 1: (2/N) sum H/D = %s" % Fraction(2 * sum(H), n * D))
    print("N", n, "D = 2^%d" % (D.bit_length() - 1) if D & (D - 1) == 0 else D, "shifts", 2 * n - 1, "mass 1 exact")
    T = all_T(H, D); peak = max(T); arg = [j - (n - 1) for j, t in enumerate(T) if t == peak]
    second = max(t for t in T if t != peak)
    for k in arg:
        if sum(H[i] * (D - H[i - k]) for i in range(max(0, k), min(n, n + k))) != peak: refuse("direct resum")
    val = Fraction(2 * peak, n * D * D)
    print("argmax k (T(k)=sum H_i(D-H_{i-k})):", arg, " peak T =", peak)
    print("gap to 2nd largest T value: %.6e (relative)" % ((peak - second) / peak))
    print("exact value", val.numerator, "/", val.denominator, "=", "%.20f" % (val.numerator / val.denominator))
    if val != Fraction(num, den): refuse("value differs from the stated fraction")
    dd = Fraction(dec); ceil18 = -((-val * 10**18) // 1)
    if dd < val: refuse("stated decimal below the exact value")
    print("stated fraction: EQUAL; stated decimal >= value; decimal is the 18-digit ceiling:", Fraction(ceil18, 10**18) == dd)
    print("RESULT A PASS")

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
