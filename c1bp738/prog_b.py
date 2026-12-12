"""PR #709 (1b) - replay program B (written separately from A; pure Python, no numpy).
Method: cross-correlation C(k) = sum_i H_i G_{i-k}, G = D - H, by one big-integer product (Kronecker
substitution through hexadecimal slots of 160 bits); every coefficient < N*D^2 < 2^160 is asserted.
Self-test also checks the reduction 'sup over real x = max over grid shifts' on small profiles by exact
Fraction integration of the overlap at random real shifts.
Usage: prog_b.py construction.json NUM DEN DEC | prog_b.py --selftest"""
import sys, json, hashlib, random
from fractions import Fraction

SLOT = 40  # hex digits = 160 bits

def corr(H, D):
    n = len(H); G = [D - h for h in H]
    assert n * D * D < 16 ** SLOT
    X = int(''.join(format(h, '0%dx' % SLOT) for h in reversed(H)) or '0', 16)          # slot i = H_i
    Y = int(''.join(format(g, '0%dx' % SLOT) for g in G) or '0', 16)                    # slot j = G_{n-1-j}
    Z = format(X * Y, 'x'); Z = Z.zfill(SLOT * (2 * n - 1))
    assert len(Z) == SLOT * (2 * n - 1)
    co = [int(Z[len(Z) - SLOT * (s + 1): len(Z) - SLOT * s], 16) for s in range(2 * n - 1)]
    # slot s = sum_{i + (n-1-m) = s} H_i G_m  ->  m = i - k with k = s - (n-1)
    return {s - (n - 1): co[s] for s in range(2 * n - 1)}

def overlap_exact(H, D, x):
    """integral over [-1,1] of f(t) g(t+x) dt, f = H_i/D on cell i of [-1,1], g = 1-f on [-1,1], 0 outside."""
    n = len(H); h = Fraction(2, n); tot = Fraction(0)
    for i in range(n):
        a0, a1 = -1 + i * h, -1 + (i + 1) * h
        for j in range(n):
            b0, b1 = -1 + j * h - x, -1 + (j + 1) * h - x
            L = min(a1, b1) - max(a0, b0)
            if L > 0: tot += Fraction(H[i], D) * Fraction(D - H[j], D) * L
    return tot

def selftest():
    rnd = random.Random(7091); ok = 0
    for _ in range(150):
        n = rnd.randint(1, 60); D = rnd.choice([1, 5, 2**8, 2**64]); H = [rnd.randint(0, D) for _ in range(n)]
        C = corr(H, D)
        for k in range(-(n - 1), n):
            if C[k] != sum(H[i] * (D - H[i - k]) for i in range(n) if 0 <= i - k < n): print("SELFTEST FAIL"); sys.exit(1)
        ok += 1
    cont = 0
    for _ in range(40):
        n = rnd.randint(1, 9); D = rnd.choice([3, 16]); H = [rnd.randint(0, D) for _ in range(n)]
        C = corr(H, D); best = max(Fraction(2 * c, n * D * D) for c in C.values())
        for _ in range(6):
            x = Fraction(rnd.randint(-4000, 4000), 1000)                       # x in [-4, 4], real shift
            v = overlap_exact(H, D, x)
            if v > best: print("SELFTEST FAIL: off-grid value above the grid max"); sys.exit(1)
            # integral at x equals grid value at shift m = x*n/2 when x is a grid point
            m = x * n / 2
            if m.denominator == 1 and -(n - 1) <= m <= n - 1 and v != Fraction(2 * C[int(-m)], n * D * D):
                print("SELFTEST FAIL: grid convention"); sys.exit(1)
            cont += 1
    print(f"selftest B: {ok}/150 Kronecker correlations == direct sums; {cont} exact real-shift integrals <= grid max")
    print("RESULT B SELFTEST PASS")

def main(path, num, den, dec):
    raw = open(path, 'rb').read(); print("sha256", hashlib.sha256(raw).hexdigest())
    d = json.loads(raw); n, D, H = d['N'], d['D'], d['H']
    def refuse(why): print("RESULT B REFUSED:", why); sys.exit(1)
    if len(H) != n or any(not isinstance(h, int) or isinstance(h, bool) for h in H): refuse("dimensions/types")
    if min(H) < 0 or max(H) > D: refuse("height outside [0, D]")
    if 2 * sum(H) != n * D: refuse("mass != 1")
    C = corr(H, D); peak = max(C.values()); arg = sorted(k for k, c in C.items() if c == peak)
    for k in arg:
        if peak != sum(H[i] * (D - H[i - k]) for i in range(n) if 0 <= i - k < n): refuse("direct resum")
    val = Fraction(2 * peak, n * D * D)
    print("N", n, "signed shifts", len(C), "argmax", arg, "peak", peak)
    print("value %s/%s" % (val.numerator, val.denominator))
    if val != Fraction(num, den): refuse("value differs from the stated fraction")
    if Fraction(dec) < val: refuse("stated decimal below the exact value")
    print("stated fraction EQUAL; stated decimal", dec, ">= value (margin %.3e)" % float(Fraction(dec) - val))
    print("RESULT B PASS")

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
