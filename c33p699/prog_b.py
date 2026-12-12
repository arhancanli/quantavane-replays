"""33a (PR #699) partial replay, program B (written apart from A: other irreducible moduli, log tables,
point count by the trace criterion for y^2 + h y = f, places by direct Moebius on counted N_r; integer arithmetic)."""
import os
RMAX = int(os.environ.get('QV_RMAX', '10'))
MOD = {1: 0b11, 2: 0b111, 3: 0b1101, 4: 0b11001, 5: 0b101001, 6: 0b1011011, 7: 0b10001001, 8: 0b101110001, 9: 0b1000010001, 10: 0b10000001001}
def field(r):
    q = 1 << r
    if r == 1: return q, (lambda a, b: a & b), (lambda a: a)
    # find a generator by trial, build exp/log tables
    for g in range(2, q):
        exp = [1]; x = 1
        for _ in range(q - 2):
            y = 0; a, b = x, g
            while b:
                if b & 1: y ^= a
                b >>= 1; a <<= 1
                if a >> r & 1: a ^= MOD[r]
            x = y; exp.append(x)
        if len(set(exp)) == q - 1: break
    log = {v: i for i, v in enumerate(exp)}
    mul = lambda a, b: 0 if a == 0 or b == 0 else exp[(log[a] + log[b]) % (q - 1)]
    inv = lambda a: exp[(-log[a]) % (q - 1)]
    def tr(a):
        s, t = 0, a
        for _ in range(r): s ^= t; t = mul(t, t)
        return s
    return q, mul, (inv, tr)
N = {}
for r in range(1, RMAX + 1):
    q, mul, extra = field(r); n = 2
    for x in range(q):
        hx = mul(mul(x, x), x) ^ x ^ 1; fx = mul(x, x) ^ x
        if hx == 0: n += 1
        elif r == 1: n += 2 if fx == 0 else 0   # over F2, h(x)=1: y^2+y=f has 2 roots iff f=0
        else:
            inv, tr = extra; ih = inv(hx)
            n += 2 if tr(mul(fx, mul(ih, ih))) == 0 else 0
    N[r] = n
print('N_r:', N)
def mu(n):
    out, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0: return 0
            out = -out
        p += 1
    return -out if n > 1 else out
B = {d: sum(mu(d // t) * N[t] for t in range(1, d + 1) if d % t == 0) // d for d in range(1, RMAX + 1)}
print('places of degree d (from counted N_r):', B)
ok = [N[1] == 6, B[5] == 6]
T4 = int(os.environ.get('QV_T4', '66495')); n42 = int(os.environ.get('QV_N42', '27'))
cond = 1 * (4 * 3) + 3 * (2 * 3 + 2 * 4) + n42 * (4 * 3 + 2 * 4)
twog = 32 * 2 + cond + 2
num, den = 192 * 256, 329 * 256 + 357 * 4 + 255 * 8 + T4
print('sum deg f_chi = %d, 2g(k) = %d; bound numerator/denominator = %d/%d' % (cond, twog, num, den))
ok += [twog == 660, (num, den) == (49152, 154187), 1 - 192 + 1 + 274 == 84, 84 + 191 + 21 + 36 + 1430 == 1762,
       49152 * 4949243 > 1572864 * 154187]
print('checks:', ok); print('RESULT B ' + ('ALL PASS' if all(ok) else 'FAIL'))
