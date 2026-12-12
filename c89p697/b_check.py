"""Program B driver (standard library): export, run prog_b, own CRT, compare.  usage: b_check.py CERT PROG_B [--primes k]"""
import gzip, json, os, subprocess, sys, tempfile, time
from fractions import Fraction
def isprime(x):
    return x > 1 and all(x % d for d in range(2, int(x ** 0.5) + 1))
cert, progb = sys.argv[1], sys.argv[2]
k = int(sys.argv[sys.argv.index('--primes') + 1]) if '--primes' in sys.argv else 11
t0 = time.time()
raw = open(cert, 'rb').read(); c = json.loads(gzip.decompress(raw) if cert.endswith('.gz') else raw)
Wtot = sum(sum(r) for r in c['W_q']); den = Wtot ** 4 * c['D'] ** 6
if 'claimed_c4_num' in c:
    t = Fraction(int(c['claimed_c4_num']), int(c['claimed_c4_den'])) * den
    assert t.denominator == 1; target = t.numerator
else:
    target = int(c['brute_num'])
ps = []; x = (1 << 29) - 1
while len(ps) < 11:
    if isprime(x): ps.append(x)
    x -= 2
ps = ps[:k]
binf = tempfile.mktemp(suffix='.bin', dir=os.environ.get('TMPDIR', '/tmp'))
subprocess.run([sys.executable, '-I', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'export_b.py'), cert, binf], check=True, stdout=subprocess.DEVNULL)
out = subprocess.run([progb, binf] + [str(p) for p in ps], capture_output=True, text=True).stdout
os.remove(binf)
res = {}
for line in out.splitlines():
    f = line.split()
    if len(f) == 4 and f[0] == 'B' and f[1].isdigit(): res[int(f[1])] = (int(f[2]) + int(f[3])) % int(f[1])
    else: print(line)
ok = len(res) == len(ps) and all(res[p] == target % p for p in ps)
for p in ps: print(f"B p={p} N mod p={res.get(p)} target mod p={target % p}")
if k == 11 and len(res) == 11:
    N, M = 0, 1
    for p in ps[:10]:
        N += M * ((res[p] - N) * pow(M, -1, p) % p); M *= p
    assert M > 2 * 2 ** 261
    f = Fraction(N, den)
    print(f"B N = {N}\nB c4 = {f.numerator}/{f.denominator}\nB N equals target: {N == target}; check prime {ps[10]}: {res[ps[10]] == N % ps[10]}")
    ok = ok and N == target and res[ps[10]] == N % ps[10]
    if 'claimed_c4_num' in c:
        print("B c4 < 0.0301388301229196:", f < Fraction(301388301229196, 10 ** 16)); ok = ok and f < Fraction(301388301229196, 10 ** 16)
print(f"RESULT B {'PASS' if ok else 'FAIL'} ({len(ps)} primes, {time.time() - t0:.0f}s)")
sys.exit(0 if ok else 1)
