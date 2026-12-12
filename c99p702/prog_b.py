"""99a (PR #702) partial replay, program B (written apart from A: integers only, cross-multiplication,
decimal by long division; Part 0 via the system tool shasum -c). Usage: prog_b.py [CLONE_DIR]"""
import os, subprocess, sys
num = int(os.environ.get('QV_NUM', '1785064249')); den = 5079674880
def g(a, b):
    while b: a, b = b, a % b
    return a
# (M6 + 126 f6)/127 with M6 = 14058613/2976, f6 = 49194601/10416, over the common denominator 2976*10416*127
N1 = 14058613 * 10416 + 126 * 49194601 * 2976; D1 = 2976 * 10416 * 127; d = g(N1, D1); N1 //= d; D1 //= d
res = []
res.append(('K7 bound = %d/%d (stated 1785064249/377952)' % (N1, D1), (N1, D1) == (1785064249, 377952)))
res.append(('599302/127 smaller', 599302 * D1 < N1 * 127))
res.append(('bound/13440 equals stated fraction', N1 * den == num * D1 * 13440 and g(num, den) == 1))
q, r = divmod(num * 10**20, den); res.append(('decimal 0.%020d...' % q, 35141309 * den < num * 10**8 < 35141310 * den))
res.append(('below 1189/3360', num * 3360 < 1189 * den))
for s, v in res: print(('PASS ' if v else 'FAIL ') + s)
allok = all(v for _, v in res)
if len(sys.argv) > 1:
    p = subprocess.run(['shasum', '-a', '256', '-c', 'MANIFEST.sha256'], cwd=sys.argv[1], capture_output=True, text=True)
    lines = p.stdout.splitlines(); good = sum(l.endswith(': OK') for l in lines)
    print('Part 0 (B, shasum -c): %d lines, %d OK, rc=%d' % (len(lines), good, p.returncode)); allok = allok and p.returncode == 0 and good == len(lines)
print('RESULT B ' + ('ALL PASS' if allok else 'FAIL'))
