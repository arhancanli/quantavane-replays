"""99a (PR #702) partial replay, program A (exact Fractions + hashlib). Usage: prog_a.py [CLONE_DIR]
Checks the arithmetic of the row from the values M6, f6 stated in the README of the pinned commit, and (if a
clone is given) Part 0: the sha256 of every file listed in MANIFEST.sha256, and the manifest's own sha256."""
import hashlib, os, sys
from fractions import Fraction as F
CLAIM = F(int(os.environ.get('QV_NUM', '1785064249')), 5079674880)
LO, HI = F(int(os.environ.get('QV_LO', '35141309')), 10**8), F(35141310, 10**8)
M6, f6 = F(14058613, 2976), F(49194601, 10416)
k7 = (M6 + 126 * f6) / 127; other = F(599302, 127); prev = F(1189, 3360)
ok = []
ok.append(('(M6+126 f6)/127 = 1785064249/377952', k7 == F(1785064249, 377952)))
ok.append(('599302/127 < (M6+126 f6)/127', other < k7))
ok.append(('max/13440 = claimed fraction', max(k7, other) / 13440 == CLAIM))
ok.append(('fraction is in lowest terms as written', CLAIM.numerator == int(os.environ.get('QV_NUM', '1785064249')) and CLAIM.denominator == 5079674880))
ok.append(('0.35141309 < value < 0.35141310', LO < CLAIM < HI))
ok.append(('value < previous 1189/3360', CLAIM < prev))
ok.append(('57/160 = 4788/13440 (max H4 line of REPRODUCING step 5)', F(57, 160) == F(4788, 13440)))
for name, v in ok: print(('PASS ' if v else 'FAIL ') + name)
print('value = %s; 13440 V2 bound = %s; previous - new = %s' % (CLAIM, k7, prev - CLAIM))
if len(sys.argv) > 1:
    d = sys.argv[1]; man = os.path.join(d, 'MANIFEST.sha256')
    print('manifest sha256', hashlib.sha256(open(man, 'rb').read()).hexdigest())
    n = bad = 0
    for line in open(man):
        h, p = line.rstrip('\n').split(None, 1); p = p.lstrip('*'); n += 1
        if hashlib.sha256(open(os.path.join(d, p), 'rb').read()).hexdigest() != h: bad += 1; print('MISMATCH', p)
    print('Part 0 (A, hashlib): %d files listed, %d mismatches' % (n, bad)); ok.append(('part0', bad == 0))
print('RESULT A ' + ('ALL PASS' if all(v for _, v in ok) else 'FAIL'))
