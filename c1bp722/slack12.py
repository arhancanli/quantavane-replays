# Row-54 probe: right side of hlb for leaves 1, 2 (homog_leaf_sound with cuts) from the stated decide constants (text only).
import re, sys
from fractions import Fraction as Q
MO = sys.argv[1]
for L in (1, 2):
    c = open(f'{MO}/Leaf{L}Cert.lean').read(); call = c[c.index('refine homog_leaf_sound'):]
    g = lambda k: int(re.search(r'\(%s := (-?\d+)\)' % k, call).group(1))
    n, DS, gam, rd, bL = g('n'), g('D_S'), g('gamma_sh'), g('rhs_dot'), g('beta_L')
    rat = lambda s: Q(*map(int, re.fullmatch(r'\((-?\d+) : ℝ\)\s*/\s*(\d+)', s.strip()).groups()))
    a = rat(re.search(r'\(a_f := (.*?)\) \(b_f', call).group(1)); b = rat(re.search(r'\(b_f := (.*?)\) \(target', call).group(1))
    dtxt = ''.join(open(f'{MO}/{f}').read() for f in __import__('os').listdir(MO) if re.match(r'Leaf%d[A-Z]' % L, f) and f.endswith('.lean'))
    v = lambda nm: [int(x) for x in re.findall(r'theorem l%d_%s : .*? = (-?\d+)' % (L, nm), dtxt)]
    sh, w12, y0, y1 = v('shift_num'), v('w12_sum'), v('yt00'), v('yt11')
    if not (sh and w12 and y0 and y1): print(f'leaf {L}: constants not found {len(sh)},{len(w12)},{len(y0)},{len(y1)}'); continue
    rf = (b - a) / 2; T = n * (n + 1) * (n + 2) // 3
    rhs = (Q(sh[0], 6 * n * DS) - (Q(y0[0], DS) + Q(y1[0], 3 * DS)) / n - Q(w12[0], 12 * n * DS) - Q(rd, n * DS)
           - Q(gam * n, DS * T) * (n * n * rf * rf + Q(10 ** 15, 9869604401089358)) - 2 * rf * Q(abs(bL), DS))
    print(f'leaf {L} H in [{a},{b}] n={n} hlb rhs {float(rhs):.12f} margin over 304509/800000 {float(rhs - Q(304509, 800000)):.3e}')
