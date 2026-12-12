"""Write red-control copies of construction.json (each must be REFUSED by both programs). Usage: make_reds.py IN OUTDIR"""
import sys, json, os
d = json.load(open(sys.argv[1])); out = sys.argv[2]; os.makedirs(out, exist_ok=True); H = d['H']; D = d['D']
def w(name, H2): json.dump(dict(d, H=H2), open(os.path.join(out, name), 'w'))
a = list(H); a[0] += 1; w('red_mass.json', a)                                  # mass 1 + 2/(N D)
b = list(H); i, j = 100, 30000; assert b[i] != b[j]; b[i], b[j] = b[j], b[i]; w('red_swap.json', b)   # mass kept, profile changed
c = list(H); extra = D + 1 - c[27392]; c[27392] = D + 1                         # one height above D, mass restored below
for k in sorted(range(len(c)), key=lambda k: -c[k]):
    if k == 27392: continue
    t = min(extra, c[k]); c[k] -= t; extra -= t
    if extra == 0: break
w('red_range.json', c)
