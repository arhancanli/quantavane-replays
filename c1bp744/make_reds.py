"""Write red-control copies of the normalised witness (each must be REFUSED by both programs). Usage: make_reds.py IN OUTDIR"""
import sys, json, os
d = json.load(open(sys.argv[1])); out = sys.argv[2]; os.makedirs(out, exist_ok=True); H = d['H']; D = d['D']; n = len(H)
def w(name, H2): json.dump(dict(d, H=H2), open(os.path.join(out, name), 'w'))
a = list(H); a[0] += 1; w('red_mass.json', a)                                  # mass 1 + 2/(N D)
b = list(H); i = n // 4; j = next(j for j in range(n // 2, n) if b[j] != b[i]); b[i], b[j] = b[j], b[i]; w('red_swap.json', b)  # mass kept
c = list(H); m = n // 2; extra = D + 1 - c[m]; c[m] = D + 1                     # one height above D, mass restored below
for k in sorted(range(n), key=lambda k: -c[k]):
    if k == m: continue
    t = min(extra, c[k]); c[k] -= t; extra -= t
    if extra == 0: break
assert extra == 0 and sum(c) == sum(H); w('red_range.json', c)
print("reds written: swap", i, j, "range index", m)
