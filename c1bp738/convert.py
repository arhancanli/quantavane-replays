"""Normalise the PR #738 witness (N int, D and H as decimal strings) to integers for prog_a/prog_b (unchanged from c1bp709).
Strict: every string must match ^[0-9]+$ (no sign, spaces or underscores); keys must be exactly N, D, H. Usage: convert.py IN OUT"""
import sys, json, re
d = json.load(open(sys.argv[1])); assert sorted(d) == ['D', 'H', 'N'], sorted(d)
dig = re.compile(r'^[0-9]+$')
assert isinstance(d['N'], int) and isinstance(d['D'], str) and dig.match(d['D'])
assert all(isinstance(x, str) and dig.match(x) for x in d['H']) and len(d['H']) == d['N']
out = dict(N=d['N'], D=int(d['D']), H=[int(x) for x in d['H']])
json.dump(out, open(sys.argv[2], 'w')); print("converted N", out['N'], "D", out['D'], "D == 2^50:", out['D'] == 2**50, "sum H", sum(out['H']))
