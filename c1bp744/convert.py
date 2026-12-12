"""Normalise the PR #744 witness (keys N, D, H; all JSON integers) for prog_a/prog_b: strict type checks only.
Every value must be a JSON integer (no bool, no float), H non-negative, len(H) == N. Usage: convert.py IN OUT"""
import sys, json
d = json.load(open(sys.argv[1])); assert sorted(d) == ['D', 'H', 'N'], sorted(d)
isint = lambda x: type(x) is int
assert isint(d['N']) and isint(d['D']) and d['D'] > 0 and len(d['H']) == d['N']
assert all(isint(x) and x >= 0 for x in d['H'])
json.dump(dict(N=d['N'], D=d['D'], H=d['H']), open(sys.argv[2], 'w'))
print("converted N", d['N'], "D", d['D'], "D == 2^60:", d['D'] == 2**60, "sum H", sum(d['H']))
