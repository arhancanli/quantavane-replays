# Parse the 97a #728 dual certificate (CertData.lean, read as TEXT) into cert97a.json.
# Usage: python3 -I parse97a.py <repo>/lower-bound-lean/C97a/CertData.lean cert97a.json
import sys, re, json
src = open(sys.argv[1]).read()
def arr(name):
    m = re.search(r'def ' + name + r' : Array Int := #\[(.*?)\]', src, re.S)
    return [int(v) for v in re.findall(r'-?\d+', m.group(1))]
def chunks(prefix):
    order = re.search(r'def ' + prefix + r' : Array \(Array Int\) := #\[(.*?)\]', src, re.S).group(1)
    out = []
    for nm in [s.strip() for s in order.split(',')]:
        out += arr(nm)
    return out
def const(name):
    return int(re.search(r'def ' + name + r' : \w+ := (\d+)', src).group(1))
M, K, DT, DP = const('certM'), const('certK'), const('certDT'), const('certDP')
t, p, y, a = chunks('tNumChunks'), chunks('pNumChunks'), arr('yNumArr'), arr('aNumArr')
assert len(t) >= M + 1 and len(p) >= M + 1 and len(y) == K and len(a) == K, (len(t), len(p))
json.dump(dict(M=M, K=K, DT=DT, DP=DP, t=t[:M+1], p=p[:M+1], y=y, a=a, extra_t=len(t)-M-1, extra_p=len(p)-M-1), open(sys.argv[2], 'w'))
print('PARSED M', M, 'K', K, 'DT', DT, 'DP', DP, 'len t', len(t), 'len p', len(p), 't0', t[0], 'tM', t[M], 'p range', min(p), max(p))
