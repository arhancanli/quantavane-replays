# parse57c.py: read the Lean TEXT of c57c @93d1d112 (never built/run) -> cert57c.json
import sys, re, json, ast, glob, os
src = sys.argv[1]  # .../lower-bound-lean/UnivalentBloch
out = sys.argv[2]
def lit(s):
    s = re.sub(r'\((-\d+)\)', r'\1', s)
    return ast.literal_eval(s)
lists, lol, roots, shards = {}, {}, {}, {}
for f in sorted(glob.glob(os.path.join(src, 'Shards', '*.lean'))):
    t = open(f).read()
    for m in re.finditer(r'def (\w+) : List Cmd(\d) := (\[.*?\])\n', t, re.S):
        lists[m.group(1)] = lit(m.group(3))
    for m in re.finditer(r'def (\w+) : List \(List Cmd(\d)\) := \[([^\]]*)\]', t):
        lol[m.group(1)] = [x.strip() for x in m.group(3).split(',') if x.strip()]
    for m in re.finditer(r'def (\w+) : Box(\d) := (\(.*?\))\n', t):
        roots[m.group(1)] = lit(m.group(3))
    for m in re.finditer(r'theorem (\w+) : (checkExt4Shard|check5DShard|check6DShard) (?:(\d+) )?(\w+) (\w+) = true', t):
        name, fn, arc, r, ch = m.groups()
        kind = {'checkExt4Shard': 'ext', 'check5DShard': 'aux', 'check6DShard': 'slide'}[fn]
        cmds = []
        for c in lol[ch]:
            cmds += lists[c]
        shards[name] = dict(kind=kind, arc=None if arc is None else int(arc), root=roots[r], nchunks=len(lol[ch]),
                            cmds=cmds, file=os.path.basename(f))
cov = open(os.path.join(src, 'Cover.lean')).read()
trees = {}
for nm, boxpat in [('extArc0_ok', 'inBox4 x0 x1 x2 τ '), ('extArc1_ok', 'inBox4 x0 x1 x2 τ '), ('extArc2_ok', 'inBox4 x0 x1 x2 τ '),
                   ('extArc3_ok', 'inBox4 x0 x1 x2 τ '), ('slide6D_root_ok', 'inBox6 u0 u1 u2 d τ₁ τ₂ ')]:
    i = cov.index('private theorem ' + nm + ' :')
    j = cov.find('theorem ', i + 20)
    body = cov[i:j]
    k = body.index(boxpat) + len(boxpat)
    depth, e = 0, k
    while True:
        ch = body[e]; depth += (ch == '(') - (ch == ')'); e += 1
        if depth == 0: break
    root = lit(body[k:e])
    toks = []
    for m in re.finditer(r"splitBox(\d)_(\d) \(hw := (\d+)\) \(lo' := \(?(-?\d+)\)?\)|_of_shard (\w+)", body[e:]):
        if m.group(5): toks.append(['L', m.group(5)])
        else: toks.append(['S', int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4))])
    trees[nm] = dict(root=root, toks=toks)
json.dump(dict(shards=shards, trees=trees), open(out, 'w'))
from collections import Counter
cnt = Counter()
for s in shards.values():
    for c in s['cmds']:
        cnt[(s['kind'], c[0])] += 1
print('shards', Counter(s['kind'] for s in shards.values()), 'trees', {k: len(v['toks']) for k, v in trees.items()})
print('ops', sorted(cnt.items()))
