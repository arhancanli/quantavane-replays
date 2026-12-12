"""Parse the 42a (#726) certificate from the Lean text (read as text only; never built or run).
Usage: python3 -I parse42a.py <repo>/lower-bound-lean  -> writes cert42a.json next to this file."""
import json, os, re, sys
root = sys.argv[1]; T = os.path.join(root, 'TuranPowerSum')
TOK = re.compile(r'\(|\)|\[|\]|c0|c3|bx|unitBox7|-?0x[0-9a-fA-F]+|-?\d+')
def toks(s): return TOK.findall(s)
class P:
    def __init__(s, t): s.t, s.i = t, 0
    def nx(s): v = s.t[s.i]; s.i += 1; return v
    def ex(s, v): w = s.nx(); assert w == v, (v, w, s.i)
    def num(s):
        w = s.nx()
        if w == '(': v = int(s.nx(), 0); s.ex(')'); return v
        return int(w, 0)
    def ints(s):
        s.ex('['); out = []
        while s.t[s.i] != ']': out.append(int(s.nx(), 0))
        s.ex(']'); return out
    def box(s):
        w = s.nx()
        if w == 'unitBox7': return 'U'
        assert w == 'bx'; return int(s.nx(), 0)
    def boxes(s):
        s.ex('['); out = []
        while s.t[s.i] != ']': out.append(s.box())
        s.ex(']'); return out
    def cell(s):
        w = s.nx(); code = int(s.nx(), 0)
        if w == 'c0': return [code, 0, 0, 0, 0, s.ints()]
        assert w == 'c3'; e = [s.num() for _ in range(4)]; return [code] + e + [s.ints()]
    def ps(s):
        s.ex('['); out = []
        while s.t[s.i] != ']':
            s.ex('('); s.ex('['); cells = []
            while s.t[s.i] != ']': cells.append(s.cell())
            s.ex(']'); nxt = s.boxes(); s.ex(')'); out.append([cells, nxt])
        s.ex(']'); return out
parts = {}
for f in sorted(os.listdir(T)):
    m = re.fullmatch(r'Slab(\d+)Part(\d+)\.lean', f)
    if not m: continue
    a, b = int(m[1]), int(m[2]); txt = open(os.path.join(T, f)).read()
    body = re.search(r'def ps_%d_%d : [^=]*:=(.*?)\ndef cells_%d_%d' % (a, b, a, b), txt, re.S)[1]
    ps = P(toks(body)).ps()
    th = re.search(r'theorem run_%d_%d : runCover ⟨(-?\d+), (-?\d+)⟩ (-?\d+) (-?\d+) (-?\d+) (.*?) cells_%d_%d = some (.*?) :=' % (a, b, a, b), txt, re.S)
    p1 = P(toks(th[6])); stk = p1.boxes(); p2 = P(toks(th[7])); tgt = p2.boxes()
    parts[(a, b)] = dict(ps=ps, t=[int(th[1]), int(th[2])], iHi=int(th[3]), vLo=int(th[4]), vHi=int(th[5]), stk=stk, tgt=tgt)
A = open(os.path.join(T, 'AllSlabs.lean')).read()
order = re.search(r'def allSlabs : List SlabCert := \[(.*?)\]', A)[1].replace(' ', '').split(',')
slabs = []
for name in order:
    n = int(name[4:])
    m = re.search(r'def slab%d : SlabCert := \{\s*tLoNum := (-?\d+),\s*tHiNum := (-?\d+),\s*iHi := (-?\d+),\s*vLo := (-?\d+),\s*vHi := (-?\d+),\s*vChain := \[([^\]]*)\],\s*cells := ([^\n]*)\n\}' % n, A)
    cells = re.findall(r'cells_(\d+)_(\d+)', m[7])
    thm = re.search(r'theorem slab%d_valid : checkSlab slab%d = true :=\s*checkSlab_of_runCover slab%d ⟨(-?\d+), (-?\d+)⟩' % (n, n, n), A)
    slabs.append(dict(n=n, tLo=int(m[1]), tHi=int(m[2]), iHi=int(m[3]), vLo=int(m[4]), vHi=int(m[5]),
        vChain=[int(x) for x in m[6].replace(' ', '').split(',') if x], cellparts=[[int(x), int(y)] for x, y in cells],
        thmT=[int(thm[1]), int(thm[2])]))
cont = re.search(r'theorem allSlabs_contiguous : checkContiguous (-?\d+) allSlabs (-?\d+) = true', A)
out = dict(start=int(cont[1]), target=int(cont[2]), slabs=slabs,
           parts={'%d_%d' % k: v for k, v in parts.items()})
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert42a.json'), 'w'))
nleaf = sum(len(c) for v in parts.values() for c, _ in v['ps'])
print('PARSED slabs=%d parts=%d leaves=%d start=%d target=%d order_ok=%s' % (len(slabs), len(parts), nleaf, out['start'], out['target'],
      [s['n'] for s in slabs] == list(range(len(slabs)))))
