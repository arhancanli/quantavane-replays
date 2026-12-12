# Parse the 10b certificate data (data only, never executed): mixture weights, K, tails, coefficient tables. D4 step 42.
import re, sys, json
from fractions import Fraction as F
root=sys.argv[1]+'/ComplexGrothendieckUB/'
import glob
src={f.split('/')[-1]:open(f).read() for f in glob.glob(root+'*.lean')}
def block(name):
    for fn,t in src.items():
        m=re.search(r'^def '+re.escape(name)+r'\b[^\n]*:=\s*\n?(.*?)(?=^def |^private theorem|^theorem|^lemma|^end |\Z)',t,re.S|re.M)
        if m: return m.group(1),fn
    raise KeyError(name)
def mkrat(name):
    b,_=block(name); m=re.search(r'mkRat\s+(\d+)\s+(\d+)',b); return F(int(m.group(1)),int(m.group(2)))
def natv(name):
    b,_=block(name); return int(re.search(r'(\d+)',b).group(1))
def table(name):
    b,fn=block(name)
    lets=re.findall(r'let (c\d+) : List \(ℤ × ℤ\) := \[(.*?)\]',b,re.S)
    pair=lambda s:[(int(a),int(c)) for a,c in re.findall(r'\((-?\d+),\s*(-?\d+)\)',s)]
    if lets:
        tailexpr=b[b.rfind(']')+1:].strip(); order=re.findall(r'c\d+',tailexpr)
        d={k:pair(v) for k,v in lets}; assert order==sorted(order,key=lambda c:int(c[1:])) and set(order)==set(d), (name,tailexpr)
        return [x for c in order for x in d[c]], 'lets '+' ++ '.join(order)
    parts=re.findall(r'(\w+_c\d+)',b)
    if parts:
        out=[]
        for p in parts: out+=pair(block(p)[0])
        return out,'concat '+' ++ '.join(parts)
    return pair(b),'literal'
W=[F(196914824569,200000000000),F(1269327049,125000000000),F(844578223,200000000000),F(124293611,200000000000),
   F(118569367,1000000000000),F(2381327,250000000000),F(7886489,500000000000),F(8480493,1000000000000),
   F(206406767,1000000000000),F(2725867,40000000000)]  # copied by hand from MasterCert.lean mixW
K=[natv('realRhoK%d'%i) for i in range(7)]+[360]*3
T=[mkrat('realRhoTail%d'%i) for i in range(7)]+[mkrat('zqTail%d'%i) for i in range(3)]
tabs=[];how=[]
for nm in ['realRhoTable%d'%i for i in range(7)]+['zqTable%d'%i for i in range(3)]:
    t,h=table(nm); tabs.append(t); how.append(h)
json.dump({'W':[str(w) for w in W],'K':K,'T':[str(t) for t in T],'tabs':tabs},open('tables.json','w'))
print('PARSED K=',K,' lens=',[len(t) for t in tabs]); print('how=',[h[:30] for h in how])
