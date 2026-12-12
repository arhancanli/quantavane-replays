# Program A (exact Fractions): Haagerup-type inversion denominator for the 10b mixture, from the certificate's own
# coefficient enclosures [lo,hi]/2^80. denom >= c0_lo - sum_{r=1..360} max|c_r| - sum_b w_b*tail_b; claim needs
# 1/denom <= 702449/500000. D4 step 42, 12 Dec 2026.
import json
from fractions import Fraction as F
d=json.load(open('tables.json')); W=[F(x) for x in d['W']]; K=d['K']; T=[F(x) for x in d['T']]; S=F(2**80)
assert all(w>=0 for w in W) and sum(W)<=1 and all(k<=360 for k in K) and all(t>=0 for t in T)
assert all(lo<=hi for t in d['tabs'] for lo,hi in t)
def coef(r):
    lo=sum(W[b]*F(d['tabs'][b][r][0]) for b in range(10) if r<=K[b] and r<len(d['tabs'][b]))/S
    hi=sum(W[b]*F(d['tabs'][b][r][1]) for b in range(10) if r<=K[b] and r<len(d['tabs'][b]))/S
    return lo,hi
c0=coef(0); head=sum(max(-lo,hi) for lo,hi in (coef(r) for r in range(1,361))); tail=sum(W[b]*T[b] for b in range(10))
den=c0[0]-head-tail
print('sumW=%.15f c0=[%.15f,%.15f] head=%.15e tail=%.3e denom_lo=%.15f'%(float(sum(W)),c0[0],c0[1],head,float(tail),den))
print('RESULT A bound 1/denom_lo = %.12f ; claim 702449/500000 = 1.404898 ; holds: %s ; margin %.3e'%(1/den,1/den<=F(702449,500000),float(F(702449,500000)-1/den)))
