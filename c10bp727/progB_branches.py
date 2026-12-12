# Program B: independent recomputation of the seven RealRho branch coefficient tables of the 10b certificate.
# Branch b uses wrho = w P_b(|w|^2); Haagerup series sum_j alpha_j wrho |wrho|^{2j} = w f_b(x), x=|w|^2,
# f_b(x) = P_b(x) sum_j alpha_j (x P_b(x)^2)^j, alpha_j = (pi/4) (C(2j,j)/4^j)^2/(j+1) (our own derivation from
# int_0^{pi/2} cos^2 sin^{2j} = (pi/4) C(2j,j)/4^j/(j+1)). q_r = [x^r] f_b is exact in Q*pi (only j <= r contribute).
# Checks: q_r*2^80 inside the certificate interval for r <= K_b; Wiener ball sum|p_k| <= 1; tail formula
# (pi/4) M_P/sqrt(1-B) sum_{n>K} R^-n <= tail_b; circle hypotheses Re(z P(z)^2) <= B, |P(z)| <= M_P sampled on |z| = R
# (numerical, 2^18 points, NOT a proof). D4 step 42, 12 Dec 2026. Data parsed from the .lean text only.
import re, sys, json, math, glob
from fractions import Fraction as F
from math import comb
import numpy as np
root=sys.argv[1]+'/ComplexGrothendieckUB/'
PI_LO=F(31415926535897932384626433832795028841971,10**40); PI_HI=PI_LO+F(1,10**40)
tabs=json.load(open('tables.json'))['tabs']
allok=True
for b in range(7):
    t=open(root+'RealRhoCert%d.lean'%b).read()
    g=lambda nm: re.search(r'^def '+nm+r'%d : ℚ := mkRat (-?\d+) (\d+)'%b,t,re.M)
    R,B,MP,TL=[F(int(g(n).group(1)),int(g(n).group(2))) for n in ['realRhoR','realRhoB','realRhoMP','realRhoTail']]
    K=int(re.search(r'^def realRhoK%d : ℕ := (\d+)'%b,t,re.M).group(1))
    pq=re.search(r'^def realRhoPq%d : List \(ℕ × ℚ\) := \[(.*?)\n\]'%b,t,re.S|re.M).group(1)
    P={int(k):F(int(a),int(c)) for k,a,c in re.findall(r'\((\d+), mkRat \(?(-?\d+)\)? (\d+)\)',pq)}
    deg=max(P); Pl=[P.get(k,F(0)) for k in range(deg+1)]
    def mul(a,c,n):
        r=[F(0)]*min(len(a)+len(c)-1,n+1)
        for i,x in enumerate(a):
            if x and i<=n:
                for j,y in enumerate(c):
                    if i+j<=n: r[i+j]+=x*y
        return r
    Y=[F(0)]+mul(Pl,Pl,K)   # x P(x)^2
    S=[F(0)]*(K+1); Yp=[F(1)]
    for j in range(K+1):
        a=F(comb(2*j,j),4**j)**2/(j+1)/4
        for i,y in enumerate(Yp[:K+1]): S[i]+=a*y
        Yp=mul(Yp,Y,K)
    q=mul(Pl,S,K)+[F(0)]*(K+1)   # coefficients / pi
    bad=0
    for r in range(K+1):
        lo,hi=tabs[b][r]; v_lo=q[r]*(PI_LO if q[r]>=0 else PI_HI)*2**80; v_hi=q[r]*(PI_HI if q[r]>=0 else PI_LO)*2**80
        if not (lo<=v_lo and v_hi<=hi): bad+=1
    wien=sum(abs(x) for x in Pl)
    tail=PI_HI/4*MP/F(math.sqrt(float(1-B))*(1-1e-15))*(F(1)/R)**(K+1)/(1-F(1)/R)
    th=np.linspace(0,2*np.pi,2**18,endpoint=False); z=float(R)*np.exp(1j*th)
    Pz=sum(float(c)*z**k for k,c in enumerate(Pl)); re_max=float(np.max((z*Pz**2).real)); mp_max=float(np.max(abs(Pz)))
    ok=bad==0 and wien<=1 and tail<=TL and re_max<=float(B) and mp_max<=float(MP)
    allok&=ok
    print('branch %d K=%d deg=%d table_mismatch=%d wiener=%.12f tail_formula=%.3e<=%.3e:%s circle maxRe=%.6f<=B=%.6f maxP=%.9f<=MP=%.9f %s'%(
        b,K,deg,bad,float(wien),float(tail),float(TL),tail<=TL,re_max,float(B),mp_max,float(MP),'OK' if ok else 'FAIL'))
print('RESULT B realRho branches 0-6: %s'%('ALL OK' if allok else 'FAIL'))
