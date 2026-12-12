#!/usr/bin/env python3
"""Program A (exact integers, bitsets): replay of [LiLi26] Lin & Li, arXiv:2607.27199 (row 3d, lower bound 2).
Built from the paper's TEXT only (no code of theirs read or run). Checks every lemma of Section 2 exactly:
seed (2.1); Lemma 2.1 and the carry automaton / recurrence of Lemma 2.2 (brute force j<=5, automaton j<=400);
Lemma 2.3; Lemma 2.4 for K=2,4,6; Lemmas 2.5-2.7 and |A| (2.13) on explicit sets A for small (K,d) (the lemmas
hold for every d>=1); the final chain (2.15)-(2.16) and Theorem 1.1 for every even K<=KMAX with exact rationals.
usage: python3 -I progA.py [--red W|rec|H|d21|target]"""
import sys
from fractions import Fraction as F
RED = sys.argv[sys.argv.index("--red")+1] if "--red" in sys.argv else None
KMAX = 400
W = [0,1,2,4,5,8] if RED == "W" else [0,1,2,4,5,9]
fails = []
def need(c, msg):
    if not c: fails.append(msg); print("FAIL", msg)
# seed (2.1)
need({(a+b) % 12 for a in W for b in W} == set(range(12)), "seed (W+W) mod 12 = Z12")
need({(a-b) % 12 for a in W for b in W} == set(range(12)) - {6}, "seed (W-W) mod 12 = Z12 minus 6")
Delta = sorted({a-b for a in W for b in W})
need(Delta == [-9,-8,-7,-5,-4,-3,-2,-1,0,1,2,3,4,5,7,8,9], "Delta as printed")
def Y(j):
    ys = [0]
    for i in range(j): ys = [y + w*12**i for y in ys for w in W]
    return ys
def bits(xs): 
    b = 0
    for x in xs: b |= 1 << x
    return b
def tbrute(j):   # |(Y_j - Y_j) mod 12^j| by bitset rotation
    n = 12**j; ys = Y(j); b = bits(ys); mask = (1 << n) - 1; acc = 0
    for y in ys:  # Y - y mod n  = rotate right by y
        acc |= ((b >> y) | (b << (n - y))) & mask
    return acc.bit_count(), ys
for j in range(1, 6):
    n = 12**j; ys = Y(j)
    need(len(set(ys)) == 6**j and max(ys) < n, f"|Y_{j}| = 6^{j}")
    b = bits(ys); mask = (1 << n) - 1; acc = 0
    for y in ys: acc |= ((b << y) | (b >> (n - y))) & mask
    need(acc.bit_count() == n, f"Lemma 2.1 j={j}")
# carry automaton from the definition (2.5)
E = list(range(-6, 6)); DS = set(Delta)
def Phi(e, X): return frozenset(c2 for c2 in (-1,0,1) for c in X if e + c - 12*c2 in DS)
start = frozenset([0]); seen = {start}; todo = [start]
while todo:
    X = todo.pop()
    for e in E:
        Y2 = Phi(e, X)
        if Y2 and Y2 not in seen: seen.add(Y2); todo.append(Y2)
states = [frozenset([0]), frozenset([-1,0]), frozenset([0,1])]
need(seen == set(states), "reachable nonempty carry sets = X1,X2,X3")
Mc = [[sum(1 for e in E if Phi(e, X) == Z) for Z in states] for X in states]
need(Mc == [[5,3,3],[4,5,3],[4,4,4]], "transition table (2.6)")
def tauto(J):
    v = [1,0,0]; out = [1]
    for j in range(J):
        v = [sum(v[a]*Mc[a][b] for a in range(3)) for b in range(3)]; out.append(sum(v))
    return out
T = tauto(KMAX*22 + 60)
c13 = 12 if RED == "rec" else 13
need(T[0] == 1 and T[1] == 11, "t0=1, t1=11")
need(all(T[j+2] == c13*T[j+1] - 16*T[j] for j in range(len(T)-2)), "recurrence t_{j+2}=13t_{j+1}-16t_j (automaton)")
for j in range(1, 6):
    tb, _ = tbrute(j)
    need(tb == T[j], f"t_{j} brute {tb} = automaton {T[j]}")
    if RED == "rec": need(tb == (11 if j == 1 else c13*T[j-1] - 16*(T[j-2])), f"t_{j} = recurrence with {c13}")
# Lemma 2.3: lambda/12 < 31/32 <=> sqrt105 < 10.25 <=> 105*16 < 41^2 ; (31/32)^22 < 1/2
need(105*16 < 41**2, "lambda/12 < 31/32")
E22 = 21 if RED == "d21" else 22
need(F(31,32)**E22 < F(1,2), f"(31/32)^{E22} < 1/2")
# t_j < lambda^j: lambda = (13+sqrt105)/2 = 11.6234..; 11.6234 lies between the roots of x^2-13x+16, so it is below lambda
need(all(T[j]*10000**j < 116234**j for j in range(1, 200)), "t_j < 11.6234^j < lambda^j (j<200)")
lam_lo = F(116234, 10000); need(lam_lo**2 - 13*lam_lo + 16 < 0 and lam_lo > F(13, 2), "6.5 < 11.6234 < lambda (between the roots)")
def outer(K):
    s = 2**K + 1; Q = s*s; m = (s-1)//2
    H = {h % Q for h in range(-m, m+1)}
    if RED == "H": H.discard(m % Q)
    V = {k*s % Q for k in range(s)}; I = H | V; B = I - {0}
    return s, Q, m, I, B
for K in (2, 4, 6):
    s, Q, m, I, B = outer(K)
    need(len(I) == 2*s - 1, f"K={K} |I| = 2s-1")
    need({(a+b) % Q for a in I for b in I} == set(range(Q)), f"K={K} I+I = Z_Q")
    BB = {(a+b) % Q for a in B for b in B}; BD = {(a-b) % Q for a in B for b in B}
    need(all(x in BB and x in BD for x in range(Q) if x not in I), f"K={K} x notin I in B+B and B-B")
    need({(-x) % Q for x in I} == I, f"K={K} I = -I")
# explicit instances: Lemmas 2.5, 2.6, 2.7 and (2.13)
for K, d in [(2,1),(2,2),(2,3),(2,4),(4,1),(4,2),(6,1)]:
    s, Q, m, I, B = outer(K); n = 12**d; q = Q*n; ys = Y(d); rho = len(I)
    iQ = pow(n, -1, Q); iN = pow(Q, -1, n)
    crt = lambda a, y: (a*n*iQ + y*Q*iN) % q
    R = sorted({crt(0, y) for y in range(n)} | {crt(b, y) for b in B for y in ys})
    A = R + [r + q for r in R]
    need(len(A) == 2*(n + (rho-1)*6**d), f"(K,d)=({K},{d}) |A| = 2(n+(rho-1)6^d)")
    bR = bits(R); bA = bits(A)
    sR = 0; dR = 0; sA = 0; dA = 0
    for r in R: sR |= bR << r; dR |= bR << (q - r)
    for a in A: sA |= bA << a; dA |= bA << (2*q - a)
    m1 = (1 << q) - 1
    modsum = ((sR & m1) | (sR >> q)).bit_count()
    moddif = ((dR & m1) | (dR >> q)).bit_count()
    need(modsum == q, f"(K,d)=({K},{d}) Lemma 2.5 |(R+R) mod q| = q")
    need(moddif == rho*n + (Q-rho)*T[d], f"(K,d)=({K},{d}) Lemma 2.6 |(R-R) mod q| = {moddif} vs {rho*n + (Q-rho)*T[d]}")
    SA, DA = sA.bit_count(), dA.bit_count()
    need(SA >= 3*modsum and DA <= 4*moddif, f"(K,d)=({K},{d}) Lemma 2.7")
    print(f"instance K={K} d={d} q={q} |A|={len(A)} |A+A|={SA} |A-A|={DA} modsum={modsum} moddiff={moddif}")
# final chain for every even K <= KMAX (d = 22(K+2) or 21(K+2) in red d21)
tgt = (lambda K: F(2*K, K+1)) if RED == "target" else (lambda K: F(2*K, K+3))
ok = True
for K in range(2, KMAX+1, 2):
    s = 2**K + 1; Q = s*s; rho = 2*s - 1; d = E22*(K+2); n = 12**d; t = T[d]
    alpha = F((rho-1)*6**d, n); beta = F(t, n)
    c = alpha == F(1, 2**(21*K+43)) if E22 == 22 else alpha < F(1, 2)
    c = c and beta < F(31,32)**d < F(1, 2**(K+2)) and t * 10000**d < 116234**d
    sig = F(3*Q, 2) / (1 + alpha); dlt = 2*(rho + (Q-rho)*beta) / (1 + alpha)
    c = c and sig > Q and Q*beta < F(s, 2) and dlt < 5*s - 2 and s > 2**K
    # 2 log s/log(8s) > 2K/(K+3) <=> s^3 > 8^K (chain); target red 2K/(K+1) <=> s^(K+1-K)... general: s^(2(K+3)-2K... )
    a, b = tgt(K).numerator, tgt(K).denominator      # need 2 log s * b > a * log(8s)  <=> s^(2b) > (8s)^a
    c = c and s**(2*b) > (8*s)**a
    if not c: ok = False; print("FAIL chain at K =", K); break
need(ok, f"final chain C(A_K) > target for even K <= {KMAX}")
print(f"RESULT progA {'PASS' if not fails else 'FAIL'} red={RED} fails={len(fails)}")
