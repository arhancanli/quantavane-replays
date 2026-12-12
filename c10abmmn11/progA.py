#!/usr/bin/env python3
"""Program A (exact, sympy): replay of the Koenig counterexample in [BMMN2011] Braverman, Makarychev, Makarychev, Naor,
arXiv:1103.6161 (GroKri.tex read as text; Section 4, Lemma 4.1, Lemma 4.3, Theorem 4.4, the computational core of
Theorem 1.1 'K_G < pi/(2 log(1+sqrt2)) - eps0'). Derived HERE from the definition of F (not by transcribing the
paper's derivative formulas): F(u1,u2) = 4 int int e^{-(x^2+y^2)/2} Psi(u1 h5(x), u2 h5(y); xy) dx dy with
Psi(a,b;c) = int_a^inf int_b^inf e^{-(s^2+t^2)/2} sin(c+st) ds dt. Partials of Psi at a=b=0 by Leibniz + sympy;
the outer Gaussian-trig integrals by the exact rule  int e^{-y^2/2} y^k e^{ixy} dy = (-i d/dx)^k sqrt(2pi) e^{-x^2/2}.
Also: the generating-function route of Lemma 4.1 (coefficient extraction, exact rationals).
usage: python3 -I progA.py [--red h3|coef|sign]"""
import sys
import sympy as sp
RED = sys.argv[sys.argv.index("--red")+1] if "--red" in sys.argv else None
x, y, s, t, a, b, c, u = sp.symbols('x y s t a b c u', real=True)
fails = []
def need(cnd, msg):
    print(("ok   " if cnd else "FAIL ") + msg)
    if not cnd: fails.append(msg)
m = 3 if RED == "h3" else 5
hdef = sp.simplify((-1)**m / sp.sqrt(2**m * sp.factorial(m) * sp.sqrt(sp.pi)) * sp.exp(x**2) * sp.diff(sp.exp(-x**2), x, m))
h5p = (4*x**5 - 20*x**3 + 15*x) / (2*sp.pi**sp.Rational(1, 4)*sp.sqrt(15))
need(sp.simplify(hdef - h5p) == 0, "h5 from (4.1) equals the printed polynomial")
h = sp.expand(hdef)
G = lambda p: sp.integrate(sp.expand(p) * sp.exp(-x**2), (x, -sp.oo, sp.oo))
need(sp.simplify(G(h**2) - 1) == 0, "orthonormal: int e^{-x^2} h5^2 = 1")
I4 = sp.simplify(G(h**4)); need(sp.simplify(I4 - 4653/sp.sqrt(sp.pi)) == 0, f"(4.2) int e^{{-x^2}} h5^4 = 4653/sqrt(pi)  [got {I4}]")
I4half = sp.simplify(sp.integrate(sp.expand(h**4) * sp.exp(-x**2/2), (x, -sp.oo, sp.oo)))
print("note: with e^{-x^2/2} (as written in the proof's 1/14400 line) the integral is", I4half, "-> that line is a typo for e^{-x^2}")
def trig_rule(poly_y, kind):   # int e^{-y^2/2} poly(y) {cos,sin}(xy) dy as a function of x, exact
    base = sp.sqrt(2*sp.pi) * sp.exp(-x**2/2); P = sp.Poly(sp.expand(poly_y), y); tot = 0
    for (k,), co in P.terms():
        F_k = sp.expand(sp.diff(base, x, k) * (-sp.I)**k)      # int e^{-y^2/2} y^k e^{ixy} dy
        tot += co * (sp.re(F_k) if kind == "cos" else sp.im(F_k))
    return sp.simplify(tot)
def outer(px, py, kind):   # int int e^{-(x^2+y^2)/2} px(x) py(y) trig(xy) dx dy
    inner = trig_rule(py, kind)
    return sp.simplify(sp.integrate(sp.expand(px * inner) * sp.exp(-x**2/2), (x, -sp.oo, sp.oo)))
need(sp.simplify(outer(h**2, h.subs(x, y)**2, "cos") - 49*sp.sqrt(2)) == 0, "(4.3) mixed power = 49 sqrt2")
need(sp.simplify(trig_rule(h.subs(x, y), "sin") - sp.sqrt(2*sp.pi)*sp.exp(-x**2/2)*h) == 0, "(4.15) int e^{-y^2/2} h5(y) sin(xy) dy = sqrt(2pi) e^{-x^2/2} h5(x)")
# generating-function route (coefficients)
# exact coefficient of prod u_i^5 in exp(sum_{i<j} u_i u_j): sum over 6 pair-multiplicities with row sums 5
from fractions import Fraction
from math import factorial
coef = Fraction(0)
for m01 in range(6):
  for m02 in range(6-m01):
    m03 = 5 - m01 - m02
    for m12 in range(6-m01):
      m13 = 5 - m01 - m12
      m23 = 5 - m02 - m12
      if min(m03, m13, m23) < 0 or m03 + m13 + m23 != 5: continue
      coef += Fraction(1, factorial(m01)*factorial(m02)*factorial(m03)*factorial(m12)*factorial(m13)*factorial(m23))
need(coef == Fraction(517, 1600), f"coefficient of u1^5..u4^5 = {coef} (paper 517/1600)")
U1, U2, V1, V2 = sp.symbols('U1 U2 V1 V2')
# degree-20 part of exp(U1U2+V1V2) cos((U1+U2)(V1+V2)): terms (U1U2+V1V2)^k/k! * (-1)^j z^(2j)/(2j)! with 2k+4j = 20
zz = (U1+U2)*(V1+V2)
ser = sp.expand(sum((U1*U2+V1*V2)**k/sp.factorial(k) * (-1)**j * zz**(2*j)/sp.factorial(2*j) for j in range(6) for k in [10-2*j]))
co2 = sp.Poly(ser, U1, U2, V1, V2).coeff_monomial(U1**5*U2**5*V1**5*V2**5)
need(co2 == sp.Rational(49, 14400), f"coefficient of u1^5u2^5v1^5v2^5 in e^(u1u2+v1v2)cos(..) = {co2} (paper 49/14400)")
# partial derivatives of Psi at (0,0) as A_s sin c + A_c cos c (polynomials in nothing: exact numbers)
def dPsi(i, j):
    # i>=1, j>=1: d_a d_b Psi = e^{-(a^2+b^2)/2} sin(c+ab)
    if i >= 1 and j >= 1:
        return sp.diff(sp.exp(-(a**2+b**2)/2)*sp.sin(c+a*b), a, i-1, b, j-1).subs({a: 0, b: 0})
    if j == 0:   # d_a Psi(a,0) = - int_0^inf e^{-(a^2+t^2)/2} sin(c+at) dt
        g = sp.diff(-sp.exp(-(a**2+t**2)/2)*sp.sin(c+a*t), a, i-1).subs(a, 0)
        return sp.simplify(sp.integrate(sp.expand(g), (t, 0, sp.oo)))
    return dPsi(j, i)
def dF(i, j):   # d^{i+j}F/du1^i du2^j (0,0) = 4 int int e^{..} h(x)^i h(y)^j dPsi(i,j)(c=xy)
    d = sp.expand(dPsi(i, j)); As = d.coeff(sp.sin(c)); Ac = d.coeff(sp.cos(c))
    need(sp.simplify(d - As*sp.sin(c) - Ac*sp.cos(c)) == 0, f"dPsi({i},{j}) = As sin c + Ac cos c")
    hy = h.subs(x, y); tot = 0
    if As != 0: tot += As * outer(h**i, hy**j, "sin")
    if Ac != 0: tot += Ac * outer(h**i, hy**j, "cos")
    return sp.simplify(4*tot)
F20, F11 = dF(2, 0), dF(1, 1)
need(sp.simplify(F20 + 4*sp.sqrt(2*sp.pi)) == 0, f"F_uu(0,0) = -4 sqrt(2pi)  [got {F20}]")
need(sp.simplify(F11 - 4*sp.sqrt(2*sp.pi)) == 0, f"F_u1u2(0,0) = 4 sqrt(2pi)  [got {F11}]")
phi2 = sp.simplify(2*F20 + 2*F11); need(phi2 == 0, "phi''(0) = 0")
F40, F13, F22 = dF(4, 0), dF(1, 3), dF(2, 2)
print("F_40 =", sp.simplify(F40), " F_13 =", sp.simplify(F13), " F_22 =", sp.simplify(F22))
need(sp.simplify(F40 - 93060*sp.sqrt(2)) == 0 and sp.simplify(F13 + 18612*sp.sqrt(2)) == 0 and sp.simplify(F22 - 196*sp.sqrt(2)) == 0,
     "(4.18)-(4.20) partials 93060 sqrt2, -18612 sqrt2, 196 sqrt2")
w = (2, 8, 6) if RED != "coef" else (2, 6, 8)
phi4 = sp.simplify(w[0]*F40 + w[1]*F13 + w[2]*F22)   # phi=F(eta,eta), F symmetric
need(sp.simplify(phi4 - 38400*sp.sqrt(2)) == 0, f"phi''''(0) = 38400 sqrt2  [got {phi4}]")
c4 = phi4 / 24; need((c4 > 0) if RED != "sign" else (c4 < 0), f"eta^4 coefficient {c4} > 0, i.e. B_K(f_eta,f_eta) > B_K(f_0,f_0) for small eta")
need(sp.simplify(sp.asin(sp.I) - sp.I*sp.log(1+sp.sqrt(2))) == 0, "arcsin(i) = i log(1+sqrt2) (phi(0) = 4 pi log(1+sqrt2))")
print(f"RESULT progA {'PASS' if not fails else 'FAIL'} red={RED} fails={len(fails)}")
