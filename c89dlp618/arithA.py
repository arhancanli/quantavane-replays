"""Arithmetic A (own, python-flint arb, 400 bits): closed form of the neighbourhood lemma and the substitution chain.
Usage: arithA.py [six_num six_den target_num target_den]. RESULT A_ARITH PASS/FAIL."""
import sys
from fractions import Fraction
from math import comb
from flint import arb, ctx
ctx.prec = 400
six = Fraction(8280981029, 250000000000000) if len(sys.argv) < 3 else Fraction(int(sys.argv[1]), int(sys.argv[2]))
target = Fraction(42389, 25000000000000) if len(sys.argv) < 5 else Fraction(int(sys.argv[3]), int(sys.argv[4]))
L, gam = Fraction(19779979, 10**11), Fraction(982563, 10**4)
a = L / gam; assert a == Fraction(19779979, 9825630000000)
A = lambda f: arb(f.numerator) / arb(f.denominator)
def lemma(x, y, m=7):   # (x^{-1/(m-1)} + y^{-1/(m-1)})^{-(m-1)}
    e = arb(1) / (m - 1)
    return ((A(x) ** (-e) + A(y) ** (-e)) ** (-(m - 1)))
c67 = lemma(a, six)
# closed form = min_t x t^7 + y (1-t)^7 : evaluate at the stationary point t* = y^(1/6)/(x^(1/6)+y^(1/6))
ta = A(six) ** (arb(1) / 6) / (A(a) ** (arb(1) / 6) + A(six) ** (arb(1) / 6))
val = A(a) * ta ** 7 + A(six) * (1 - ta) ** 7
print('F57 >=', a, '~', float(a)); print('F67 >= (lemma)', c67.mid().str(20), ' stationary value', val.mid().str(20))
okform = (val - c67).abs_upper() < arb(10) ** -100
claimed67 = Fraction(108516174651, 10**18)
ok67 = c67 > A(claimed67)
c77 = c67 / 64                                # equal inputs: 2^{1-m} a
ok77 = c77 > A(target)
print('C89d >= (lemma twice)', c77.mid().str(20), '; target', float(target), '; F67 claim', float(claimed67), 'holds', ok67)
print('ratio to 1/C(491,6):', float(target * comb(491, 6)))
ok = okform and ok67 and ok77
print('RESULT A_ARITH', 'PASS' if ok else 'FAIL', f'six={six} target={target}')
sys.exit(0 if ok else 1)
