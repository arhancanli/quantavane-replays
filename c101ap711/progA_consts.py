"""101a [Mil2026b] replay, program A: the numerical conditions of PROOF.md, re-derived from the TEXT
(not from verify.py), in exact Fraction arithmetic. Square roots by integer isqrt upper enclosures,
log 2 by the series sum 1/(k 2^k) (all terms positive, so a truncation is a lower bound).
usage: progA_consts.py certificate.json [red]   red in: tau Y loss P stab q"""
import json, sys
from fractions import Fraction as F
from math import isqrt

TEXT = dict(tau=".49", D="2.55", Y="3.55", A=".695", B=".22", K=2048, S=2**21, R=2**18, t=".115", f=".43",
            L=".53", J="2.01", loss=".0041", c=".052", z=".0018", a="2.45", b="2.76", root_bound=".028", P=".0016",
            stability=".00014", trim=".10", aux_deficit=".07", ordinary_deficit=".004", aux_threshold=".39",
            ordinary_threshold=".342", k=".77", q=".0001")
REDS = dict(tau=".50", Y="3.70", loss=".0040", P=".0015", stab=".00013", q=".01")

def sqrt_up(x, digits=30):
    x = F(x); s = 10**digits
    v = F(isqrt(x.numerator * s * s // x.denominator) + 1, s)
    assert v * v >= x
    return v

def main():
    cert = json.load(open(sys.argv[1]))
    red = sys.argv[2] if len(sys.argv) > 2 else None
    p = {}
    for key, val in TEXT.items():
        p[key] = F(val)
        assert F(cert[key]) == p[key], ("certificate differs from PROOF.md text", key)
    if red:
        p[{"stab": "stability"}.get(red, red)] = F(REDS[red])
    tau, D, Y, A, B, K, S, R = (p[x] for x in "tau D Y A B K S R".split())
    t, f, L, J, lam, c, z, a, b = (p[x] for x in "t f L J loss c z a b".split())
    w0, P, stab, trim, ea, eo, ta, to, k, q = (p[x] for x in
        "root_bound P stability trim aux_deficit ordinary_deficit aux_threshold ordinary_threshold k q".split())
    r = F(cert["cutoff"])
    X = A / K                      # max x_i and max l_i, by (3) with s >= K
    fails = []; n = 0
    def need(ok, label):
        nonlocal n
        n += 1
        if not ok: fails.append(label)
    # Section 2
    need(r == 2**60 and r == R * S * S and S / K == 1024, "S2 scale: r = R S^2 = 2^60, S/K = 2^10")
    need(F(99, 100) - 2 * tau >= F(1, 100), "S2 counting: .99 - 2 tau >= .01")
    need(F(99, 100) * r - 1 > 2 * tau * r, "S2 b0 = floor(.99r) > 2 tau r")
    need(1 / tau + F(1, 2) <= D, "S2 p0 + 1/2 <= D with p0 <= 1/tau")
    need(F(5, 2) + (1 - tau) / tau <= Y, "S2 sum l <= (p0+1/2) + (2 - tau p0) <= Y")
    e0 = int(100 * D)              # .01 e0 <= D
    need(e0 <= 255 and K - e0 - 1 >= K / 4, "S2 e0 <= 255 and set-aside >= K/4")
    need(A * A <= 4 * B, "S2 Q_i <= a_i^2 needs A^2 <= 4B")
    log2_lo = sum(F(1, j * 2**j) for j in range(1, 80))
    width = Y / A + A * D / (4 * B) - F(1, 4)
    need(width < 10 * log2_lo, "S2 width: Y/A + AD/(4B) - 1/4 < 10 log 2 = log(S/K)")
    need(4 * A / K < F(39, 1000)**2, "S2 lists >= .039r: 4A/K < .039^2")
    # Section 3
    need(9 * (t - 5 * X) > 1, "S3 high arrivals <= 9d: 9(t - 5A/K) > 1")
    # (4): convex in m on [0,9x]; at m=9x numerator <= (81/2-9+1)x^2 + (9/2-1)x/r <= 36x^2 (1/r <= x), at m=0 <= x^2
    need(36 / (1 - X) <= 37 and X <= F(1, 37), "S3 (4): 36 x^2/(1-x) <= 37 x^2 for x <= A/K")
    need(t <= F(1, 3), "S3 q^2 + t(1-q^2) <= q on [1/2,1] needs t <= 1/3")
    need(2 / (1 - X) < J, "S3 representative density 2/(1-A/K) < J")
    need(L > F(1, 2), "S3 filter threshold (L-1/2)/2 > 0")
    elig = J * Y * (A * A + 1 / R) / (K * K * F(1, 2) * (L - F(1, 2))) + 37 * B / K
    need(elig < lam, "S3 lambda: JY(A^2+1/R)/(K^2 (L-1/2)/2) + 37B/K < lambda")
    need(t * c - lam >= z, "S3 choice 1: t c - lambda >= z")
    # Section 4
    need(1 - X - f - L > F(39, 1000), "S4 independence number: 1 - A/K - f - L > .039")
    need(b >= J + F(3, 4), "S4 b >= J + .75 (rep hits J T, same-row .75 T)")
    # Section 5
    need(a * A / (4 * f) + 2 * b * X < 1, "S5 pi_i < 1")
    C = a * Y / (4 * f) + 4 * b * D / K
    eta = ((1 + C)**2 + (C + 1) / K) / (2 * R)
    g2 = a * a * B / (4 * f)                      # g^2 exact
    g_up = sqrt_up(g2)
    m = a - 1 / L - g2 / 2                       # exact
    e_up = J * sqrt_up(1 / f) * (D * sqrt_up(1 / (R * K)) + sqrt_up(B**3) / K)
    d_star = 2 * J * J * (D * D / F(2**60) + B * B / (K * K))
    need(m > F(179, 1000), "S5 m = a - 1/L - g^2/2 > .179")
    def quad(u, zz):
        d0 = 2 * b * B / K + u
        j = 2 * e_up / L + g_up * d0
        k0 = eta + d_star + e_up**2 / L + (d0 * d0 + zz * zz) / 2
        return j, k0
    j1, k1 = quad(F(0), z)
    need(-m * w0 * w0 + j1 * w0 + k1 < 0 and -2 * m * w0 + j1 < 0, "S5 bullet 1: quadratic negative, decreasing at w=.028")
    Pw = (w0 + e_up)**2 / L + b * 4 * sqrt_up(f * B) * w0 / K + d_star
    need(Pw < P, "S5 bullet 1: P <= (w+e)^2/L + b 4 sqrt(fB) w/K + d < .0016")
    need(P < (1 - 1 / (R * K)) * z - z * z / 2 - 1 / R, "S5 (8): .0016 < (1-1/(RK)) z - z^2/2 - 1/R")
    j2, k2 = quad(lam, F(0))
    cap = k2 + j2 * j2 / (4 * m)
    need(cap < stab, "S5 bullet 2: k0 + j^2/(4m) < .00014")
    # Section 6
    tot = c + 25 * 2 * stab                        # E|W\G0|/r + 25 E Z < .052 + 25(.00028)
    need(tot <= F(59, 1000), "S6 .052 + 25(.00028) <= .059")
    need(tot / 25 < F(24, 10000), "S6 X < .059/25 < .0024")
    need(1 / trim <= 10, "S6 pruning at most 10 X r (threshold .10)")
    need(F(1, 100) + tot <= ea, "S6 deficit <= .01 + 25V + |W\\G0|/r + 10X < .07 (sqrt V <= .01 + 25 V)")
    need(X + X / trim < eo, "S6 ordinary trim: 11 A/K < .004")
    load, aux, ordl = F(27, 100), F(15, 100), F(39, 1000)
    need(load > 2 * t, "S6 third moment: .27 > 2t")
    bad = F(24, 10000) / aux**2 + Y * X * X / (aux**3 * load * (load - t) * (load - 2 * t))
    need(bad < F(18, 100), "S6 failure probability < .18 (< 1 suffices)")
    need(1 - ea - 2 * trim >= aux and 1 - eo - 2 * t >= load + ordl, "S6 auxiliary rows are cliques: lists after two aux points")
    # Section 7
    need(1 - ea - max(2 * ta, ta + 2 * trim) >= aux, "S7 aux lists: .93 - max(.78, .59) >= .15")
    need(1 - eo - max(2 * to, to + 2 * t) >= load + ordl, "S7 ordinary lists: .996 - max(.684, .572) >= .309")
    for th, e in ((ta, ea), (to, eo)):
        need(2 * (1 + k) * (th - k * e - q - 1 / (2 * r)) > 1, "S7 n < n0 contradiction, theta=%s" % th)
    need(2 * q * r >= 1, "S7 n0 >= 1 at d = 0")
    net = min(ta - k * ea, to - k * eo) - q
    need(3 * net > 1, "S7 each arrival pays > r/3")
    left = to - ea - 2 * (k * ea + q)
    need(left > 0 and left * left > ea * ea + 1 / r, "S7 compatible pair: (.342-.07-2(.07k+q))^2 > .07^2 + 1/r")
    print("width %.9f elig %.9f m %.9f e* %.3e eta %.3e d* %.3e Pw %.9f cap %.9f bad %.6f net %.6f" %
          tuple(float(x) for x in (width, elig, m, e_up, eta, d_star, Pw, cap, bad, net)))
    for l in fails: print("FAILED:", l)
    print("RESULT A-consts %s red=%s %d conditions, %d failed" % ("FAIL" if fails else "PASS", red, n, len(fails)))
    return 1 if fails else 0

sys.exit(main())
