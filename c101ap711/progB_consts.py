"""101a [Mil2026b] replay, program B: same conditions, written separately, evaluated with python-flint:
fmpq (exact rationals) where no root/log occurs, arb balls (256 bits) otherwise; comparisons of arb balls are
certified (True only if they hold for every point of both balls). The quadratic of (10) is handled through its
largest root and its maximum, not by evaluation at a point.
usage: progB_consts.py certificate.json [red]"""
import json, sys
import flint
from flint import fmpq, arb
flint.ctx.prec = 256

def Q(s):
    s = str(s)
    if "." in s:
        ip, fp = s.split(".")
        return fmpq(int((ip or "0") + fp), 10**len(fp))
    return fmpq(int(s))

def A_(x): return arb(x.p) / arb(x.q)

REDS = {"tau": ("tau", ".50"), "Y": ("Y", "3.70"), "loss": ("loss", ".0040"), "P": ("P", ".0015"),
        "stab": ("stability", ".00013"), "q": ("q", ".01")}

def run(path, red):
    c = json.load(open(path))
    if red: c[REDS[red][0]] = REDS[red][1]
    v = {k: Q(x) for k, x in c.items()}
    r = v["cutoff"]; K, S, R = v["K"], v["S"], v["R"]
    tau, D, Y, Am, Bm = v["tau"], v["D"], v["Y"], v["A"], v["B"]
    t, f, L, J, lam, cc, z = v["t"], v["f"], v["L"], v["J"], v["loss"], v["c"], v["z"]
    a, b, w0, P, stab = v["a"], v["b"], v["root_bound"], v["P"], v["stability"]
    trim, ea, eo, th_a, th_o, kk, qq = (v["trim"], v["aux_deficit"], v["ordinary_deficit"], v["aux_threshold"],
                                        v["ordinary_threshold"], v["k"], v["q"])
    x = Am / K
    out = []
    def chk(name, ok): out.append((name, bool(ok)))
    one, half = fmpq(1), fmpq(1, 2)
    chk("scale", r == fmpq(2)**60 and R * S * S == r and S == 1024 * K)
    chk("counting", fmpq(99, 100) - 2 * tau >= fmpq(1, 100) and fmpq(99, 100) * r - 1 > 2 * tau * r)
    chk("D", one / tau + half <= D)
    chk("Y", half + one / tau + 2 - one <= Y)          # (p0 + 1/2) + (2 - tau p0), max at p0 = 1/tau
    chk("e0", (100 * D).floor() <= 255 and K - 256 >= K / 4)
    chk("kernel", Am * Am <= 4 * Bm)
    width = A_(Y / Am + Am * D / (4 * Bm) - fmpq(1, 4))
    chk("width", width < 10 * arb(2).log())
    chk("lists .039", 4 * Am / K < fmpq(39, 1000)**2)
    chk("high arrivals", 9 * (t - 5 * x) > 1)
    # (4) directly: sup over m in [0,9x] of the bracket, convex in m, so endpoints; 1/r replaced by x
    br = lambda mm: (mm * mm / 2 - mm * x + x * x + (mm / 2 - x) * x) / (1 - x)
    chk("(4) 37", max(br(fmpq(0)), br(9 * x)) <= 37 * x * x)
    chk("t<=1/3", 4 * (half - t - (1 - t) / 4) >= 0)       # q - t - (1-t) q^2 at q = 1/2, concave, zero at q = 1
    chk("J", 2 < J * (1 - x))
    chk("L", L > half)
    el = J * Y * (Am * Am + one / R) / (K * K * half * (L - half)) + 37 * Bm / K
    chk("lambda", el < lam)
    chk("choice 1", t * cc - lam >= z)
    chk("indep", 1 - x - f - L > fmpq(39, 1000))
    chk("b", b >= J + fmpq(3, 4))
    chk("pi<1", a * Am / (4 * f) + 2 * b * x < 1)
    C = a * Y / (4 * f) + 4 * b * D / K
    eta = ((1 + C)**2 + (C + 1) / K) / (2 * R)
    g = A_(a) * (A_(Bm) / A_(4 * f)).sqrt()
    m = A_(a - 1 / L) - g * g / 2
    e = A_(J) / A_(f).sqrt() * (A_(D) / A_(R * K).sqrt() + A_(Bm) * A_(Bm).sqrt() / A_(K))
    dd = 2 * J * J * (D * D / fmpq(2)**60 + Bm * Bm / (K * K))
    chk("m", m > A_(fmpq(179, 1000)))
    def jk(u, zz):
        d0 = A_(2 * b * Bm / K + u)
        return 2 * e / A_(L) + g * d0, A_(eta + dd) + e * e / A_(L) + (d0 * d0 + A_(zz * zz)) / 2
    j1, k1 = jk(fmpq(0), z)
    root = (j1 + (j1 * j1 + 4 * m * k1).sqrt()) / (2 * m)       # largest root of -m w^2 + j w + k0
    chk("root < .028", root < A_(w0))
    Pw = (A_(w0) + e)**2 / A_(L) + 4 * A_(b) * (A_(f * Bm)).sqrt() * A_(w0) / A_(K) + A_(dd)
    chk("P bound", Pw < A_(P))
    chk("(8)", P < (1 - one / (R * K)) * z - z * z / 2 - one / R)
    j2, k2 = jk(lam, fmpq(0))
    cap = k2 + j2 * j2 / (4 * m)
    chk("stability", cap < A_(stab))
    tot = cc + 50 * stab
    chk("S6 .059", tot <= fmpq(59, 1000) and tot / 25 < fmpq(24, 10000) and 1 / trim <= 10 and fmpq(1, 100) + tot <= ea)
    chk("S6 trim", 11 * x < eo and 1 / trim + 1 == 11)
    ld, ax = fmpq(27, 100), fmpq(15, 100)
    chk("third", ld > 2 * t)
    chk("ext", fmpq(24, 10000) / ax**2 + Y * x * x / (ax**3 * ld * (ld - t) * (ld - 2 * t)) < fmpq(18, 100))
    chk("aux clique", 1 - ea - 2 * trim >= ax and 1 - eo - 2 * t - ld >= fmpq(39, 1000))
    chk("S7 aux", 1 - ea - 2 * th_a >= ax and 1 - ea - th_a - 2 * trim >= ax)
    chk("S7 ord", 1 - eo - 2 * th_o - ld >= fmpq(39, 1000) and 1 - eo - th_o - 2 * t - ld >= fmpq(39, 1000))
    chk("n0", all(2 * (1 + kk) * (th - kk * de - qq - 1 / (2 * r)) > 1 for th, de in ((th_a, ea), (th_o, eo)))
              and 2 * qq * r >= 1)
    nt = min(th_a - kk * ea, th_o - kk * eo) - qq
    chk("r/3", 3 * nt > 1)
    lf = th_o - ea - 2 * (kk * ea + qq)
    chk("pair", lf > 0 and lf * lf > ea * ea + 1 / r)
    bad = [n for n, ok in out if not ok]
    print("root %s cap %s m %s" % (root.str(8), cap.str(8), m.str(8)))
    for n in bad: print("FAILED:", n)
    print("RESULT B-consts %s red=%s %d conditions, %d failed" % ("FAIL" if bad else "PASS", red, len(out), len(bad)))
    return 1 if bad else 0

sys.exit(run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None))
