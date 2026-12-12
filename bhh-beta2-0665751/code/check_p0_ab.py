"""D4 s56 cross-check: per-element P0 enclosures of program A (p0_harness, A's own prob()) and program B2 (gapsplit_b2.prob) must
overlap element by element (both enclose the same number). red: B2 with the cell bound b' raised by 1/64 -> must FAIL.
usage: check_p0_ab.py i1 i2 i3 xi red"""
import sys, subprocess, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import gapsplit_b2 as g
i1, i2, i3 = map(int, sys.argv[1:4]); xi = float(sys.argv[4]); red = int(sys.argv[5])
out = subprocess.run([os.path.join(here, 'p0_harness'), *sys.argv[1:5]], capture_output=True, text=True).stdout
A = np.array([[float(x) for x in l.split()] for l in out.strip().splitlines()])
a, b, s = i1 / 16, i2 / 16, i3 / 16; cell = (a, a + 1 / 16, b, b + 1 / 16 + (1 / 64 if red else 0), s, s + 1 / 16); hp = 2.0 ** -10
lg = a + hp * np.repeat(np.arange(64), 64); sg = s + hp * np.tile(np.arange(64), 64); E = lg.size
R0, lo0, hi0 = g.rows(cell, ('empty', lg + hp), [(lg, lg + hp)], sg, sg + hp, False, E)
T = (lg - g.CC - xi) / g.KAP - (sg + hp) - g.MARG; ok = T > 0; oin = (lg <= T - g.MARG).astype(int)
lo, hi = g.prob(R0, lo0, hi0, Dp=(lg, np.zeros(E), np.where(ok, T, 0.0)), Lp=3 - oin); lo, hi = np.where(ok, lo, 0), np.where(ok, hi, 0)
bad = int(np.sum((lo > A[:, 1]) | (A[:, 0] > hi)))
w = g.PIL * ((lg + hp) ** 2 - lg ** 2)
print("RESULT check_p0_ab cell %d %d %d xi=%.10f red=%d elements=%d disjoint=%d A_P0lo=%.9e B2_P0lo=%.9e -> %s" % (
    i1, i2, i3, xi, red, E, bad, np.sum(w * A[:, 0]), np.sum(w * lo), "PASS" if bad == 0 else "FAIL"))
