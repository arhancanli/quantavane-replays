"""Sum program B2's certified per-cell gains (BCELL lines, gain_lo %.17e) in exact rationals over DISTINCT cells that are in
top164.txt (the cell list of program A), round down. usage: combine_b2.py 'glob' [threshold]"""
import sys, glob, re
from fractions import Fraction
allowed = {tuple(l.split()[:3]) for l in open('top164.txt') if l.strip()}
seen = {}
for fn in sorted(glob.glob(sys.argv[1])):
    for ln in open(fn):
        m = re.match(r"BCELL (\d+) (\d+) (\d+) .*gain_lo=(\S+) pairs", ln)
        if m:
            k = m.group(1, 2, 3)
            if k not in allowed: print("REJECT cell not in A list", k); continue
            seen[k] = min(seen.get(k, Fraction(10)), Fraction(float(m.group(4))))   # duplicate runs: keep the smaller
tot = sum((max(v, Fraction(0)) for v in seen.values()), Fraction(0)); g = float(tot) - 1e-15
b5 = Fraction(665627283866, 10**12) + tot; b5_12 = Fraction(int(b5 * 10**12), 10**12)   # exact, floor at 12 digits
thr = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-4
print("RESULT combine_b2 cells=%d certified_gain=%.12e G=Aval+gain>=%.10f B5>=%.10f gain>=%.1e:%s B5_exact_floor12=%.12f" % (len(seen), g, 0.0005335768 + g, 0.665627283866 + g, thr, "PASS" if g >= thr else "NOT-YET", float(b5_12)))
