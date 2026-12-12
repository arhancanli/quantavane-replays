"""Sum program A's certified per-cell gains (CELL lines, gain_lo printed %.17e = exact doubles) in exact rationals, round down.
B5_new = B5_holder (0.665627283866 = the holder's 0.66562728386664149, rounded down at 12 digits) + gain.
Duplicate cells (a cell printed by more than one run): the SMALLEST certified gain is kept (referee fix 3, 12 Dec 2026).
A cell with a negative total gain is dropped (its pairs are simply not replaced), so each cell contributes max(0, gain_C)."""
import sys, glob, re
from fractions import Fraction
seen, dup, tot = {}, 0, Fraction(0)
for fn in sorted(glob.glob(sys.argv[1])):
    for ln in open(fn):
        m = re.match(r"CELL (\d+) (\d+) (\d+) .*gain_lo=(\S+) pairs", ln)
        if m:
            k, v = m.group(1, 2, 3), Fraction(float(m.group(4)))
            if k in seen: dup += 1
            seen[k] = min(seen.get(k, v), v)
for v in seen.values(): tot += max(v, Fraction(0))
g = float(tot) - 1e-15
b5 = Fraction(665627283866, 10**12) + tot; b5_12 = Fraction(int(b5 * 10**12), 10**12)   # exact, floor at 12 digits
print("RESULT combine_a cells=%d dup=%d certified_gain=%.12e G=Aval+gain>=%.10f B5>=%.10f B5_exact_floor12=%.12f" % (len(seen), dup, g, 0.0005335768 + g, 0.665627283866 + g, float(b5_12)))
