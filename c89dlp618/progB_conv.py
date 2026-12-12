"""Program B, part 1 (own, stdlib only): JSON -> plain text for progB_hosts.c. Rounds r-matrix entries x10^7 half-even by integer arithmetic."""
import sys, gzip, json
d = json.load(gzip.open(sys.argv[1]))
def pairs(label):
    n, w = label.split(':'); w = w.split('(')[0]
    return int(n), [(int(w[i]) - 1, int(w[i + 1]) - 1) for i in range(0, len(w), 2)]
def rnd(v):
    if v == 0 or v == '0': return 0
    s = str(v); num, den = (s.split('/') + ['1'])[:2]; num, den = int(num), int(den)
    if den < 0: num, den = -num, -den
    q, r = divmod(num * 10**7, den)          # floor division, 0 <= r < den
    if 2 * r > den or (2 * r == den and q % 2 == 1): q += 1
    return q
out = [str(len(d['types']))]
for tl, fls, R in zip(d['types'], d['flags'], d['r_matrices']):
    k, te = pairs(tl)
    out.append(f"{k} {len(fls)} {len(R[0])} {len(te)} " + ' '.join(f"{a} {b}" for a, b in te))
    for fl in fls:
        n, fe = pairs(fl); out.append(f"{n} {len(fe)} " + ' '.join(f"{a} {b}" for a, b in fe))
    for row in R: out.append(' '.join(str(rnd(v)) for v in row))
sys.stdout.write('\n'.join(out) + '\n')
