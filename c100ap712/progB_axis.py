#!/usr/bin/env python3
"""Program B (frequency part + root) for teorth/optimizationproblems#712 (100a). Own method,
no use of their pieces table, grid or curvature constant.

Claim checked: H(t) = sum_k w_k J0(r_k t) >= A = -105841348103372384 for every t >= 0, where
(a_k, b_k, w_k) are the 108 'W' lines and r_k = sqrt((a_k + b_k sqrt 33) / scale).
- Tail: Watson, Treatise 13.74: x (J0(x)^2 + Y0(x)^2) increases to 2/pi, so |J0(x)| <= sqrt(2/(pi x))
  for x > 0. Hence for t >= T: H(t) >= -sum |w_k| sqrt(2/(pi r_k T)); T is the least power of 2
  making this >= A (checked in arb).
- [0, T]: adaptive cover by intervals [c-h, c+h]: H(t) >= H(c) - h |H'(c)| - (h^2/2) M2, with
  H'(t) = -sum w_k r_k J1(r_k t) and M2 = sum |w_k| r_k^2 / 2 >= sup |H''| (|J0''| <= 1/2 from
  J0(x) = (1/pi) int_0^pi cos(x sin u) du); H(c), H'(c) enclosed by arb (python-flint, 128-bit balls);
  an interval that fails is bisected (max depth 40).
- Root: cutoff = positive root of (G-A) d^2 + (K+A) d - B, bracket checked by exact integers.

usage: progB_axis.py certificate.txt [red|none] [t0 t1]   (reds as in progA_axis.py; t0 t1 = integer chunk of [0,T])
"""
import sys, time
from flint import arb, ctx
ctx.prec = 128
K = 3259431439498837553; B = 1774026108646060329; G = 25766807536488664; A = -105841348103372384

def main():
    path = sys.argv[1]; red = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != 'none' else ''
    t0 = time.time(); f = open(path).read().split('\n'); scale = int(f[0])
    W = [tuple(int(x) for x in l.split(' ')[1:]) for l in f if l.startswith('W ')]
    Aval = A + (int(red.split(':')[1]) if red.startswith('Araise') else 0)
    if red == 'flip':
        i = max(range(len(W)), key=lambda k: abs(W[k][2])); W[i] = (W[i][0], W[i][1], -W[i][2])
    r = [((arb(a) + arb(b) * arb(33).sqrt()) / scale).sqrt() for a, b, _ in W]
    w = [arb(c) for _, _, c in W]
    absw = sum(abs(c) for _, _, c in W)
    print(f'shells={len(W)} G check sum w = {sum(c for _, _, c in W) == G}; r in [{min(r).mid().str(8)}, {max(r).mid().str(8)}]; sum|w|={absw:.4e}')
    tail = lambda T: -sum(abs(c) * (2 / (arb.pi() * rk * T)).sqrt() for (_, _, c), rk in zip(W, r))
    T = 1
    while not (tail(T) >= Aval): T *= 2
    print(f'tail: t >= T={T}: H >= {tail(T).mid().str(8)} > A={Aval}')
    M2 = sum(abs(c) * rk * rk for (_, _, c), rk in zip(W, r)) / 2   # |J0''| <= 1/2: J0''(x) = -(1/pi) int_0^pi sin^2(u) cos(x sin u) du
    def HdH(t):
        h = arb(0); d = arb(0)
        for wk, rk in zip(w, r):
            x = rk * t; h += wk * x.bessel_j(0); d -= wk * rk * x.bessel_j(1)
        return h, d
    a0 = int(sys.argv[3]) if len(sys.argv) > 3 else 0; a1 = int(sys.argv[4]) if len(sys.argv) > 4 else T
    stack = [(arb(i), arb(1)) for i in range(a1 - 1, a0 - 1, -1)]   # (left end, width), exact dyadics
    n = 0; bis = 0; worst = None; ok = True
    while stack:
        l, h = stack.pop(); n += 1
        c = l + h / 2; rad = h / 2
        hc, dc = HdH(c)
        lowH = hc - rad * abs(dc) - rad * rad * M2 / 2                 # Taylor, second order, remainder by M2
        if lowH >= Aval:
            m = lowH.lower() - Aval
            if worst is None or m < worst[0]: worst = (m, c.mid())
            continue
        if h < arb(2) ** -40: ok = False; print(f'FAIL near t={c.mid()}'); break
        bis += 1; stack.append((c, rad)); stack.append((l, rad))
    print(f'cover [{a0},{a1}) of [0,{T}]: intervals={n} bisections={bis}; least certified margin {worst[0].mid().str(6)} at t~{worst[1].mid().str(10)}' if worst else 'no interval')
    tag = 'B-axis' if (a0 == 0 and a1 >= T) else f'B-axis-chunk [{a0},{a1}) of T={T}'
    lo, hi, D = 549921200356063, 549921200356064, 10**15
    q = lambda x: (G - A) * x * x + (K + A) * x * D - B * D * D
    br = q(lo) < 0 < q(hi)
    print(f'bracket: {br}')
    print(f'RESULT {tag} {"PASS" if ok and br else "FAIL"} red={red or "none"} {time.time()-t0:.0f} s')

if __name__ == '__main__':
    main()
