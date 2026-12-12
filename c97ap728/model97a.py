# MODEL (float64, not a proof): h(x) = int psiEff(t) cos(2 pi x t) dt + sum_k a_k 1{|x|<y_k}; find max |h| on [0, XMAX].
import sys, json, numpy as np
from scipy.special import sici
c = json.load(open(sys.argv[1])); XMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 64.0
t = np.array(c['t'], float) / c['DT']; p = np.array(c['p'], float) / c['DP']
y = np.array(c['y'], float) / c['DP']; a = np.array(c['a'], float) / c['DP']; T = t[-1]
def h(x):
    x = np.atleast_1d(x).astype(float); w = 2 * np.pi * x
    out = np.empty_like(x)
    for i0 in range(0, len(x), 4096):
        ww = w[i0:i0+4096][:, None]
        s = np.diff(p) / np.diff(t)
        A = (p[1:] * np.sin(ww * t[1:]) - p[:-1] * np.sin(ww * t[:-1])) / ww + s * (np.cos(ww * t[1:]) - np.cos(ww * t[:-1])) / ww**2
        out[i0:i0+4096] = 2 * (np.sin(ww[:, 0]) / ww[:, 0] + A.sum(1))
    xx = x[:, None]
    si = sici(2 * np.pi * T * (y + xx))[0] + sici(2 * np.pi * T * (y - xx))[0]
    out += (a * ((np.abs(xx) < y) - si / np.pi)).sum(1)
    return out
xs = np.arange(1e-6, XMAX, 2e-4); hv = h(xs)
i = np.argmax(np.abs(hv)); print('grid', len(xs), 'max|h|', abs(hv[i]), 'at', xs[i], 'sign', np.sign(hv[i]))
B = 11750175505 / 1e10
# refine local maxima of |h| above B - 1e-6
idx = np.where((np.abs(hv[1:-1]) >= np.abs(hv[:-2])) & (np.abs(hv[1:-1]) >= np.abs(hv[2:])) & (np.abs(hv[1:-1]) > B - 1e-4))[0] + 1
best = []
for j in idx:
    lo, hi = xs[j-1], xs[j+1]
    for _ in range(60):
        m1, m2 = lo + (hi-lo)/3, hi - (hi-lo)/3
        if abs(h(m1)[0]) < abs(h(m2)[0]): lo = m1
        else: hi = m2
    best.append((abs(h((lo+hi)/2)[0]), (lo+hi)/2))
best.sort(reverse=True)
print('n local maxima above B-1e-4:', len(best)); [print('  peak |h| %.13f at x=%.9f  B-|h| = %.3e' % (v, x, B - v)) for v, x in best[:12]]
print('h(0+) =', h(1e-9)[0], ' sum|a| =', np.abs(a).sum(), ' T =', T)
