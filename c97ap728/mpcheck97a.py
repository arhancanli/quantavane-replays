# MODEL spot values of h(x) at 50 digits (mpmath; not interval arithmetic).
import sys, json, mpmath as mp
mp.mp.dps = 50
c = json.load(open(sys.argv[1]))
t = [mp.mpf(v) / c['DT'] for v in c['t']]; p = [mp.mpf(v) / c['DP'] for v in c['p']]
y = [mp.mpf(v) / c['DP'] for v in c['y']]; a = [mp.mpf(v) / c['DP'] for v in c['a']]; T = t[-1]
def h(x):
    x = mp.mpf(x); w = 2 * mp.pi * x
    if x == 0:
        core = 2 * (1 + sum((p[j] + p[j+1]) / 2 * (t[j+1] - t[j]) for j in range(len(t) - 1)))
    else:
        core = 2 * mp.sin(w) / w
        for j in range(len(t) - 1):
            s = (p[j+1] - p[j]) / (t[j+1] - t[j])
            core += 2 * ((p[j+1] * mp.sin(w * t[j+1]) - p[j] * mp.sin(w * t[j])) / w + s * (mp.cos(w * t[j+1]) - mp.cos(w * t[j])) / w**2)
    tail = sum(a[k] * ((1 if abs(x) < y[k] else 0) - (mp.si(2 * mp.pi * T * (y[k] + x)) + mp.si(2 * mp.pi * T * (y[k] - x))) / mp.pi) for k in range(len(y)))
    return core + tail
for x in sys.argv[2:]:
    print('x', x, 'h', mp.nstr(h(x), 16))
