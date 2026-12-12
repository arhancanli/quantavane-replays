# prog_b.py - 50a (PR #667): second, separately written check (numpy floats, no series at all).
# (1) Theorem 2.1 (exact Pauli law + fixed-sign triangle positivity) by brute-force statevector on random graphs with
#     triangles, random right-handed frames and angles in [0, pi/4]: exact <h_ij> vs the closed form, and the bounds (b).
# (2) F_0, F_theta, F_phi at given s by direct integration against the joint density of the two Gaussian DIRECTIONS:
#     q(s,t) = (2/pi)(1-s^2)^{3/2} I(s t),  I(a) = int_0^pi sin^2 u / (1 - a sin u)^3 du  (t = w1.w2), derived from the
#     correlated Gaussian density by integrating out both radii; tensor Gauss-Legendre in (theta1, theta2, dalpha).
# (3) the paper's edgewise lower bound R_lb(s) (Lemma 4.1) at many s from these values; min vs the claimed alpha.
# usage: python3 -I prog_b.py MODE [ALPHA_NUM ALPHA_DEN] [--json out.json] [--a a.json]
import sys, json, itertools
import numpy as np
from numpy.polynomial.legendre import leggauss
rng = np.random.default_rng(20261212)
PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
def op(n, i, M):
    out = np.array([[1]], complex)
    for k in range(n): out = np.kron(out, M if k == i else np.eye(2))
    return out
def pauli_law_test(trials=40, n=6):
    worst = 0.0; bad = 0
    for _ in range(trials):
        E = [e for e in itertools.combinations(range(n), 2) if rng.random() < 0.6]
        if not E: continue
        fr = []
        for i in range(n):
            Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            if np.linalg.det(Q) < 0: Q[:, 0] *= -1
            fr.append((Q[:, 0], Q[:, 1], Q[:, 2]))  # x, y, u with x cross y = u
        th = {e: rng.uniform(0, np.pi / 4) for e in E}
        sig = lambda i, v: sum(v[a] * op(n, i, PAULI[a]) for a in range(3))
        psi = np.array([1], complex)
        for i in range(n):
            w, V = np.linalg.eigh(sum(fr[i][2][a] * PAULI[a] for a in range(3))); psi = np.kron(psi, V[:, np.argmax(w)])
        for (i, j) in E:
            G = sig(i, fr[i][0]) @ sig(j, fr[j][0]); psi = np.cos(th[(i, j)]) * psi + 1j * np.sin(th[(i, j)]) * (G @ psi)
        Nb = {i: [k for k in range(n) if (min(i, k), max(i, k)) in th] for i in range(n)}
        ang = lambda a, b: th[(min(a, b), max(a, b))]
        for (i, j) in E:
            h = 0.5 * (np.eye(2 ** n) - sum(op(n, i, PAULI[a]) @ op(n, j, PAULI[a]) for a in range(3)))
            ex = np.real(psi.conj() @ h @ psi)
            Sij = [k for k in Nb[i] if k in Nb[j]]
            Ci = np.prod([np.cos(2 * ang(i, k)) for k in Nb[i] if k != j]); Cj = np.prod([np.cos(2 * ang(j, k)) for k in Nb[j] if k != i])
            Cin = np.prod([np.cos(2 * ang(i, k)) for k in Nb[i] if k != j and k not in Sij]); Cjn = np.prod([np.cos(2 * ang(j, k)) for k in Nb[j] if k != i and k not in Sij])
            A = Cin * Cjn * np.prod([np.cos(2 * ang(i, k) - 2 * ang(j, k)) for k in Sij]); B = Cin * Cjn * np.prod([np.cos(2 * ang(i, k) + 2 * ang(j, k)) for k in Sij])
            ZZ, YY = (A + B) / 2, (A - B) / 2; xi, yi, ui = fr[i]; xj, yj, uj = fr[j]; s2 = np.sin(2 * th[(i, j)])
            form = 0.5 * (1 - ui @ uj * ZZ - yi @ yj * YY + s2 * ((-yi @ xj) * Ci + (-xi @ yj) * Cj))
            worst = max(worst, abs(ex - form))
            ZZx = np.real(psi.conj() @ sig(i, ui) @ sig(j, uj) @ psi); YYx = np.real(psi.conj() @ sig(i, yi) @ sig(j, yj) @ psi)
            if not (ZZx >= Ci * Cj - 1e-12 and -1e-12 <= YYx <= 1 - ZZx + 1e-12 and abs(ZZx - ZZ) < 1e-10 and abs(YYx - YY) < 1e-10): bad += 1
    return worst, bad
def Ifun(a, nu=160):
    x, w = leggauss(nu); u = (x + 1) * np.pi / 2; w = w * np.pi / 2
    su = np.sin(u); return np.einsum('k,...k->...', w * su ** 2, 1.0 / (1 - a[..., None] * su) ** 3)
def Fvals(s, kappa, n=72, nd=72):
    x, w = leggauss(n); th = (x + 1) * np.pi / 2; wt = w * np.pi / 2 * np.sin(th); t = np.cos(th); st = np.sin(th)
    y, v = leggauss(nd); D = (y + 1) * np.pi / 2; vd = v / 2  # average over [0, pi]
    T = t[:, None, None] * t[None, :, None] + st[:, None, None] * st[None, :, None] * np.cos(D)[None, None, :]
    q = (2 / np.pi) * (1 - s * s) ** 1.5 * Ifun(s * T)
    Q0 = np.einsum('ijk,k->ij', q, vd); Q1 = np.einsum('ijk,k->ij', q, vd * np.cos(D))
    Dk = np.sqrt(st ** 2 + kappa ** 2 * t ** 2)
    def F(f0, f1): return 0.25 * (wt @ (np.outer(f0, f0) * Q0 + np.outer(f1, f1) * Q1) @ wt)
    F0 = -F(kappa * t / Dk, st / Dk); Fth = F(-st / Dk, kappa * t / Dk); Fph = F(np.zeros_like(t), np.ones_like(t))
    return F0, Fth, Fph, float(0.25 * wt @ Q0 @ wt)
PARAMS = {'general': (0.8, (28 / 53) ** 2, (45 / 53) ** 2, 2 * 28 * 45 / 53 ** 2, 0.079, 15539 / 25000, False),
          'iso': (1.0, (60 / 109) ** 2, (91 / 109) ** 2, 2 * 60 * 91 / 109 ** 2, 0.08, 497 / 800, False),
          'trifree': (0.7, 0.5, 0.5, 1.0, 0.062, 7821 / 12500, True)}
def Rlb(s, F0, Fth, Fph, p):
    kappa, s2, c2, S2, lam, _, tf = p
    if s <= 0:
        z = max(0.0, (-1 - 3 * s) / 2); U = lam * (1 - z); Ey = -s2 * Fth - c2 * Fph
        E = 1 + np.exp(-2 * U) * F0 + (0 if tf else min(0.0, Ey) * (1 - np.exp(-2 * U))) + np.sqrt(1 - np.exp(-2 * lam * z)) * np.exp(-U) * S2 * (Fth - Fph)
        return E / 2 / ((1 - 3 * s) / 2)
    E = 1 + F0 + (0 if tf else (1 - np.exp(-2 * lam)) * min(0.0, -s2 * Fth - c2 * Fph)); return E / 2 / ((1 - 3 * s) / 2)
def main():
    a = sys.argv[1:]; js = aj = None
    for flag in ('--json', '--a'):
        if flag in a:
            i = a.index(flag); v = a[i + 1]; del a[i:i + 2]
            if flag == '--json': js = v
            else: aj = v
    mode = a[0]
    if mode == 'selftest':
        from scipy.special import hyp2f1
        w, bad = pauli_law_test(); print('Theorem 2.1 statevector, 40 random 6-qubit graphs: max |exact - closed form| = %.2e, bound (b) violations = %d' % (w, bad))
        ok = w < 1e-10 and bad == 0; e1 = e2 = 0.0
        for s in (-0.9, -0.67, -0.3, 0.2):
            F0, Fth, Fph, mass = Fvals(s, 1.0); exact = np.pi / 4 * s * hyp2f1(0.5, 0.5, 2, s * s)
            F0b, _, _, _ = Fvals(s, 1.0, 96, 96); e1 = max(e1, abs(Fph - exact), abs(mass - 1)); e2 = max(e2, abs(F0 - F0b))
        print('kernel: max |F_phi - (pi/4) s 2F1(1/2,1/2;2;s^2)|, |mass-1| = %.2e ; F_0 grid 72 vs 96: %.2e' % (e1, e2))
        ok = ok and e1 < 1e-9 and e2 < 1e-9; print('SELFTEST %s' % ('PASS' if ok else 'FAIL')); return
    p = PARAMS[mode]; alpha = int(a[1]) / int(a[2]) if len(a) >= 3 else p[5]
    grid = sorted(set([round(-0.9 + 0.05 * i, 4) for i in range(25)] + [round(-0.69 + 0.002 * i, 4) for i in range(21)] + [-0.6701]))
    vals = {}; Rs = []
    for s in grid:
        if s == 0: continue
        F0, Fth, Fph, _ = Fvals(s, p[0]); vals[s] = (F0, Fth, Fph); Rs.append((Rlb(s, F0, Fth, Fph, p), s))
    m, sm = min(Rs); print('mode=%s alpha=%.8f: min R_lb over %d points in [-0.9, 0.3] = %.8f at s = %.4f' % (mode, alpha, len(Rs), m, sm))
    if aj:
        A = json.load(open(aj))['points']; worst = 0.0; outside = 0
        for k, r in A.items():
            s = float(k); F0, Fth, Fph = vals.get(s) or Fvals(s, p[0])[:3]
            for name, val in (('F0', F0 if s < 0 else -F0), ('Fth', Fth), ('Gphi', abs(Fph))):
                lo, hi = r[name]; worst = max(worst, lo - val, val - hi); outside += not (lo - 1e-9 <= val <= hi + 1e-9)
        print('cross-check vs prog_a enclosures at %d points: outside(1e-9) = %d, max excursion = %.2e' % (len(A), outside, worst))
    if js: json.dump({str(s): v for s, v in vals.items()}, open(js, 'w'))
    print(('RESULT PASS: min sampled R_lb = %.8f >= %.8f' % (m, alpha)) if m >= alpha else ('RESULT FAIL: sampled R_lb = %.8f < %.8f at s = %.4f' % (m, alpha, sm)))
if __name__ == '__main__': main()
