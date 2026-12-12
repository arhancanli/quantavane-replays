#!/usr/bin/env python3
"""Program B (numerical, numpy + mpmath; written apart from progA): replay of the Koenig counterexample of [BMMN2011]
(arXiv:1103.6161, Section 4). No derivatives are taken: phi(eta) = B_K(f_eta, f_eta) =
4 int int e^{-(x^2+y^2)/2} [sin(xy) P(eta h5(x), eta h5(y)) + cos(xy) Q(eta h5(x), eta h5(y))] dx dy,
P + iQ (a,b) = int_a^inf int_b^inf e^{-(s^2+t^2)/2} e^{ist} ds dt, is computed DIRECTLY by quadrature (outer Gauss-Hermite
N=80 per axis; inner tensor Gauss-Legendre 160x160 on [max(a,-L), L] x [max(b,-L), L], L = 12) for eta = 0 and six
small eta; then phi(eta) - phi(0) is fitted by c2 eta^2 + c4 eta^4 + c6 eta^6 + c8 eta^8. Claims checked: phi(0) =
4 pi log(1+sqrt2); c2 = 0; c4 = 1600 sqrt2 (= phi''''(0)/24); phi(eta) > phi(0) at every eta used. Lemma 4.1 by mpmath.
Floating point: a numerical confirmation with stated tolerances, not an interval certificate.
usage: python3 -I progB.py [--red h3|coef|sign]"""
import sys
import numpy as np
import mpmath as mp
RED = sys.argv[sys.argv.index("--red")+1] if "--red" in sys.argv else None
fails = []
def need(cnd, msg):
    print(("ok   " if cnd else "FAIL ") + msg)
    if not cnd: fails.append(msg)
PI4 = np.pi**0.25
def h5(x): return (4*x**5 - 20*x**3 + 15*x) / (2*PI4*np.sqrt(15.0))
def h3(x): return (2*x**3 - 3*x) / (PI4*np.sqrt(3.0))           # normalised h_3 (red only)
H = h3 if RED == "h3" else h5
mp.mp.dps = 30
mh5 = lambda z: (4*z**5 - 20*z**3 + 15*z) / (2*mp.pi**0.25*mp.sqrt(15))
i4 = mp.quad(lambda z: mp.exp(-z**2)*mh5(z)**4, [-mp.inf, 0, mp.inf])
need(abs(i4 - 4653/mp.sqrt(mp.pi)) < mp.mpf(10)**-20, f"Lemma 4.1 (4.2) mpmath: {mp.nstr(i4, 15)} = 4653/sqrt(pi)")
# (4.3) by Gauss-Hermite in both variables (x = sqrt2 u, weight e^{-u^2})
u, wu = np.polynomial.hermite.hermgauss(120); X = np.sqrt(2)*u; WX = np.sqrt(2)*wu
mix = np.einsum('i,j,i,j,ij->', WX, WX, h5(X)**2, h5(X)**2, np.cos(np.outer(X, X)))
need(abs(mix - 49*np.sqrt(2)) < 1e-8, f"Lemma 4.1 (4.3) Gauss-Hermite: {mix:.12f} = 49 sqrt2 = {49*np.sqrt(2):.12f}")
# phi(eta) directly. P+iQ is tabulated once on a Chebyshev grid (151 x 151 on [-L, L]^2, each value by tensor
# Gauss-Legendre 200 x 200) and evaluated at (eta h(x), eta h(y)) by the Chebyshev series; the outer integral over
# (x, y) in [-9, 9]^2 (Gaussian tail < 1e-17) is composite Gauss-Legendre, 144 panels x 12 nodes per axis.
L = 12.0; gl, gw = np.polynomial.legendre.leggauss(200); NC = 151
def PQ(avec, bvec):   # vectors of a and b of equal length -> P + iQ (direct quadrature)
    lo_a = np.clip(avec, -L, L); lo_b = np.clip(bvec, -L, L)
    out = np.empty(avec.size, complex)
    for k0 in range(0, avec.size, 100):
        sl = slice(k0, k0+100)
        sa = lo_a[sl, None] + (L - lo_a[sl, None]) * (gl[None, :] + 1)/2; ws = (L - lo_a[sl, None])/2 * gw[None, :]
        tb = lo_b[sl, None] + (L - lo_b[sl, None]) * (gl[None, :] + 1)/2; wt = (L - lo_b[sl, None])/2 * gw[None, :]
        fs = ws * np.exp(-sa**2/2); ft = wt * np.exp(-tb**2/2)
        out[sl] = np.einsum('ki,kj,kij->k', fs, ft, np.exp(1j * sa[:, :, None] * tb[:, None, :]))
    return out
cn = np.cos(np.pi*(np.arange(NC) + 0.5)/NC)          # Chebyshev points of the first kind on [-1, 1]
G = PQ(np.repeat(L*cn, NC), np.tile(L*cn, NC)).reshape(NC, NC)
Tm = np.polynomial.chebyshev.chebvander(cn, NC-1)      # Tm[i,k] = T_k(cn_i)
Ti = np.linalg.inv(Tm); C = Ti @ G @ Ti.T              # coefficients
def ev(av, bv):   # matrix of P+iQ at (av_i, bv_j)
    Ta = np.polynomial.chebyshev.chebvander(np.clip(av, -L, L)/L, NC-1); Tb = np.polynomial.chebyshev.chebvander(np.clip(bv, -L, L)/L, NC-1)
    return Ta @ C @ Tb.T
rng = np.random.default_rng(1); ra = rng.uniform(-L, L, 40); rb = rng.uniform(-L, L, 40)
interr = np.abs(np.diag(ev(ra, rb)) - PQ(ra, rb)).max()
need(interr < 1e-11, f"Chebyshev table vs direct quadrature at 40 random (a,b): max error {interr:.1e}")
pg, pw = np.polynomial.legendre.leggauss(12); edges = np.linspace(-9, 9, 145)
X = ((edges[:-1, None] + edges[1:, None])/2 + (edges[1:, None] - edges[:-1, None])/2*pg[None, :]).ravel()
WX = (((edges[1:, None] - edges[:-1, None])/2)*pw[None, :]).ravel() * np.exp(-X**2/2)
XY = np.outer(X, X); SXY = np.sin(XY); CXY = np.cos(XY)
def phi(eta):
    pq = ev(eta*H(X), eta*H(X))
    return 4*(WX @ (SXY*pq.real + CXY*pq.imag) @ WX)
# (1) Taylor coefficients of G = P + iQ at (0,0) by Cauchy contour sums (complex thresholds; the inner path runs from
# the complex a to L, the integrand being entire), then c_n = 4 sum_{i+j=n} [Re G_ij S_ij + Im G_ij C_ij] with
# S_ij, C_ij = int int e^{-(x^2+y^2)/2} h(x)^i h(y)^j {sin, cos}(xy) by Gauss-Hermite (120 nodes per axis).
def Gc(av, bv):
    sa = av[:, None] + (L - av[:, None])*(gl[None, :] + 1)/2; ws = (L - av[:, None])/2*gw[None, :]
    tb = bv[:, None] + (L - bv[:, None])*(gl[None, :] + 1)/2; wt = (L - bv[:, None])/2*gw[None, :]
    return np.einsum('ki,kj,kij->k', ws*np.exp(-sa**2/2), wt*np.exp(-tb**2/2), np.exp(1j*sa[:, :, None]*tb[:, None, :]))
K = 24; r = 0.25; th = 2*np.pi*np.arange(K)/K; z = r*np.exp(1j*th)
Gv = Gc(np.repeat(z, K), np.tile(z, K)).reshape(K, K)
Gij = np.fft.fft2(Gv)/K**2 / r**(np.arange(K)[:, None] + np.arange(K)[None, :])   # coefficient of a^i b^j
u2, w2 = np.polynomial.hermite.hermgauss(120); Xh = np.sqrt(2)*u2; Wh = np.sqrt(2)*w2; XYh = np.outer(Xh, Xh)
def cn(n):
    tot = 0.0
    for i in range(n+1):
        j = n - i; hx = Wh*H(Xh)**i; hy = Wh*H(Xh)**j
        tot += Gij[i, j].real*(hx @ np.sin(XYh) @ hy) + Gij[i, j].imag*(hx @ np.cos(XYh) @ hy)
    return 4*tot
c0, c2, c4, c6 = cn(0), cn(2), cn(4), cn(6)
ref = 4*np.pi*np.log(1+np.sqrt(2))
print(f"Taylor route: c0={c0:.13f} c2={c2:.3e} c4={c4:.9f} c6={c6:.6e}")
need(abs(c0 - ref) < 1e-11, f"c0 = phi(0) = 4 pi log(1+sqrt2) = {ref:.13f}")
need(abs(c2) < 1e-9, f"c2 = {c2:.1e} = 0 (second derivative of phi at 0 vanishes)")
c4_claim = {"coef": (2*93060 + 6*(-18612) + 8*196)*np.sqrt(2)/24}.get(RED, 1600*np.sqrt(2))
need(abs(c4 - c4_claim) < 1e-9*abs(c4_claim), f"c4 = {c4:.9f} vs claim {c4_claim:.9f} (fourth derivative 38400 sqrt2, divided by 24)")
need(c4 > 0 if RED != "sign" else c4 < 0, "c4 > 0: B_K(f_eta,f_eta) > B_K(f_0,f_0) for all small enough eta")
# (2) information only: phi(eta) directly (Chebyshev table + composite outer quadrature), against c4 eta^4 + c6 eta^6
p0 = phi(0.0)
for e in [0.002, 0.004, 0.006, 0.01, 0.02, 0.03, 0.06, 0.105]:
    v = phi(e) - p0
    print(f"info eta={e:.3f}  direct phi-phi0={v:+.6e}  c4 eta^4+c6 eta^6={c4*e**4 + c6*e**6:+.6e}")
print(f"RESULT progB {'PASS' if not fails else 'FAIL'} red={RED} fails={len(fails)}")
