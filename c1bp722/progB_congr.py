# Program B (1b #722), written separately from A: builds M from the EXECUTABLE definition homogM (LeafCertHelpers.lean
# l.440) with the constants hard-coded in l{L}M, Q0 read from the l{L}Q0Pack (getPack64 - 2^63) after checking it equals
# q0Val, q1Val, Yt = symMatOfUpperDiag via rowGet. Positive definiteness by an EXACT congruence: K integer lower-triangular
# with nonzero diagonal (from a float64 Cholesky of the diagonally scaled matrix, rounded), B = K M K^T in exact integers,
# then B strictly diagonally dominant with positive diagonal (Gershgorin) => B PD => M PD. Also re-checks the Lean
# `decide` constants (wsum, w0, shift_num, w12_sum by the sumAbsRow route, yt00, yt11) and the leaf inequality in the
# form the leaf file uses (sumShiftNum / (6 n D_S) ...). Usage: progB_congr.py [red1|red2] [leaves]
import sys, json, os, time, hashlib
import numpy as np
from fractions import Fraction as Q
from math import isqrt
sys.set_int_max_str_digits(0)
here = os.path.dirname(os.path.abspath(__file__)); data = json.load(open(os.path.join(here, 'leaves1b.json')))
args = sys.argv[1:]; red = args.pop(0) if args and args[0].startswith('red') else None
todo = [int(x) for x in (args[0] if args else '10,9,8,7,6,5,4,3').split(',')]
nfail = 0
def fail(s):
    global nfail; nfail += 1; print('FAIL', s)
def getPack64(p, k): return (p // 2 ** (64 * k)) % 18446744073709551616
def rowGet(xs, j):
    for k, v in xs:
        if k == j: return v
    return 0
for L in todo:
    t0 = time.time(); d = data[str(L)]; n = d['homogM_n']; N = n + 3
    c_base, c_gam, c_bet00, c_bet0z, c_lam, Hm_n, Hm_d = d['homogM_consts']
    gam = d['gamma_sh']
    if red == 'red1': c_gam = 0; gam = 0
    rows = {int(i): r for i, r in d['YtRows'].items()}
    R = lambda i: rows.get(i, [])
    Yt = lambda i, j: rowGet(R(i), j) if i <= j else rowGet(R(j), i)
    Wp = lambda t: getPack64(d['WpPack'], t); Wm = lambda t: getPack64(d['WmPack'], t)
    wa = lambda t: Wm(t) - Wp(t); ws = lambda t: Wp(t) + Wm(t)
    Q0 = lambda j: getPack64(d['Q0Pack'], j) - 9223372036854775808
    def q0Val(j):
        acc = 0
        for k in range(1, n):     # q0ValAux n j wa (n-1) 1
            c = 2 if j == 0 else -2 if j == n else ((2 if k < n - j else (1 if k == n - j else 0)) - (2 if k < j else (1 if k == j else 0)))
            acc += wa(k) * c
        return acc
    if any(Q0(j) != q0Val(j) for j in range(n + 1)): fail(f'leaf {L}: Q0 pack != q0Val')
    q1Val = lambda j: 0 if j in (0, n) else wa(j) + wa(n - j)
    def Q8(p, q):
        if p == 0 and 2 <= q: return Q0(q - 2)
        if q == 0 and 2 <= p: return Q0(p - 2)
        if p == 1 and 2 <= q: return q1Val(q - 2)
        if q == 1 and 2 <= p: return q1Val(p - 2)
        if 2 <= p and 2 <= q:
            k = q - p if p <= q else p - q
            return 4 * ws(0) if k == 0 else (2 * ws(k) if k < n else 0)
        return 0
    def U(t): return -(n * n * Hm_n) if t == 0 else (0 if t == 1 else Hm_d * (2 * (t - 2) - n))
    def homogM(p, q):
        e = c_base * (8 * Yt(p, q) - 4 * 0 - Q8(p, q)) + c_gam * U(p) * U(q)
        if p == 0 and q == 0: e += c_bet00
        elif p == 0 and 2 <= q: e += c_bet0z * (2 * (q - 2) - n)
        elif q == 0 and 2 <= p: e += c_bet0z * (2 * (p - 2) - n)
        if 2 <= p and 2 <= q: e += c_lam
        return e
    M = [[homogM(p, q) for q in range(N)] for p in range(N)]
    # the stated `decide` facts
    dc = d['decide']; DS = d['D_S']
    sumNat = lambda f, m: sum(f(k) for k in range(m))
    if sumNat(Wp, n) + sumNat(Wm, n) != dc['wsum'] or dc['wsum'] != DS: fail(f'leaf {L}: wsum')
    if Wp(0) != Wm(0): fail(f'leaf {L}: w0')
    shift = sumNat(lambda k: ws(k) * (3 * n - 1 if k == 0 else 3 * (n - k)), n)
    if shift != dc['shift_num']: fail(f'leaf {L}: shift_num {shift} vs {dc["shift_num"]}')
    def w6Weight(i, j):
        if i != 0 and i != n and j != 0 and j != n: return 6
        if (i == 0 or i == n) != (j == 0 or j == n): return 3
        return 2 if i == j else 1
    def w12Homog(p, q):
        if p == 0 and q == 0 or p == 1 and q == 1 or (p == 0 and q == 1) or (p == 1 and q == 0): return 0
        if p == 0 and 2 <= q: return 6 if q == 2 or q == n + 2 else 12
        if q == 0 and 2 <= p: return 6 if p == 2 or p == n + 2 else 12
        if p == 1 and 2 <= q: return 3 if q == 2 or q == n + 2 else 6
        if q == 1 and 2 <= p: return 3 if p == 2 or p == n + 2 else 6
        return 2 * w6Weight(p - 2, q - 2)
    w12 = sum((w12Homog(i, j) * abs(v) if j == i else 2 * w12Homog(i, j) * abs(v)) for i in range(N) for j, v in R(i))
    if w12 != dc['w12_sum']: fail(f'leaf {L}: w12_sum {w12} vs {dc["w12_sum"]}')
    if Yt(0, 0) != dc['yt00'] or Yt(1, 1) != dc['yt11']: fail(f'leaf {L}: yt00/yt11')
    lam_den = d['lam_den']
    if c_gam != 8 * n * lam_den * gam: fail(f'leaf {L}: c_gam != 8 n lam_den gamma_sh')
    # leaf inequality, Cert-file form
    a, b = Q(*d['a_f']), Q(*d['b_f']); rf = (b - a) / 2; T_int = n * (n + 1) * (n + 2) // 3
    rhs = (Q(shift, 6 * n * DS) - (Q(dc['yt00'], DS) + Q(dc['yt11'], 3 * DS)) / n - Q(w12, 12 * n * DS) - Q(d['rhs_dot'], n * DS)
           - Q(gam * n, DS * T_int) * (n * n * rf * rf + Q(10 ** 15, 9869604401089358)) - 2 * rf * Q(abs(d['beta_L']), DS))
    target = rhs if red == 'red2' else Q(304509, 800000)
    if not target < rhs: fail(f'leaf {L}: leaf inequality {float(target)} !< {float(rhs)}')
    # PD by exact congruence + Gershgorin, with up to 4 refinement rounds
    t = [isqrt(2 ** 400 // M[i][i]) if M[i][i] > 0 else 0 for i in range(N)]
    if min(t) == 0: fail(f'leaf {L}: nonpositive diagonal'); continue
    K = [[(t[i] if i == j else 0) for j in range(N)] for i in range(N)]
    Ko = np.array(K, dtype=object); Mo = np.array(M, dtype=object)
    pd = False
    for rnd in range(4):
        B = Ko.dot(Mo).dot(Ko.T)
        diag = [B[i, i] for i in range(N)]
        off = [sum(abs(B[i, j]) for j in range(N) if j != i) for i in range(N)]
        if all(diag[i] > off[i] for i in range(N)):
            pd = True; worst = max(Q(off[i], diag[i]) for i in range(N)); break
        sc = [isqrt(diag[i]) if diag[i] > 0 else 1 for i in range(N)]
        Bf = np.array([[float(Q(B[i, j], sc[i] * sc[j])) for j in range(N)] for i in range(N)])
        try: Lf = np.linalg.cholesky(Bf)
        except np.linalg.LinAlgError: break
        Xf = np.linalg.inv(Lf)
        Z = [[int(round(Xf[i, j] * 2 ** 52)) if j <= i else 0 for j in range(N)] for i in range(N)]
        if any(Z[i][i] == 0 for i in range(N)): break
        # new K = Z * diag(2^200 / sc) * K, kept integer: diag factor u_j = 2^200 // sc_j
        u = [2 ** 200 // sc[j] for j in range(N)]
        Ko = np.array(Z, dtype=object).dot(np.array([[u[i] * Ko[i, j] for j in range(N)] for i in range(N)], dtype=object))
    tri = all(Ko[i, j] == 0 for i in range(N) for j in range(i + 1, N)) and all(Ko[i, i] != 0 for i in range(N))
    if not (pd and tri): fail(f'leaf {L}: congruence certificate not found (pd={pd}, triangular={tri})')
    h = hashlib.sha256(repr(M).encode()).hexdigest()[:16]
    print(f'leaf {L} N={N} PD={pd and tri} rounds={rnd} max offdiag/diag {float(worst) if pd else -1:.3e} rhs {float(rhs):.12f} '
          f'margin {float(rhs - Q(304509, 800000)):.3e} sha {h} {time.time() - t0:.1f}s', flush=True)
print(f'RESULT B {"PASS" if nfail == 0 else "FAIL"} {nfail} failures mode={red or "green"} leaves={todo}')
