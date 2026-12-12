# Program A (1b #722): build M_int and the hlb inequality DIRECTLY from the statement of homog_leaf_sound
# (HomogLeafBridge.lean l.478-546) and the leaf parameters; prove M_int positive definite by Sylvester's criterion
# (all leading principal minors > 0, fraction-free Bareiss elimination, exact Python integers); check hlb with exact
# Fractions; check the side hypotheses and the contiguity of the leaf intervals. Usage: progA_exact.py [red1|red2] [leaves]
import sys, json, os, hashlib, time
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
H = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(H, 'leaves1b.json')))
mode = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1].startswith('red') else 'green'
leaves = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('red') else '10,9,8,7,6,5,4,3').split(',')]
TARGET = F(304509, 800000)            # c1bLower, Leaf11Tail.lean l.29
fails = 0
def bad(msg):
    global fails; fails += 1; print('FAIL', msg)
def build(P):
    n = P['n']; N = n + 3; DS = P['D_S']; ld = P['lam_den']; Hd = P['Hm_d']; Hn = P['Hm_n']
    g = 0 if mode == 'red1' else P['gamma_sh']        # red1: drop the gamma multiplier
    bL = P['beta_L']; ln = P['lam_num']
    pk = lambda p, k: (p >> (64 * k)) & ((1 << 64) - 1)
    wp = [pk(P['WpPack'], k) for k in range(n)]; wm = [pk(P['WmPack'], k) for k in range(n)]
    ws = [wp[k] + wm[k] for k in range(n)]; wa = [wm[k] - wp[k] for k in range(n)]
    T = n * (n + 1) * (n + 2) // 3; Hd2 = Hd * Hd
    c_base = T * n * Hd2 * ld; c_gam = 8 * n * ld * g; c_bet00 = -16 * T * n * n * Hn * Hd * ld * bL
    c_bet0z = 8 * T * Hd2 * ld * bL; c_lam = 8 * DS * T * n * Hd2 * ln
    S1 = sum(wa[k] for k in range(1, n))
    def q0(j):
        if j == 0: return 2 * S1
        if j == n: return -2 * S1
        return sum(wa[k] * ((2 if k < n - j else 1 if k == n - j else 0) - (2 if k < j else 1 if k == j else 0)) for k in range(1, n))
    def q1(j):
        if j == 0 or j == n: return 0
        return sum(wa[k] * ((1 if k == j else 0) + (1 if k == n - j else 0)) for k in range(1, n))
    Q0 = [q0(j) for j in range(n + 1)]; Q1 = [q1(j) for j in range(n + 1)]
    up = {}
    for i, row in P['YtRows'].items():
        for j, v in row: up.setdefault((int(i), j), v)        # rowGet: first match wins
    Yt = lambda p, q: up.get((p, q), 0) if p <= q else up.get((q, p), 0)
    def Q8(p, q):
        if p == 0 and q >= 2: return Q0[q - 2]
        if q == 0 and p >= 2: return Q0[p - 2]
        if p == 1 and q >= 2: return Q1[q - 2]
        if q == 1 and p >= 2: return Q1[p - 2]
        if p >= 2 and q >= 2:
            k = abs(p - q); return 4 * ws[0] if k == 0 else 2 * ws[k] if k < n else 0
        return 0
    U = [-(n * n * Hn) if p == 0 else 0 if p == 1 else Hd * (2 * (p - 2) - n) for p in range(N)]
    def bet(p, q):
        if p == 0 and q == 0: return c_bet00
        if p == 0 and q >= 2: return c_bet0z * (2 * (q - 2) - n)
        if q == 0 and p >= 2: return c_bet0z * (2 * (p - 2) - n)
        return 0
    M = [[c_base * (8 * Yt(p, q) - 0 - Q8(p, q)) + c_gam * U[p] * U[q] + bet(p, q) + (c_lam if p >= 2 and q >= 2 else 0)
          for q in range(N)] for p in range(N)]          # E2 = 0 (checked) so the -4*E2 term is 0
    return M, dict(wp=wp, wm=wm, ws=ws, Yt=Yt, up=up, T=T, consts=[c_base, c_gam, c_bet00, c_bet0z, c_lam])
def sylvester(M):
    A = [r[:] for r in M]; N = len(A); prev = 1; minors = []
    for k in range(N):
        piv = A[k][k]; minors.append(piv)
        if piv <= 0: return False, k, minors
        for i in range(k + 1, N):
            Ai = A[i]; Aik = Ai[k]; Ak = A[k]
            for j in range(k + 1, N): Ai[j] = (piv * Ai[j] - Aik * Ak[j]) // prev
        prev = piv
    return True, N, minors
def w6(n, i, j):
    if i != 0 and i != n and j != 0 and j != n: return 6
    if (i == 0 or i == n) != (j == 0 or j == n): return 3
    return 2 if i == j else 1
def w12(n, p, q):
    if (p, q) in ((0, 0), (1, 1), (0, 1), (1, 0)): return 0
    if p == 0 and q >= 2: return 6 if q in (2, n + 2) else 12
    if q == 0 and p >= 2: return 6 if p in (2, n + 2) else 12
    if p == 1 and q >= 2: return 3 if q in (2, n + 2) else 6
    if q == 1 and p >= 2: return 3 if p in (2, n + 2) else 6
    return 2 * w6(n, p - 2, q - 2)
ivals = []
for L in leaves:
    t0 = time.time(); P = J[str(L)]; n = P['n']; N = n + 3; DS = P['D_S']
    M, X = build(P)
    a, b = F(*P['a_f']), F(*P['b_f'])
    if [a, b] != [F(*P['hlo']), F(*P['hhi'])]: bad(f'leaf {L}: a_f/b_f differ from the theorem hypotheses')
    ivals.append((a, b, L))
    if not a <= b: bad(f'leaf {L}: a_f > b_f')
    if (a + b) / 2 != F(P['Hm_n'], P['Hm_d']): bad(f'leaf {L}: hHmid')
    if X['wp'][0] != X['wm'][0]: bad(f'leaf {L}: hw0')
    if sum(X['wp']) + sum(X['wm']) != DS: bad(f'leaf {L}: hw_sum')
    if not P['E2_zero'] or P['rhs_dot'] != 0: bad(f'leaf {L}: E2/rhs_dot not trivial')
    if P['target'] != 'c1bLower': bad(f'leaf {L}: target')
    if any(p >= N or q >= N for p, q in X['up']): bad(f'leaf {L}: Yt index outside Fin(n+3)')
    if any(M[p][q] != M[q][p] for p in range(N) for q in range(p)): bad(f'leaf {L}: M not symmetric')
    # hlb (exact)
    r = (b - a) / 2; T = X['T']
    sc = lambda k: F(1, 2) - F(1, 6 * n) if k == 0 else F(n - k, 2 * n)
    ct = sum(F(X['ws'][k], DS) * sc(k) for k in range(n))
    cost_exact = (F(X['Yt'](0, 0), DS) + F(X['Yt'](1, 1), 3 * DS)) / n
    w12s = sum(w12(n, p, q) * abs(X['Yt'](p, q)) for p in range(N) for q in range(N))
    cost_l1 = F(w12s, 12 * n * DS); cost_cuts = F(P['rhs_dot'], n * DS)
    inv_pi2 = F(10 ** 15, 9869604401089358)
    g = 0 if mode == 'red1' else P['gamma_sh']
    cost_gam = F(g * n, DS * T) * (n * n * r * r + inv_pi2)
    cost_bet = 2 * r * F(abs(P['beta_L']), DS)
    rhs = ct - cost_exact - cost_l1 - cost_cuts - cost_gam - cost_bet
    tgt = rhs if mode == 'red2' else TARGET                   # red2: target := the leaf's own right side (strict < must fail)
    if not tgt < rhs: bad(f'leaf {L}: hlb target {float(tgt):.12f} !< {float(rhs):.12f}')
    ok, k, minors = sylvester(M)
    if not ok: bad(f'leaf {L}: leading minor {k} = {"0" if minors[-1] == 0 else "negative"} -> M_int not positive definite')
    ratios = [minors[i] / (minors[i - 1] if i else 1) for i in range(len(minors))]   # = LDL^T pivots (floats, info only)
    h = hashlib.sha256(repr(M).encode()).hexdigest()[:16]
    cmp = 'consts==l%dM' % L if X['consts'] == P['homogM_consts'][:5] and P['homogM_n'] == n else 'consts DIFFER from l%dM' % L
    print(f'leaf {L} [{a},{b}] N={N} PD={ok} min pivot {min(ratios):.4e} hlb rhs {float(rhs):.12f} margin {float(rhs - TARGET):.3e} '
          f'w12 {w12s} {cmp} sha {h} {time.time() - t0:.1f}s', flush=True)
ivals.sort()
for (a1, b1, L1), (a2, b2, L2) in zip(ivals, ivals[1:]):
    if b1 != a2: bad(f'gap/overlap between leaf {L1} and {L2}: {b1} vs {a2}')
print(f'cover of leaves {",".join(str(x[2]) for x in ivals)}: [{ivals[0][0]}, {ivals[-1][1]}]')
print(f'RESULT A {"PASS" if fails == 0 else "FAIL"} {fails} failures mode={mode} leaves={leaves}')
