"""Self-test instances in the certificate's schema, with the numerator counted by brute force over every 4-tuple of
fine vertices (no expansion, no structure): N = sum w_i w_j w_k w_l (prod_6 P + prod_6 (D-P)).  Standard library.
usage: brute.py OUTDIR"""
import json, os, random, sys
def make(n, nbl, q, D, seed):
    rnd = random.Random(seed); K = len(nbl[0])
    Cc = [[0] * n for _ in range(n)]
    for a in range(n):
        for b in range(a, n):
            Cc[a][b] = Cc[b][a] = rnd.randint(0, 1)
    W = [[rnd.randint(1, 9) for _ in range(q)] for _ in range(n)]
    F = [[None] * K for _ in range(n)]
    for a in range(n):
        for k, b in enumerate(nbl[a]):
            if F[a][k] is None:
                M = [[rnd.choice([0, D, rnd.randint(0, D)]) for _ in range(q)] for _ in range(q)]
                F[a][k] = M; rk = nbl[b].index(a); F[b][rk] = [[M[s][t] for s in range(q)] for t in range(q)]
    return dict(schema='selftest', n=n, K=K, q=q, m=n * q, D=D, Cc_r=Cc, nb=nbl, W_q=W, F_q=F)
def brute(c):
    n, q, D, nbl = c['n'], c['q'], c['D'], c['nb']; m = n * q
    w = [c['W_q'][a][s] for a in range(n) for s in range(q)]
    P = [[0] * m for _ in range(m)]
    for a in range(n):
        for b in range(n):
            for s in range(q):
                for t in range(q):
                    P[a * q + s][b * q + t] = c['F_q'][a][nbl[a].index(b)][s][t] if b in nbl[a] else D * c['Cc_r'][a][b]
    N = 0
    for i in range(m):
        for j in range(m):
            pij = P[i][j]; wij = w[i] * w[j]
            for k in range(m):
                pik, pjk = P[i][k], P[j][k]; r3 = pij * pik * pjk; b3 = (D - pij) * (D - pik) * (D - pjk)
                for l in range(m):
                    pil, pjl, pkl = P[i][l], P[j][l], P[k][l]
                    N += wij * w[k] * w[l] * (r3 * pil * pjl * pkl + b3 * (D - pil) * (D - pjl) * (D - pkl))
    return N
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
inst = {'c9_12': (9, [[(a - 1) % 9, (a + 1) % 9, (a - 2) % 9, (a + 2) % 9] for a in range(9)], 3, 16, 1),
        'twoK4': (8, [[b for b in range(4 * (a // 4), 4 * (a // 4) + 4) if b != a] for a in range(8)], 3, 16, 2),
        'K5': (5, [[b for b in range(5) if b != a] for a in range(5)], 4, 16, 3)}
for name, (n, nbl, q, D, seed) in inst.items():
    c = make(n, nbl, q, D, seed); c['brute_num'] = str(brute(c))
    json.dump(c, open(os.path.join(out, name + '.json'), 'w'))
    print("instance", name, "m", n * q, "brute N", c['brute_num'])
