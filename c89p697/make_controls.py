"""Red controls for the #697 replay (standard library): perturbed copies of the certificate.  usage: make_controls.py CERT OUTDIR"""
import copy, gzip, json, os, sys
c = json.loads(gzip.decompress(open(sys.argv[1], 'rb').read())); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
D, nb = c['D'], c['nb']
def save(name, d, note):
    with gzip.open(os.path.join(out, name + '.json.gz'), 'wt') as f: json.dump(d, f)
    print(name, note)
a, k, s, t = next((a, k, s, t) for a in range(c['n']) for k in range(c['K']) for s in range(c['q']) for t in range(c['q']) if 0 < c['F_q'][a][k][s][t] < D)
b = nb[a][k]; rk = nb[b].index(a)
d = copy.deepcopy(c); d['F_q'][a][k][s][t] += 1; d['F_q'][b][rk][t][s] += 1
save('ctrl_F', d, f"F[{a}][{k}][{s}][{t}] and its transpose +1 (one entry raised by 2^-24, symmetric)")
d = copy.deepcopy(c); d['F_q'][a][k][s][t] += 1
save('ctrl_asym', d, f"F[{a}][{k}][{s}][{t}] +1 on one side only (transpose symmetry broken)")
i = next(i for i in range(1, c['n']) if c['W_q'][i][0] != c['W_q'][0][0])
d = copy.deepcopy(c); d['W_q'][0][0], d['W_q'][i][0] = d['W_q'][i][0], d['W_q'][0][0]
save('ctrl_W', d, f"W_q[0][0] <-> W_q[{i}][0] swapped (W_sum unchanged)")
d = copy.deepcopy(c); d['claimed_c4_num'] = str(int(c['claimed_c4_num']) - 1)
save('ctrl_claim', d, "claimed numerator - 1")
