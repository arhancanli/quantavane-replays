"""Write the certificate (or a self-test instance) as little-endian int64 arrays for prog_b (standard library)."""
import gzip, json, struct, sys
src, dst = sys.argv[1], sys.argv[2]
raw = open(src, 'rb').read()
c = json.loads(gzip.decompress(raw) if src.endswith('.gz') else raw)
n, K, q, D = c['n'], c['K'], c['q'], c['D']
with open(dst, 'wb') as f:
    f.write(struct.pack('<4q', n, K, q, D))
    for name in ('Cc_r', 'nb', 'W_q'):
        flat = [v for row in c[name] for v in row]; f.write(struct.pack(f'<{len(flat)}q', *flat))
    for a in range(n):
        for k in range(K):
            flat = [v for row in c['F_q'][a][k] for v in row]; f.write(struct.pack(f'<{len(flat)}q', *flat))
print("exported", src, "->", dst)
