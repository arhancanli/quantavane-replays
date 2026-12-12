# Program A (sequence constant beta, C_95): brute force over all 2^m sign choices, exact integers (units of 1/16).
# Instances: N2026 m=15 read from their JSON (floats rounded to 1/16, tolerance checked); Maks23 m=14 and Daubel m=12
# from the text of AlphaEvolve issue #12 (16*u, 16*v tables). Delta_k(z) = sum_{i<=k} z_i - sum_{i>k} z_i = 2 P_k - T.
# Usage: seqA.py <instance_m15_den16_a.json> [red]   red in {claim, perturb}
import sys, json, itertools
from fractions import Fraction as Fr
def load16(path):
    d = json.load(open(path)); out = []
    for key in ("u", "v"):
        row = []
        for x in d[key]:
            r = round(x * 16); assert abs(x * 16 - r) < 1e-6, (key, x); row.append(r)
        out.append(row)
    return out
def alpha(u, v, K):
    m = len(u); best = None; cnt = 0
    for bits in itertools.product((0, 1), repeat=m):
        pre = [0]
        for i, b in enumerate(bits): pre.append(pre[-1] + (v[i] if b == 0 else -u[i]))
        T = pre[-1]; mx = max(abs(2 * pre[k] - T) for k in K)
        if best is None or mx < best: best, cnt = mx, 1
        elif mx == best: cnt += 1
    return Fr(best, 16), cnt
red = sys.argv[2] if len(sys.argv) > 2 else ""
u15, v15 = load16(sys.argv[1])
if red == "perturb": v15[14] -= 1          # v_15: 14/16 -> 13/16
M14 = [(6,2),(3,13),(12,2),(8,8),(2,12),(11,5),(4,4),(5,11),(12,2),(8,8),(2,12),(13,3),(2,6),(12,4)]
u14 = [a for a, b in M14]; v14 = [b for a, b in M14]
u12 = [4,5,12,8,2,11]*2; v12 = [4,11,2,8,12,5]*2
ok = True; target = Fr(19, 16) if red == "claim" else Fr(9, 8)
for name, u, v in (("N2026 m15", u15, v15), ("Maks23 m14", u14, v14), ("Daubel m12", u12, v12),
                   ("Maks23 padded m16", [0]+u14+[0], [0]+v14+[0])):
    assert all(a >= 0 and b >= 0 and a + b <= 16 for a, b in zip(u, v)), name
    m = len(u); a1, c1 = alpha(u, v, range(1, m)); a2, c2 = alpha(u, v, range(0, m + 1))
    print(f"{name}: alpha_(1..m-1) = {a1} ({c1} optimal z), alpha_(0..m) = {a2} ({c2} optimal z)")
    want = a2 if name.startswith(("Maks23 m14", "Daubel")) else a1   # unpadded Maks23/Daubel: convention k=1..m
    ok &= (want == target)
print(f"RESULT seqA{(' red=' + red) if red else ''} {'PASS' if ok else 'FAIL'}")
