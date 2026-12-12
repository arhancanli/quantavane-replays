# Program A, part Tail, for #728: transcription of the kernel-decided facts in TailBoundA.lean (x >= 64):
# piLo48_pos, w64Lo_pos, segPart0..3_ub, y_lt_64, totalBoundA48_lt_B, over CertData.lean read as text.
# Usage: python3 -I progA_tail.py <repo>/lower-bound-lean/C97a [red]   red in {none, bump_a (a_0 *= 1000), bump_p (p_700 += 3*10^13, i.e. +3)}
import sys, os, runpy
D = sys.argv[1]; RED = sys.argv[2] if len(sys.argv) > 2 else 'none'
argv = sys.argv; sys.argv = [argv[0], D, 'none']
G = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'progA_lo.py'), run_name='progA_lo')
sys.argv = argv
lit, getD, ediv, iabs = G['lit'], G['getD'], G['ediv'], G['iabs']
S48 = lit('S48'); certDP = lit('certDP'); certDT = lit('certDT'); certM = lit('certM'); certK = lit('certK')
tNumChunks = lit('tNumChunks'); pNumChunks = lit('pNumChunks'); yNumArr = lit('yNumArr'); aNumArr = lit('aNumArr')
if RED == 'bump_a': aNumArr[0] *= 1000
if RED == 'bump_p': pNumChunks[700 // 64][700 % 64] += 3 * 10 ** 13
def tGet(i): return getD(getD(tNumChunks, i // 64, []), i % 64, 0)
def pGet(i): return getD(getD(pNumChunks, i // 64, []), i % 64, 0)
piLo48 = lit('piIv48')[0]; w64Lo = 128 * piLo48
def ceilDivNN(a, b): return ediv(a + b - 1, b)
def segBound48(j):
    dp = iabs(pGet(j + 1) - pGet(j)); dt = tGet(j + 1) - tGet(j)
    b1 = ceilDivNN(dp * S48, certDP)
    b2 = ceilDivNN(2 * dp * certDT * S48 * S48, certDP * dt * w64Lo)
    return min(b1, b2)
def sumSegBound(lo, hi, dep):
    if dep == 0: return segBound48(lo) if lo < hi else 0
    if hi <= lo: return 0
    if lo + 1 == hi: return segBound48(lo)
    mid = (lo + hi) // 2
    return sumSegBound(lo, mid, dep - 1) + sumSegBound(mid, hi, dep - 1)
def siTailBound48(k):
    ak = iabs(getD(aNumArr, k, 0)); yk = getD(yNumArr, k, 0)
    return ceilDivNN(ak * S48 * S48 * S48, piLo48 * piLo48 * 24 * (64 * certDP - yk))
segs = [sumSegBound(0, 384, 9), sumSegBound(384, 768, 9), sumSegBound(768, 1152, 9), sumSegBound(1152, certM, 9)]
caps = [40500000000000000, 12600000000000000, 4100000000000000, 2100000000000000]
bdy = ceilDivNN((iabs(certDP - pGet(0)) + iabs(pGet(certM))) * S48, certDP)
hcUb = ceilDivNN(2 * (bdy + sum(caps)) * S48, w64Lo)
siUb = sum(siTailBound48(k) for k in range(certK))
total = hcUb + siUb
checks = {'piLo48_pos': 0 < piLo48, 'w64Lo_pos': 0 < w64Lo,
          **{f'segPart{i}_ub': segs[i] <= caps[i] for i in range(4)},
          'y_lt_64': all(yNumArr[k] < 64 * certDP for k in range(certK)),
          'totalBoundA48_lt_B': total * 10000000000 <= 11750175505 * S48}
print('segParts', [f'{s/S48:.5f}<={c/S48:.5f}' for s, c in zip(segs, caps)], 'bdy', bdy / S48, 'hcUb', hcUb / S48, 'siUb', siUb / S48)
print(f'total bound for |h(x)|, x >= 64: {total / S48:.6f} vs B = 1.1750175505;', {k: v for k, v in checks.items() if not v} or 'all checks true')
print(f'RESULT A-tail {"PASS" if all(checks.values()) else "FAIL"} red={RED}')
