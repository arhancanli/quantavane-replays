# Parse the 1b (#722) homogeneous SDP leaves 3..10 from the Lean TEXT (never built or run) into leaves1b.json.
import sys, re, json, os
sys.set_int_max_str_digits(0)
from fractions import Fraction
D = sys.argv[1] if len(sys.argv) > 1 else '/tmp/c1b/lower-bound-lean'
MO = os.path.join(D, 'MinOverlap')
def rd(f): return open(os.path.join(MO, f), encoding='utf-8').read()
def rat(s):
    m = re.fullmatch(r'\((-?\d+) : ℝ\)\s*/\s*(\d+)', s.strip()); return [int(m.group(1)), int(m.group(2))]
out = {}
for L in range(3, 11):
    c = rd(f'Leaf{L}Cert.lean'); d = rd(f'Leaf{L}Data.lean'); P = {}
    call = c[c.index('refine homog_leaf_sound'):]
    for k in ['n','D_S','lam_den','Hm_d','gamma_sh','rhs_dot','Hm_n','beta_L','lam_num']:
        P[k] = int(re.search(r'\(%s := (-?\d+)\)' % k, call).group(1))
    P['a_f'] = rat(re.search(r'\(a_f := (.*?)\) \(b_f', call).group(1))
    P['b_f'] = rat(re.search(r'\(b_f := (.*?)\) \(target', call).group(1))
    P['target'] = re.search(r'\(target := (\w+)\)', call).group(1)
    th = re.search(r'theorem leaf%d_sound .*?\(hlo : (.*?) ≤ linearMoment f\) \(hhi : linearMoment f ≤ (.*?)\) :' % L, c, re.S)
    P['hlo'] = rat(th.group(1)); P['hhi'] = rat(th.group(2))
    for nm in ['WpPack','WmPack','Q0Pack']:
        P[nm] = int(re.search(r'def l%d%s : Nat := 0x([0-9a-f]+)' % (L, nm), d).group(1), 16)
    e2 = re.search(r'def l%dE2 \(_ _ : Nat\) : Int := (\S+)' % L, d); P['E2_zero'] = bool(e2 and e2.group(1) == '0')
    hm = re.search(r'def l%dM \(p q : Nat\) : Int :=\s*homogM (\d+) ((?:\(-?\d+\) ?){7})' % L, d)
    P['homogM_n'] = int(hm.group(1)); P['homogM_consts'] = [int(x) for x in re.findall(r'-?\d+', hm.group(2))]
    # Yt rows: blocks 'def l{L}YtRow{suffix} : Nat → List (Nat × Int)' with lines '  | k => [...]'
    blocks = {}
    for m in re.finditer(r'def l%dYtRow(\w*) : Nat → List \(Nat × Int\)\n(.*?)\n\n' % L, d, re.S):
        rows = {}; nlines = 0
        for ln in m.group(2).split('\n'):
            mm = re.match(r'\s*\| (\d+) => \[(.*)\]\s*$', ln)
            if mm:
                nlines += 1
                rows[int(mm.group(1))] = [[int(a), int(b)] for a, b in re.findall(r'\((\d+), (-?\d+)\)', mm.group(2))]
            elif ln.strip() not in ('| _ => []', ''): raise SystemExit('unparsed Yt line: ' + ln[:80])
        blocks[m.group(1)] = rows
    disp = re.search(r'def l%dYtRow \(i : Nat\) : List \(Nat × Int\) := if i < (\d+) then l%dYtRowA i else l%dYtRowB i' % (L, L, L), d)
    if disp:
        T = int(disp.group(1)); rows = {k: v for k, v in blocks['A'].items() if k < T}
        rows.update({k: v for k, v in blocks['B'].items() if k >= T}); P['yt_split'] = T
    else: rows = blocks['']
    P['YtRows'] = {str(k): v for k, v in rows.items()}
    P['decide'] = {}
    for nm, pat in [('wsum', r'theorem l%d_wsum : .*? = (\d+)'), ('shift_num', r'theorem l%d_shift_num : .*? = (\d+)'),
                    ('w12_sum', r'theorem l%d_w12_sum : .*? = (\d+)'), ('yt00', r'theorem l%d_yt00 : .*? = (-?\d+)'),
                    ('yt11', r'theorem l%d_yt11 : .*? = (-?\d+)')]:
        P['decide'][nm] = int(re.search(pat % L, d).group(1))
    out[str(L)] = P
    print(f'leaf {L}: n={P["n"]} H in [{P["a_f"]},{P["b_f"]}] Yt rows {len(rows)} entries {sum(len(v) for v in rows.values())} E2_zero={P["E2_zero"]}')
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'leaves1b.json'), 'w'))
print('PARSE OK', len(out), 'leaves')
