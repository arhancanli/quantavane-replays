# progA_replay.py: line-by-line Python transcription of IntervalCore.lean (c57c @93d1d112): Q34 interval arithmetic,
# checkExtF2 / checkCornerRay5D / checkSlideBE6D / checkM2Global, the 4D/5D/6D stack machines, and the Cover.lean split trees.
# Usage: progA_replay.py cert57c.json [red]   (red: drop1 | badz)
import sys, json, time
ONE = 17179869184; ONE_NAT = ONE; ONE_SQ = 295147905179352825856; HALF_NEG = -8589934592
def dF(a): return a // ONE
def dC(a): return -((-a) // ONE)
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[1], a[1] - b[0])
def neg(a): return (-a[1], -a[0])
def sci(a, k): return (a[0] * k, a[1] * k) if k >= 0 else (a[1] * k, a[0] * k)
def mulpos(a, c):
    lo = a[0] * c[0] if a[0] >= 0 else a[0] * c[1]
    hi = a[1] * c[1] if a[1] >= 0 else a[1] * c[0]
    return (dF(lo), dC(hi))
def mul(a, b):
    if a[0] >= 0:
        if b[0] >= 0: return (dF(a[0] * b[0]), dC(a[1] * b[1]))
        elif b[1] <= 0: return (dF(a[1] * b[0]), dC(a[0] * b[1]))
        else: return (dF(a[1] * b[0]), dC(a[1] * b[1]))
    elif a[1] <= 0:
        if b[0] >= 0: return (dF(a[0] * b[1]), dC(a[1] * b[0]))
        elif b[1] <= 0: return (dF(a[1] * b[1]), dC(a[0] * b[0]))
        else: return (dF(a[0] * b[1]), dC(a[0] * b[0]))
    else:
        if b[0] >= 0: return (dF(a[0] * b[1]), dC(a[1] * b[1]))
        elif b[1] <= 0: return (dF(a[1] * b[0]), dC(a[0] * b[0]))
        else:
            p1, p2, p3, p4 = a[0] * b[1], a[1] * b[0], a[0] * b[0], a[1] * b[1]
            return (dF(p1 if p1 <= p2 else p2), dC(p3 if p3 >= p4 else p4))
def sq(a):
    if a[0] >= 0: return (dF(a[0] * a[0]), dC(a[1] * a[1]))
    if a[1] <= 0: return (dF(a[1] * a[1]), dC(a[0] * a[0]))
    m = -a[0] if -a[0] >= a[1] else a[1]
    return (0, dC(m * m))
def inv(a):
    if a[0] > 0: return (ONE_SQ // abs(a[1]), (ONE_SQ + abs(a[0]) - 1) // abs(a[0]))
    return (0, 0)
def mid(a): m = (a[0] + a[1]) // 2; return (m, m)
def radhi(a): return -((-(a[1] - a[0])) // 2)
def abshi(a): return max(abs(a[0]), abs(a[1]))
def err(g, r): return dC(abshi(g) * r)
def cadd(a, b): return (add(a[0], b[0]), add(a[1], b[1]))
def csub(a, b): return (sub(a[0], b[0]), sub(a[1], b[1]))
def cmul(a, b): return (sub(mul(a[0], b[0]), mul(a[1], b[1])), add(mul(a[0], b[1]), mul(a[1], b[0])))
def cmulconj(a, b): return (add(mul(a[0], b[0]), mul(a[1], b[1])), sub(mul(a[1], b[0]), mul(a[0], b[1])))
def csq(a): return (sub(sq(a[0]), sq(a[1])), sci(mul(a[0], a[1]), 2))
def cscp(a, k): return (mulpos(a[0], k), mulpos(a[1], k))
Z = (0, 0); ONEI = (ONE, ONE)
M_IV=(92794078148,92794078149); Q_IV=(588821542,588821543); QT_IV=(588845502,588845504); R_IV=(10520951888,10520951889)
T_IV=(17179170133,17179170134); T2_IV=(17178471111,17178471112); T3_IV=(17177772117,17177772118); DELTA_IV=(4194304,4194304)
TAUCAP_IV=(536870912,536870912); RLO_IV=(10307921510,10307921511); RHI_IV=(10737418240,10737418240); C16_25=(10995116277,10995116278)
ONE_3=(5726623061,5726623062); TWO_3=(11453246122,11453246123); TWO_5=(6871947673,6871947674); ONE_5=(3435973836,3435973837)
C25_24=(17895697066,17895697067); C3_2=(25769803776,25769803776); C1_4=(4294967296,4294967296); C1_2=(8589934592,8589934592)
C1_8=(2147483648,2147483648); C9_2=(77309411328,77309411328); C3_5=(10307921510,10307921511); C3_4=(12884901888,12884901888)
INV_2R=(14026673076,14026673077); INV_8R3=(9350273610,9350273611); C1_R=(28053346152,28053346153); C1_2R2=(22904430235,22904430236)
C3T2=(51535413333,51535413336); C9_2T3=(77299974526,77299974531); C2QT=(1177691004,1177691008); R2_IV=(6443030936,6443030938)
S_LO=(5704253440,5704253440); S_W=(22369621,22369622); U_W=(715827882,715827883); V_W=(715827882,715827883)
def centerVal(s, u, v):
    qq = add(sq(u), sq(v)); s2 = sq(s)
    A0 = sub(sub(TWO_5, mulpos(qq, ONE_3)), mulpos(s2, ONE_5)); B0 = sub(sub(C25_24, mulpos(qq, C3_2)), mulpos(s2, C1_4))
    return (mul(mul(s, A0), u), neg(mul(mul(s, B0), v)))
def centerGrad(s, u, v):
    u2 = sq(u); v2 = sq(v); qq = add(u2, v2); s2 = sq(s); uv = mul(u, v)
    A0 = sub(sub(TWO_5, mulpos(qq, ONE_3)), mulpos(s2, ONE_5)); B0 = sub(sub(C25_24, mulpos(qq, C3_2)), mulpos(s2, C1_4))
    cx = mul(mul(s, A0), u); cy = neg(mul(mul(s, B0), v))
    dcx_ds = mul(sub(sub(TWO_5, mulpos(qq, ONE_3)), mulpos(s2, C3_5)), u)
    dcx_du = mul(s, sub(A0, mulpos(u2, TWO_3))); dcx_dv = neg(mulpos(mul(s, uv), TWO_3))
    dcy_ds = neg(mul(sub(sub(C25_24, mulpos(qq, C3_2)), mulpos(s2, C3_4)), v))
    dcy_du = sci(mul(s, uv), 3); dcy_dv = neg(mul(s, sub(B0, sci(v2, 3))))
    return cx, cy, (dcx_ds, dcx_du, dcx_dv), (dcy_ds, dcy_du, dcy_dv)
def arcUnit(arc, tau):
    t2 = sq(tau); inv_d = inv(add(ONEI, t2)); c0 = mulpos(sub(ONEI, t2), inv_d); s0 = mulpos(sci(tau, 2), inv_d)
    if arc == 0: return c0, s0, inv_d
    if arc == 1: return neg(s0), c0, inv_d
    if arc == 2: return neg(c0), neg(s0), inv_d
    return s0, neg(c0), inv_d
def polar(cx, cy, ex, ey):
    h = add(mul(cx, ex), mul(cy, ey)); tp = sub(mul(cx, ey), mul(cy, ex)); tp2 = sq(tp); tp4 = sq(tp2)
    p = sub(sub(add(R_IV, h), mulpos(tp2, INV_2R)), mulpos(tp4, INV_8R3))
    return p, h, tp, tp2
def p2parts(s, u, v, ex, ey, rho, az, bz, gz, dz):
    Az = az*az - bz*bz; Bz = az*gz - bz*dz; Cz = gz*gz - dz*dz; Ez = az*dz + bz*gz; Fz = 2*gz*dz
    Nz = az*az + bz*bz + 3*(gz*gz + dz*dz)
    c2 = sub(sq(ex), sq(ey)); s2 = sci(mul(ex, ey), 2); c3 = sub(mul(c2, ex), mul(s2, ey)); s3 = add(mul(c2, ey), mul(s2, ex))
    dr = sub(mul(u, c3), mul(v, s3)); di = add(mul(u, s3), mul(v, c3))
    V0 = add((Nz*ONE, Nz*ONE), sci(Q_IV, 3*Bz)); scT = sub(sci(c2, Bz), sci(s2, Ez))
    V = sub(add(V0, mulpos(mul(s, scT), C3T2)), mulpos(sub(sci(dr, Cz), sci(di, Fz)), C9_2T3))
    r2 = sq(rho); r3 = mul(r2, rho); H = add(T_IV, mulpos(r2, QT_IV)); H2 = sq(H); H3 = mul(H2, H)
    p = sci(mul(r3, V), 8); p = sub(p, sci(mul(r2, H), 4*Az)); p = sub(p, sci(mul(rho, H2), 6*Bz)); p = sub(p, sci(H3, 3*Cz))
    return dict(Az=Az, Bz=Bz, Cz=Cz, Ez=Ez, Fz=Fz, c2=c2, s2=s2, c3=c3, s3=s3, dr=dr, di=di, V=V, scT=scT, r2=r2, r3=r3, H=H, H2=H2, p=p)
def evalP2(s, u, v, ex, ey, rho, az, bz, gz, dz): return p2parts(s, u, v, ex, ey, rho, az, bz, gz, dz)['p']
def dVdt(s, P, inv_d):
    Bz, Ez, Cz, Fz = P['Bz'], P['Ez'], P['Cz'], P['Fz']
    return mulpos(add(mulpos(mul(s, neg(add(sci(P['s2'], 2*Bz), sci(P['c2'], 2*Ez)))), C3T2),
                      mulpos(add(sci(P['di'], 3*Cz), sci(P['dr'], 3*Fz)), C9_2T3)), sci(inv_d, 2))
def dPdrho(rho, P, Hp):
    Az, Bz, Cz = P['Az'], P['Bz'], P['Cz']; r2, H, H2, V = P['r2'], P['H'], P['H2'], P['V']
    d = sci(mul(r2, V), 24)
    d = sub(d, sci(add(sci(mul(rho, H), 8), sci(mul(r2, Hp), 4)), Az))
    d = sub(d, sci(add(sci(H2, 6), sci(mul(mul(rho, H), Hp), 12)), Bz))
    return sub(d, sci(mul(H2, Hp), 9*Cz))
def zcheck(az, bz, gz, dz):
    Az = az*az - bz*bz; Bz = az*gz - bz*dz; Cz = gz*gz - dz*dz
    return not ((az == 0 and bz == 0 and gz == 0 and dz == 0) or Az < 0 or Bz < 0 or Cz < 0)
def checkExtF2(arc, x0, x1, x2, tau, az, bz, gz, dz):
    if not zcheck(az, bz, gz, dz): return False
    s = mulpos(x0, ONE_3); u = mulpos(x1, TWO_3); v = mulpos(x2, TWO_3)
    cx, cy, (dcx_ds, dcx_du, dcx_dv), (dcy_ds, dcy_du, dcy_dv) = centerGrad(s, u, v)
    ex, ey, inv_d = arcUnit(arc, tau)
    rho, h, tp, tp2 = polar(cx, cy, ex, ey)
    if tp2[1] > R2_IV[0] or rho[0] <= 0 or rho[1] >= M_IV[0]: return False
    P = p2parts(s, u, v, ex, ey, rho, az, bz, gz, dz)
    if P['p'][1] < 0: return True
    Cz, Fz = P['Cz'], P['Fz']; c3, s3, scT, r3 = P['c3'], P['s3'], P['scT'], P['r3']
    kap = neg(mul(mulpos(tp, C1_R), add(ONEI, mulpos(tp2, C1_2R2))))
    dp_dcx = add(ex, mul(kap, ey)); dp_dcy = sub(ey, mul(kap, ex))
    dp_ds = add(mul(dp_dcx, dcx_ds), mul(dp_dcy, dcy_ds)); dp_du = add(mul(dp_dcx, dcx_du), mul(dp_dcy, dcy_du))
    dp_dv = add(mul(dp_dcx, dcx_dv), mul(dp_dcy, dcy_dv)); dp_dt = mulpos(add(neg(tp), mul(kap, h)), sci(inv_d, 2))
    Hp = mulpos(rho, C2QT); r8 = sci(r3, 8); dPr = dPdrho(rho, P, Hp)
    dP_ds = add(mul(r8, mulpos(scT, C3T2)), mul(dPr, dp_ds))
    dP_du = add(mul(r8, neg(mulpos(sub(sci(c3, Cz), sci(s3, Fz)), C9_2T3))), mul(dPr, dp_du))
    dP_dv = add(mul(r8, mulpos(add(sci(s3, Cz), sci(c3, Fz)), C9_2T3)), mul(dPr, dp_dv))
    dP_dt = add(mul(r8, dVdt(s, P, inv_d)), mul(dPr, dp_dt))
    g0 = mulpos(dP_ds, ONE_3); g1 = mulpos(dP_du, TWO_3); g2 = mulpos(dP_dv, TWO_3)
    m0, m1, m2, m3 = mid(x0), mid(x1), mid(x2), mid(tau)
    sm = mulpos(m0, ONE_3); um = mulpos(m1, TWO_3); vm = mulpos(m2, TWO_3)
    cxm, cym = centerVal(sm, um, vm); exm, eym, _ = arcUnit(arc, m3); rhom = polar(cxm, cym, exm, eym)[0]
    Pm = evalP2(sm, um, vm, exm, eym, rhom, az, bz, gz, dz)
    e = err(g0, radhi(x0)) + err(g1, radhi(x1)) + err(g2, radhi(x2)) + err(dP_dt, radhi(tau))
    return Pm[1] + e < 0
def checkCorner5D(arc, u0, u1, u2, dI, tau, az, bz, gz, dz, fixed, frho):
    if not zcheck(az, bz, gz, dz): return False
    s = add(S_LO, mulpos(u0, S_W)); u = mulpos(u1, U_W); v = mulpos(u2, V_W)
    cx, cy, (dcx_ds, dcx_du, dcx_dv), (dcy_ds, dcy_du, dcy_dv) = centerGrad(s, u, v)
    cx_d = add(cx, dI); ex, ey, inv_d = arcUnit(arc, tau)
    if fixed: rho, h, tp, tp2 = frho, Z, Z, Z
    else: rho, h, tp, tp2 = polar(cx_d, cy, ex, ey)
    if ((not fixed) and tp2[1] > R2_IV[0]) or rho[0] <= 0 or rho[1] >= M_IV[0]: return False
    P = p2parts(s, u, v, ex, ey, rho, az, bz, gz, dz)
    if P['p'][1] < 0: return True
    Cz, Fz = P['Cz'], P['Fz']; c3, s3, scT, r3 = P['c3'], P['s3'], P['scT'], P['r3']
    r8 = sci(r3, 8)
    dPs0 = mul(r8, mulpos(scT, C3T2)); dPu0 = mul(r8, neg(mulpos(sub(sci(c3, Cz), sci(s3, Fz)), C9_2T3)))
    dPv0 = mul(r8, mulpos(add(sci(s3, Cz), sci(c3, Fz)), C9_2T3)); dVt = dVdt(s, P, inv_d)
    if fixed:
        dPs, dPu, dPv, dPd, dPt = dPs0, dPu0, dPv0, Z, mul(r8, dVt)
    else:
        kap = neg(mul(mulpos(tp, C1_R), add(ONEI, mulpos(tp2, C1_2R2))))
        dp_dcx = add(ex, mul(kap, ey)); dp_dcy = sub(ey, mul(kap, ex))
        dp_ds = add(mul(dp_dcx, dcx_ds), mul(dp_dcy, dcy_ds)); dp_du = add(mul(dp_dcx, dcx_du), mul(dp_dcy, dcy_du))
        dp_dv = add(mul(dp_dcx, dcx_dv), mul(dp_dcy, dcy_dv)); dp_dt = mulpos(add(neg(tp), mul(kap, h)), sci(inv_d, 2))
        Hp = mulpos(rho, C2QT); dPr = dPdrho(rho, P, Hp)
        dPs = add(dPs0, mul(dPr, dp_ds)); dPu = add(dPu0, mul(dPr, dp_du)); dPv = add(dPv0, mul(dPr, dp_dv))
        dPd = mul(dPr, dp_dcx); dPt = add(mul(r8, dVt), mul(dPr, dp_dt))
    g0 = mulpos(dPs, S_W); g1 = mulpos(dPu, U_W); g2 = mulpos(dPv, V_W)
    m0, m1, m2, md, mt = mid(u0), mid(u1), mid(u2), mid(dI), mid(tau)
    sm = add(S_LO, mulpos(m0, S_W)); um = mulpos(m1, U_W); vm = mulpos(m2, V_W)
    exm, eym, _ = arcUnit(arc, mt)
    if fixed: rhom = frho
    else:
        cxm, cym = centerVal(sm, um, vm); rhom = polar(add(cxm, md), cym, exm, eym)[0]
    Pm = evalP2(sm, um, vm, exm, eym, rhom, az, bz, gz, dz)
    e = err(g0, radhi(u0)) + err(g1, radhi(u1)) + err(g2, radhi(u2)) + err(dPd, radhi(dI)) + err(dPt, radhi(tau))
    return Pm[1] + e < 0
# Jet6 = tuple of 7 Iv
def jc(v): return (v, Z, Z, Z, Z, Z, Z)
def jadd(a, b): return tuple(add(x, y) for x, y in zip(a, b))
def jsub(a, b): return tuple(sub(x, y) for x, y in zip(a, b))
def jneg(a): return tuple(neg(x) for x in a)
def jsci(a, k): return tuple(sci(x, k) for x in a)
def jscp(a, c): return tuple(mulpos(x, c) for x in a)
def jmul(a, b): return (mul(a[0], b[0]),) + tuple(add(mul(a[0], b[i]), mul(b[0], a[i])) for i in range(1, 7))
def jsq(a): a2 = sci(a[0], 2); return (sq(a[0]),) + tuple(mul(a2, a[i]) for i in range(1, 7))
def jinv(a):
    iv = inv(a[0]); f = neg(sq(iv)); return (iv,) + tuple(mul(f, a[i]) for i in range(1, 7))
def cjadd(a, b): return (jadd(a[0], b[0]), jadd(a[1], b[1]))
def cjsub(a, b): return (jsub(a[0], b[0]), jsub(a[1], b[1]))
def cjmul(a, b): return (jsub(jmul(a[0], b[0]), jmul(a[1], b[1])), jadd(jmul(a[0], b[1]), jmul(a[1], b[0])))
def cjmulconj(a, b): return (jadd(jmul(a[0], b[0]), jmul(a[1], b[1])), jsub(jmul(a[1], b[0]), jmul(a[0], b[1])))
def cjsq(a): return (jsub(jsq(a[0]), jsq(a[1])), jsci(jmul(a[0], a[1]), 2))
def cjscp(a, c): return (jscp(a[0], c), jscp(a[1], c))
def evalBEVal(s, u, v, e1x, e1y, p1, e2x, e2y, p2):
    if p1[0] <= 0 or p2[0] <= 0: return Z, False
    A1 = add(mulpos(inv(p1), T_IV), mulpos(p1, QT_IV)); A2 = add(mulpos(inv(p2), T_IV), mulpos(p2, QT_IV))
    al1 = (mul(A1, e1x), neg(mul(A1, e1y))); al2 = (mul(A2, e2x), neg(mul(A2, e2y)))
    ga1 = (mulpos(sub(sq(e1x), sq(e1y)), Q_IV), mulpos(sci(mul(e1x, e1y), -2), Q_IV))
    ga2 = (mulpos(sub(sq(e2x), sq(e2y)), Q_IV), mulpos(sci(mul(e2x, e2y), -2), Q_IV))
    D = csub(al1, al2); S = cadd(al1, al2); gp = cadd(ga1, ga2); gm = csub(ga1, ga2)
    den = add(sq(D[0]), sq(D[1]))
    if den[0] <= 0: return Z, False
    rho = cscp(cmulconj(gm, D), inv(den)); Q1 = csub(cscp(S, C1_2), rho); E = csub(cscp(gp, C1_2), cmul(rho, Q1))
    D2_8 = cscp(csq(D), C1_8)
    gm11 = (add(sub(mulpos(s, T2_IV), D2_8[0]), E[0]), add(neg(D2_8[1]), E[1]))
    tdq = cmul(D2_8, Q1); tre = cmul(rho, E)
    gm21 = (add(sub(neg(mulpos(u, T3_IV)), tdq[0]), tre[0]), add(sub(neg(mulpos(v, T3_IV)), tdq[1]), tre[1]))
    n1 = add(sq(gm11[0]), sq(gm11[1])); n2 = add(sq(gm21[0]), sq(gm21[1]))
    return sub(add(n1, sci(n2, 2)), ONEI), True
def evalBECore(sJ, uJ, vJ, al1, al2, ga1, ga2):
    D = cjsub(al1, al2); S = cjadd(al1, al2); gp = cjadd(ga1, ga2); gm = cjsub(ga1, ga2)
    den = jadd(jsq(D[0]), jsq(D[1]))
    if den[0][0] <= 0: return jc(Z), False
    invDen = jinv(den); gmD = cjmulconj(gm, D); rho = (jmul(gmD[0], invDen), jmul(gmD[1], invDen))
    Q1 = cjsub(cjscp(S, C1_2), rho); E = cjsub(cjscp(gp, C1_2), cjmul(rho, Q1)); D2_8 = cjscp(cjsq(D), C1_8)
    gm11 = (jadd(jsub(jscp(sJ, T2_IV), D2_8[0]), E[0]), jadd(jneg(D2_8[1]), E[1]))
    tdq = cjmul(D2_8, Q1); tre = cjmul(rho, E)
    gm21 = (jadd(jsub(jneg(jscp(uJ, T3_IV)), tdq[0]), tre[0]), jadd(jsub(jneg(jscp(vJ, T3_IV)), tdq[1]), tre[1]))
    n1 = jadd(jsq(gm11[0]), jsq(gm11[1])); n2 = jadd(jsq(gm21[0]), jsq(gm21[1]))
    return jsub(jadd(n1, jsci(n2, 2)), jc(ONEI)), True
def checkSlideBE6D(u0, u1, u2, dI, t1, t2):
    s = add(S_LO, mulpos(u0, S_W)); u = mulpos(u1, U_W); v = mulpos(u2, V_W)
    cx, cy, (dcx_ds, dcx_du, dcx_dv), (dcy_ds, dcy_du, dcy_dv) = centerGrad(s, u, v)
    cx_d = add(cx, dI)
    e1x, e1y, inv_d1 = arcUnit(0, t1); e2x, e2y, inv_d2 = arcUnit(2, t2)
    p1, h1, tp1, tp1_2 = polar(cx_d, cy, e1x, e1y); p2, h2, tp2, tp2_2 = polar(cx_d, cy, e2x, e2y)
    if tp1_2[1] > R2_IV[0] or tp2_2[1] > R2_IV[0] or p1[0] <= 0 or p1[1] >= M_IV[0] or p2[0] <= 0 or p2[1] >= M_IV[0]: return False
    def part(ex, ey, tp, tp_2, h, inv_d):
        kap = neg(mul(mulpos(tp, C1_R), add(ONEI, mulpos(tp_2, C1_2R2))))
        dpx = add(ex, mul(kap, ey)); dpy = sub(ey, mul(kap, ex))
        d0 = mulpos(add(mul(dpx, dcx_ds), mul(dpy, dcy_ds)), S_W); d1 = mulpos(add(mul(dpx, dcx_du), mul(dpy, dcy_du)), U_W)
        d2 = mulpos(add(mul(dpx, dcx_dv), mul(dpy, dcy_dv)), V_W); d3 = dpx; f = sci(inv_d, 2)
        dt = mulpos(add(neg(tp), mul(kap, h)), f)
        return d0, d1, d2, d3, dt, f
    dp1_0, dp1_1, dp1_2, dp1_3, dp1_4, f1 = part(e1x, e1y, tp1, tp1_2, h1, inv_d1)
    dp2_0, dp2_1, dp2_2, dp2_3, dp2_5, f2 = part(e2x, e2y, tp2, tp2_2, h2, inv_d2)
    ip1 = inv(p1); ip2 = inv(p2)
    A1 = add(mulpos(ip1, T_IV), mulpos(p1, QT_IV)); A2 = add(mulpos(ip2, T_IV), mulpos(p2, QT_IV))
    dA1 = sub(QT_IV, mulpos(sq(ip1), T_IV)); dA2 = sub(QT_IV, mulpos(sq(ip2), T_IV))
    a10, a11, a12, a13, a14 = (mul(dA1, x) for x in (dp1_0, dp1_1, dp1_2, dp1_3, dp1_4))
    a20, a21, a22, a23, a25 = (mul(dA2, x) for x in (dp2_0, dp2_1, dp2_2, dp2_3, dp2_5))
    de1x_4 = mulpos(neg(e1y), f1); de1y_4 = mulpos(e1x, f1); de2x_5 = mulpos(neg(e2y), f2); de2y_5 = mulpos(e2x, f2)
    al1 = ((mul(A1, e1x), mul(a10, e1x), mul(a11, e1x), mul(a12, e1x), mul(a13, e1x), add(mul(a14, e1x), mul(A1, de1x_4)), Z),
           (neg(mul(A1, e1y)), neg(mul(a10, e1y)), neg(mul(a11, e1y)), neg(mul(a12, e1y)), neg(mul(a13, e1y)),
            neg(add(mul(a14, e1y), mul(A1, de1y_4))), Z))
    al2 = ((mul(A2, e2x), mul(a20, e2x), mul(a21, e2x), mul(a22, e2x), mul(a23, e2x), Z, add(mul(a25, e2x), mul(A2, de2x_5))),
           (neg(mul(A2, e2y)), neg(mul(a20, e2y)), neg(mul(a21, e2y)), neg(mul(a22, e2y)), neg(mul(a23, e2y)), Z,
            neg(add(mul(a25, e2y), mul(A2, de2y_5)))))
    g1r = mulpos(sub(sq(e1x), sq(e1y)), Q_IV); g1i = mulpos(sci(mul(e1x, e1y), -2), Q_IV)
    g2r = mulpos(sub(sq(e2x), sq(e2y)), Q_IV); g2i = mulpos(sci(mul(e2x, e2y), -2), Q_IV)
    ga1 = ((g1r, Z, Z, Z, Z, mulpos(sci(g1i, 2), f1), Z), (g1i, Z, Z, Z, Z, mulpos(sci(g1r, -2), f1), Z))
    ga2 = ((g2r, Z, Z, Z, Z, Z, mulpos(sci(g2i, 2), f2)), (g2i, Z, Z, Z, Z, Z, mulpos(sci(g2r, -2), f2)))
    sJ = (s, S_W, Z, Z, Z, Z, Z); uJ = (u, Z, U_W, Z, Z, Z, Z); vJ = (v, Z, Z, V_W, Z, Z, Z)
    psi, ok = evalBECore(sJ, uJ, vJ, al1, al2, ga1, ga2)
    if not ok: return False
    if psi[0][0] > 0: return True
    m0, m1, m2, md, mt1, mt2 = mid(u0), mid(u1), mid(u2), mid(dI), mid(t1), mid(t2)
    sm = add(S_LO, mulpos(m0, S_W)); um = mulpos(m1, U_W); vm = mulpos(m2, V_W)
    cxm, cym = centerVal(sm, um, vm); cxm_d = add(cxm, md)
    e1xm, e1ym, _ = arcUnit(0, mt1); e2xm, e2ym, _ = arcUnit(2, mt2)
    p1m = polar(cxm_d, cym, e1xm, e1ym)[0]; p2m = polar(cxm_d, cym, e2xm, e2ym)[0]
    psim, okm = evalBEVal(sm, um, vm, e1xm, e1ym, p1m, e2xm, e2ym, p2m)
    e = err(psi[1], radhi(u0)) + err(psi[2], radhi(u1)) + err(psi[3], radhi(u2)) + err(psi[4], radhi(dI)) + \
        err(psi[5], radhi(t1)) + err(psi[6], radhi(t2))
    return okm and psim[0] - e > 0
def checkM2Global():
    sQ = (S_LO[0], add(S_LO, S_W)[1]); uQ = (0, U_W[1]); vQ = (0, V_W[1]); tS = (-TAUCAP_IV[1], TAUCAP_IV[1])
    e1x, e1y, _ = arcUnit(0, tS); e2x, e2y, _ = arcUnit(2, tS)
    rR = (RLO_IV[0], RHI_IV[1]); ip = inv(rR)
    A = add(mulpos(ip, T_IV), mulpos(rR, QT_IV)); dA = sub(QT_IV, mulpos(sq(ip), T_IV))
    al1 = ((mul(A, e1x), mul(dA, e1x), Z, Z, Z, Z, Z), (neg(mul(A, e1y)), neg(mul(dA, e1y)), Z, Z, Z, Z, Z))
    al2 = ((mul(A, e2x), Z, mul(dA, e2x), Z, Z, Z, Z), (neg(mul(A, e2y)), Z, neg(mul(dA, e2y)), Z, Z, Z, Z))
    ga1 = (jc(mulpos(sub(sq(e1x), sq(e1y)), Q_IV)), jc(mulpos(sci(mul(e1x, e1y), -2), Q_IV)))
    ga2 = (jc(mulpos(sub(sq(e2x), sq(e2y)), Q_IV)), jc(mulpos(sci(mul(e2x, e2y), -2), Q_IV)))
    psi, ok = evalBECore(jc(sQ), jc(uQ), jc(vQ), al1, al2, ga1, ga2)
    return ok and psi[1][1] < 0 and psi[2][1] < 0
def acap4(b):
    lo0, lo1, lo2 = b[0][0], b[1][0], b[2][0]; o2 = ONE * ONE; bs = max(0, 12 * o2 - lo0 * lo0)
    return 12 * o2 >= lo0 * lo0 and 144 * o2 * (lo1 * lo1 + lo2 * lo2) > bs * bs
def corner4(b): return b[0][0] * 256 >= 255 * ONE and (b[1][0] + b[1][1]) * 16 <= ONE and (b[2][0] + b[2][1]) * 16 <= ONE
def run(kind, arc, root, cmds, stats):
    stk = [tuple(tuple(x) for x in root)]
    for c in cmds:
        if not stk: return False
        b = stk.pop(); tag = c[0]; nd = len(b)
        if tag < nd and not (kind == 'ext' and tag > 3) and not (kind == 'aux' and tag > 4):
            lo, w = b[tag]
            if w % 2 != 0 or w == 0: return False
            hw = w // 2
            l = list(b); r = list(b); l[tag] = (lo, hw); r[tag] = (lo + hw, hw)
            stk.append(tuple(r)); stk.append(tuple(l)); continue
        iv = [(x[0], x[0] + x[1]) for x in b]
        if kind == 'ext':
            if tag == 4: ok = acap4(b)
            elif tag == 5: ok = corner4(b)
            elif tag == 6: ok = checkExtF2(arc, iv[0], iv[1], iv[2], (b[3][0] + HALF_NEG, b[3][0] + b[3][1] + HALF_NEG), *c[1:])
            else: return False
        elif kind == 'aux':
            if tag == 5: ok = checkCorner5D(arc, *iv, *c[1:], False, Z)
            else: return False
        else:
            if tag == 6: ok = checkCorner5D(0, iv[0], iv[1], iv[2], iv[3], iv[4], *c[1:], False, Z)
            elif tag == 7: ok = checkCorner5D(2, iv[0], iv[1], iv[2], iv[3], iv[5], *c[1:], False, Z)
            elif tag == 8: ok = checkSlideBE6D(*iv)
            else: return False
        stats[(kind, tag)] = stats.get((kind, tag), 0) + 1
        if not ok: return False
    return len(stk) == 0
def tree(t, shards, kindarc):
    toks = t['toks']; pos = [0]; bad = []
    def rec(box):
        tk = toks[pos[0]]; pos[0] += 1
        if tk[0] == 'L':
            sh = shards[tk[1]]
            if [list(x) for x in sh['root']] != [list(x) for x in box] or (sh['kind'], sh['arc']) != kindarc: bad.append(tk[1])
            return [tk[1]]
        _, nd, dim, hw, lo2 = tk
        lo, w = box[dim]
        if w != hw + hw or lo2 != lo + hw: bad.append(str(tk))
        l = list(box); r = list(box); l[dim] = [lo, hw]; r[dim] = [lo2, hw]
        return rec(l) + rec(r)
    used = rec([list(x) for x in t['root']])
    return used, bad, pos[0] == len(toks)
if __name__ == '__main__':
    t0 = time.time(); C = json.load(open(sys.argv[1])); red = sys.argv[2] if len(sys.argv) > 2 else ''
    sh = C['shards']
    if red == 'drop1': sh['ext01_0_ok']['cmds'] = sh['ext01_0_ok']['cmds'][:7] + sh['ext01_0_ok']['cmds'][8:]
    if red == 'badz':
        for nm, s in sh.items():
            if s['kind'] == 'aux': s['cmds'] = [(c[0], c[1], c[2], c[3] // 2, c[4]) if c[0] == 5 else c for c in s['cmds']]
    fails = 0; stats = {}
    for nm, s in sh.items():
        if not run(s['kind'], s['arc'], s['root'], s['cmds'], stats): fails += 1; print('FAIL shard', nm)
    # cover glue (Cover.lean trees + Aux5DCoverHolds pairing)
    U = ONE; full = [[0, U], [0, U], [0, U]]
    used = []
    for a in range(4):
        t = C['trees']['extArc%d_ok' % a]
        if t['root'] != full + [[0, U]]: fails += 1; print('FAIL ext root', a)
        u, bad, done = tree(t, sh, ('ext', a)); used += u
        if bad or not done: fails += 1; print('FAIL ext tree', a, bad[:3])
    t = C['trees']['slide6D_root_ok']
    if t['root'] != full + [[-4194304, 8388608], [-536870912, 1073741824], [-536870912, 1073741824]]: fails += 1; print('FAIL slide root')
    u, bad, done = tree(t, sh, ('slide', None)); used += u
    if bad or not done: fails += 1; print('FAIL slide tree', bad[:3])
    D = [-4194304, 8388608]; TH = [-8589934592, 17179869184]
    want = {'c13_arc1_ok': (1, full + [D, TH]), 'c13_arc3_ok': (3, full + [D, TH]), 'c2_r_ok': (0, full + [[-4194304, 0], TH]),
            'c2_l_ok': (2, full + [[4194304, 0], TH]), 'c_tail_0n_ok': (0, full + [D, [-8589934592, 8053063680]]),
            'c_tail_0p_ok': (0, full + [D, [536870912, 8053063680]]), 'c_tail_2n_ok': (2, full + [D, [-8589934592, 8053063680]]),
            'c_tail_2p_ok': (2, full + [D, [536870912, 8053063680]])}
    for nm, (a, r) in want.items():
        s = sh.get(nm)
        if s is None or s['kind'] != 'aux' or s['arc'] != a or s['root'] != r: fails += 1; print('FAIL aux pairing', nm)
    if sorted(used) != sorted(n for n, s in sh.items() if s['kind'] != 'aux'): fails += 1; print('FAIL shard use', len(used))
    singles = [checkM2Global(),
               checkCorner5D(1, (0, ONE), (0, ONE), (0, ONE), Z, (-TAUCAP_IV[1], TAUCAP_IV[1]), 256, -1, 126, 2, True, C16_25),
               checkCorner5D(3, (0, ONE), (0, ONE), (0, ONE), Z, (-TAUCAP_IV[1], TAUCAP_IV[1]), 256, 1, 121, -2, True, C16_25),
               checkCorner5D(0, (0, ONE), (0, ONE), (0, ONE), Z, (-TAUCAP_IV[1], TAUCAP_IV[1]), 256, 1, 104, -2, True, RLO_IV),
               checkCorner5D(2, (0, ONE), (0, ONE), (0, ONE), Z, (-TAUCAP_IV[1], TAUCAP_IV[1]), 256, -1, 95, 2, True, RLO_IV)]
    if not all(singles): fails += 1; print('FAIL singles', singles)
    print('leaves', sorted(stats.items()), 'shards', len(sh), 'singles', singles)
    print('RESULT A %s %d failures %.0f s' % ('PASS' if fails == 0 else 'FAIL', fails, time.time() - t0))
