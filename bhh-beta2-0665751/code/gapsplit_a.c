/* D3 s47 PROGRAM A (C, outward rounding) for the BHH neighbour-split gap term (GAP_SPLIT.md, Lemma split-levels, S = {1}, atom e = 0).
   For a holder cell C (1/16 box of d1,d2,d3 of o) and holder level xi_j it bounds
     PlowC0 <= P^o(C n {z(o,p1) >= xi})                      (2-point Mecke over p = p1; p-bins and sigma-bins of width h2p, DOWN)
     NupC0  >= E^o[N''_xi ; C n {z(o,p1) >= xi}]             (3-point Mecke over p, u; polar u-bins; xi-groups; UP; + paper tail)
     PupC   >= P^o(C),  NlowC <= E^o[N_xi ; C]               (exact Poisson; 2-point Mecke over u, DOWN)
   and the pair gain dxi_j * (PlowC0 - NupC0/2 - max(0, PupC - NlowC/2)) when positive.
   Validity: (1/2)E[A] >= Aval - sum_{(C,j) in R} dxi_j h_{C,j} + sum_{(C,j) in R} dxi_j T0_{C,j}, h_{C,j} <= (P(C)-E[N;C]/2)_+ <= U.
   Every event is replaced by a superset (UP) or subset (DOWN) defined by Poisson counts in disks around reference points; the
   count probabilities are evaluated in interval arithmetic (outward rounding of + * by a relative 4.5e-16 step, exp widened
   2 ulps, areas with an a-priori error bound). usage: gapsplit_a cells.txt ncells h2p h2n h3 hu nphi gw1 gw2 red [detail]
   red: 0 none, 1 = level shifted one bin (PlowC0 at xi_{j-1}), 2 = flipped inequality (sigma_{i-1} for sigma_i in PlowC0 threshold). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct { double lo, hi; } iv;
#define RD(x) ((x) - fabs(x) * 4.5e-16 - 1e-307)
#define RU(x) ((x) + fabs(x) * 4.5e-16 + 1e-307)
static inline iv mk(double a) { iv r = {a, a}; return r; }
static inline iv add(iv a, iv b) { iv r = {RD(a.lo + b.lo), RU(a.hi + b.hi)}; return r; }
static inline iv sub(iv a, iv b) { iv r = {RD(a.lo - b.hi), RU(a.hi - b.lo)}; return r; }
static inline iv clip0(iv a) { if (a.lo < 0) a.lo = 0; if (a.hi < 0) a.hi = 0; return a; }
static inline iv mulp(iv a, iv b) { iv r = {RD(a.lo * b.lo), RU(a.hi * b.hi)}; if (r.lo < 0) r.lo = 0; return r; }
static inline iv divk(iv a, double k) { iv r = {RD(a.lo / k), RU(a.hi / k)}; if (r.lo < 0) r.lo = 0; return r; }
static inline iv expneg(iv a) { iv r = {nextafter(nextafter(exp(-a.hi), 0), 0), nextafter(nextafter(exp(-a.lo), 2), 2)}; if (r.hi > 1) r.hi = 1; return r; }
static const double KAP = 0.54, CC = -0.08, MARG = 1e-12;
static iv PI_IV;
#define U53 1.1102230246251565e-16
/* area of the intersection of k disks (k = 2 or 3); *err = a-priori bound of |computed - exact| (exact = disks with these doubles) */
static double inter_area(int k, const double *cx, const double *cy, const double *r, double *err) {
    for (int i = 0; i < k; i++) if (r[i] <= 0) { *err = 0; return 0; }
    for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) {
        double d = hypot(cx[j] - cx[i], cy[j] - cy[i]);
        if (d >= r[i] + r[j]) { *err = 1e-14 * (1 + r[i] * r[i] + r[j] * r[j]); return 0; } }
    double area = 0, e = 0;
    for (int i = 0; i < k; i++) {
        double s[8], t[8]; int na = 1, empty = 0; s[0] = 0; t[0] = 2 * M_PI; double bmax = 0;
        for (int j = 0; j < k && !empty; j++) {
            if (j == i) continue;
            double dx = cx[j] - cx[i], dy = cy[j] - cy[i], d = hypot(dx, dy);
            if (d == 0 && r[i] == r[j]) { if (j < i) empty = 1; continue; }
            if (d + r[i] <= r[j]) continue;              /* circle i inside disk j */
            if (d + r[j] <= r[i]) { empty = 1; continue; } /* disk j strictly inside disk i: circle i outside disk j */
            double x = (d * d + r[i] * r[i] - r[j] * r[j]) / (2 * d * r[i]); if (x > 1) x = 1; if (x < -1) x = -1;
            double be = acos(x), al = atan2(dy, dx);
            double Ex = 16 * U53 * (d * d + r[i] * r[i] + r[j] * r[j]) / (2 * d * r[i]);
            double db = 2.23 * sqrt(Ex) + 4e-15; if (db > bmax) bmax = db;
            double s2 = fmod(al - be, 2 * M_PI); if (s2 < 0) s2 += 2 * M_PI; double w2 = 2 * be;
            double ns[8], nt[8]; int nn = 0;
            for (int q = 0; q < na; q++) for (int sh = -1; sh <= 1; sh++) {
                double lo = fmax(s[q], s2 + sh * 2 * M_PI), hi = fmin(t[q], s2 + sh * 2 * M_PI + w2);
                if (hi > lo && nn < 8) { ns[nn] = lo; nt[nn] = hi; nn++; } }
            na = nn; memcpy(s, ns, sizeof ns); memcpy(t, nt, sizeof nt); if (na == 0) empty = 1;
        }
        if (empty) continue;
        for (int q = 0; q < na; q++) {
            area += 0.5 * (r[i] * r[i] * (t[q] - s[q]) + r[i] * cx[i] * (sin(t[q]) - sin(s[q])) - r[i] * cy[i] * (cos(t[q]) - cos(s[q])));
            e += (r[i] * r[i] + r[i] * hypot(cx[i], cy[i])) * (bmax + 8 * U53 * 7) + 64 * U53 * (r[i] * r[i] * 7 + 4 * r[i] * hypot(cx[i], cy[i]));
        }
    }
    *err = e + 1e-14 * (1 + r[0] * r[0]); if (area < 0) area = 0; return area;
}
static iv area_iv(int k, const double *cx, const double *cy, const double *r) { double e; double a = inter_area(k, cx, cy, r, &e); iv v = {RD(a - e), RU(a + e)}; return clip0(v); }
static iv disk_iv(double R) { return mulp(PI_IV, mulp(mk(R), mk(R))); }
typedef struct { double R; int lo, hi; } ocon;   /* Phi-count c in B(o,R): c >= lo (lo<=0: none), c <= hi (hi>=99: none) */
static iv ST[5][4][3], NS[5][4][3];
static void pmf(iv A, iv *p) {  /* p[0..3] = P(n), p[4] = P(n >= 4) */
    iv e = expneg(A); p[0] = e; p[1] = mulp(e, A); p[2] = divk(mulp(p[1], A), 2); p[3] = divk(mulp(p[2], A), 3);
    iv s = add(add(p[0], p[1]), add(p[2], p[3])); iv t = {RD(1 - s.hi), RU(1 - s.lo)}; t = clip0(t); if (t.hi > 1) t.hi = 1; p[4] = t; }
static int LP, HU;
static void conv(iv A, int ino, int inp, int inu) {
    if (A.hi <= 0) return;
    iv p[5]; pmf(A, p); memset(NS, 0, sizeof NS);
    for (int a = 0; a < 5; a++) for (int b = 0; b <= LP; b++) for (int c = 0; c <= HU; c++) {
        iv v = ST[a][b][c]; if (v.hi <= 0) continue;
        for (int n = 0; n <= 4; n++) {
            int a2 = ino ? (a + n > 4 ? 4 : a + n) : a, b2 = inp ? (b + n > LP ? LP : b + n) : b, c2 = inu ? c + n : c;
            if (c2 > HU) continue;
            NS[a2][b2][c2] = add(NS[a2][b2][c2], mulp(v, p[n]));
        }
    }
    memcpy(ST, NS, sizeof ST);
}
/* P(Phi counts satisfy: o-constraints (sorted by R), #Phi in B(p,Tp) >= Lp (hasp), #Phi in B(u,Tu) <= Hu (hasu)) */
static iv prob(int K, const ocon *oc, int hasp, double px, double py, double Tp, int Lp, int hasu, double ux, double uy, double Tu, int Hu) {
    iv zero = {0, 0};
    for (int k = 0; k < K; k++) { if (oc[k].hi < 0) return zero; if (oc[k].hi < 99 && oc[k].hi > 3) { fprintf(stderr, "hi>3\n"); exit(2); } if (oc[k].lo > 4) return zero; }
    if (hasp && (Lp <= 0 || Tp <= 0)) { if (Lp > 0) return zero; hasp = 0; }
    if (hasu && Tu <= 0) hasu = 0;
    if (hasu && Hu < 0) return zero;
    LP = hasp ? (Lp > 3 ? 3 : Lp) : 0; if (hasp && Lp > 3) return zero; /* cannot happen (Lp <= 3) */
    HU = hasu ? Hu : 0; if (HU > 2) HU = 2;
    memset(ST, 0, sizeof ST); ST[0][0][0] = mk(1);
    double cx[3], cy[3], rr[3];
    iv Fp = zero, Gu = zero, Hpu = zero, Rprev2 = zero;
    for (int k = 0; k <= K; k++) {
        int outer = (k == K); double R = outer ? 0 : oc[k].R;
        iv F = zero, G = zero, H = zero, Dk = zero;
        if (!outer) {
            Dk = disk_iv(R);
            if (hasp) { cx[0] = 0; cy[0] = 0; rr[0] = R; cx[1] = px; cy[1] = py; rr[1] = Tp; F = area_iv(2, cx, cy, rr); }
            if (hasu) { cx[0] = 0; cy[0] = 0; rr[0] = R; cx[1] = ux; cy[1] = uy; rr[1] = Tu; G = area_iv(2, cx, cy, rr); }
            if (hasp && hasu) { cx[0] = 0; cy[0] = 0; rr[0] = R; cx[1] = px; cy[1] = py; rr[1] = Tp; cx[2] = ux; cy[2] = uy; rr[2] = Tu; H = area_iv(3, cx, cy, rr); }
        } else {
            if (hasp) F = disk_iv(Tp);
            if (hasu) G = disk_iv(Tu);
            if (hasp && hasu) { cx[0] = px; cy[0] = py; rr[0] = Tp; cx[1] = ux; cy[1] = uy; rr[1] = Tu; H = area_iv(2, cx, cy, rr); }
        }
        iv Apu = clip0(sub(H, Hpu)), Ap = clip0(sub(sub(F, Fp), Apu)), Au = clip0(sub(sub(G, Gu), Apu));
        if (!outer) { iv A0 = clip0(add(sub(sub(sub(Dk, Rprev2), sub(F, Fp)), sub(G, Gu)), Apu)); conv(A0, 1, 0, 0); Rprev2 = Dk; }
        if (hasp) conv(Ap, !outer, 1, 0);
        if (hasu) conv(Au, !outer, 0, 1);
        if (hasp && hasu) conv(Apu, !outer, 1, 1);
        Fp = F; Gu = G; Hpu = H;
        if (!outer) for (int a = 0; a < 5; a++) if ((oc[k].lo > 0 && a < oc[k].lo) || (oc[k].hi < 99 && a > oc[k].hi))
            for (int b = 0; b <= LP; b++) for (int c = 0; c <= HU; c++) ST[a][b][c] = zero;
    }
    iv tot = zero;
    for (int a = 0; a < 5; a++) for (int c = 0; c <= HU; c++) tot = add(tot, ST[a][LP][c]);
    if (tot.hi > 1) tot.hi = 1; return tot;
}
/* membership of a point with radius in (rl, rh] in closed B(o,R): 1 in, 0 out, 2 unknown */
static int memb(double rl, double rh, double R) { if (rh <= R) return 1; if (rl >= R) return 0; return 2; }
/* o-constraint with deterministic points (memberships m[]), direction up=1 (superset) / 0 (subset) */
static ocon mkcon(double R, int lo, int hi, int nm, const int *m, int up) {
    int in = 0, unk = 0; for (int i = 0; i < nm; i++) { if (m[i] == 1) in++; else if (m[i] == 2) unk++; }
    ocon o; o.R = R;
    if (hi < 99) { o.hi = hi - in - (up ? 0 : unk); o.lo = 0; } else { o.lo = lo - in - (up ? unk : 0); o.hi = 99; }
    return o;
}
static int cmpo(const void *a, const void *b) { double x = ((const ocon *)a)->R, y = ((const ocon *)b)->R; return (x > y) - (x < y); }
static double a_, a1_, b_, b1_, s_, s1_;
/* the cell's d2,d3 constraints (+ d1 via B(o,r0) empty with hi 0) for deterministic points with radius bins (rl[i], rh[i]] */
static int cellcons(ocon *oc, double r0, int n, const double *rl, const double *rh, double sg0, double sg1, int up, int withd1) {
    int K = 0, m[2];
    double Rs[6]; int los[6], his[6], c = 0;
    if (withd1) { Rs[c] = a_; los[c] = 0; his[c++] = 0; Rs[c] = a1_; los[c] = 1; his[c++] = 99; }
    else { Rs[c] = r0; los[c] = 0; his[c++] = 0; }
    Rs[c] = b_; los[c] = 0; his[c++] = 1; Rs[c] = b1_; los[c] = 2; his[c++] = 99;
    Rs[c] = sg0; los[c] = 0; his[c++] = 2; Rs[c] = sg1; los[c] = 3; his[c++] = 99;
    for (int k = 0; k < c; k++) { for (int i = 0; i < n; i++) m[i] = memb(rl[i], rh[i], Rs[k]); oc[K++] = mkcon(Rs[k], los[k], his[k], (!withd1 && k == 0) ? 0 : n, m, up); /* empty disk B(o,r0): Phi only */ }
    qsort(oc, K, sizeof(ocon), cmpo); return K;
}
static double LEV[260]; static int NL;
static ocon OC2[8];
/* contribution of one u-sector (radial [m,m+hu], angles [f1,f2] in (0,pi)) for p-bin [l,l+h3], sigma-bin [sg,sg+hs] (UP) */
static double sector(double l, double h3, double sg, double hs, double m, double hu, double f1, double f2, double glo, double ghi, int Kc) {
    double pr = l + h3, dphi = f2 - f1, fc = 0.5 * (f1 + f2);
    double Tp = (l + h3 - CC - glo) / KAP - sg + MARG;                  /* p-hat at bin top: no p slack (1/kappa > 1) */
    double Tu = (m - CC - ghi) / KAP - (sg + hs) - (m + hu) * dphi / 2 - MARG;  /* u-hat at radius m: radial slack free */
    double cxu = (m + hu / 2) * cos(fc), cyu = (m + hu / 2) * sin(fc), radu = hu / 2 + (m + hu) * dphi / 2, radp = h3 / 2;
    double dc = hypot(cxu - (l + h3 / 2), cyu), dmin = dc - radu - radp, dmax = dc + radu + radp;
    double taum = (m - CC - ghi) / KAP - (sg + hs);
    int Lp = 3 - (pr <= Tp + MARG ? 1 : 0) - (dmin <= Tp + MARG ? 1 : 0);
    int Hu = 2 - (m <= taum - MARG ? 1 : 0) - (dmax <= taum - MARG ? 1 : 0);
    iv pv = prob(Kc, OC2, 1, pr, 0, Tp, Lp, 1, m * cos(fc), m * sin(fc), Tu, Hu);
    double w = M_PI * ((l + h3) * (l + h3) - l * l) * ((m + hu) * (m + hu) - m * m) * dphi;   /* (1/2)*dphi*2 */
    return RU(RU(w * 1.0000000001) * pv.hi);
}
int main(int argc, char **argv) {
    if (argc < 13) { fprintf(stderr, "usage: cells n h2p h2n h3 hs hu nphi_fine gw1 gw2 red rhobar_x16 [detail]\n"); return 1; }
    PI_IV.lo = M_PI; PI_IV.hi = nextafter(M_PI, 4);
    FILE *f = fopen(argv[1], "r"); int ncell = atoi(argv[2]);
    double h2p = ldexp(1, -atoi(argv[3])), h2n = ldexp(1, -atoi(argv[4])), h3 = ldexp(1, -atoi(argv[5])), hs = ldexp(1, -atoi(argv[6])), hu = ldexp(1, -atoi(argv[7]));
    int nphi = atoi(argv[8]); double gw1 = ldexp(1, -atoi(argv[9])), gw2 = ldexp(1, -atoi(argv[10])); int red = atoi(argv[11]);
    double RHOBAR = atoi(argv[12]) / 16.0;
    FILE *det = argc > 13 ? fopen(argv[13], "w") : NULL;
    LEV[0] = 0; NL = 1;
    while (LEV[NL - 1] < 0.03125) { LEV[NL] = LEV[NL - 1] + ldexp(1, -10); NL++; }
    while (LEV[NL - 1] < 0.125) { LEV[NL] = LEV[NL - 1] + ldexp(1, -9); NL++; }
    while (NL < 200) { LEV[NL] = LEV[NL - 1] + ldexp(1, -8); NL++; }
    double total_lo = 0; ocon oc[8]; long nev = 0;
    for (int ci = 0; ci < ncell; ci++) {
        int i1, i2, i3; double mg; if (fscanf(f, "%d %d %d %lf", &i1, &i2, &i3, &mg) != 4) break;
        a_ = i1 / 16.0; a1_ = a_ + 1 / 16.0; b_ = i2 / 16.0; b1_ = b_ + 1 / 16.0; s_ = i3 / 16.0; s1_ = s_ + 1 / 16.0;
        int K = cellcons(oc, 0, 0, NULL, NULL, s_, s1_, 1, 1);
        iv PC = prob(K, oc, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
        double cellgain = 0; int npairs = 0; double gcur_lo = -1, gcur_hi = -1, Nup = 0;
        for (int j = 1; j < NL; j++) {
            double xi = LEV[j], dxi = LEV[j] - LEV[j - 1];
            /* PlowC0 (DOWN): p-hat at bin bottom l, threshold t(l, xi, sigma_i) */
            double xiP = (red == 1) ? LEV[j - 1] : xi; iv P0 = {0, 0};
            for (double l = a_; l < a1_ - 1e-15; l += h2p) {
                double rl[1] = {l}, rh[1] = {l + h2p};
                for (double sg = s_; sg < s1_ - 1e-15; sg += h2p) {
                    double sgt = (red == 2) ? sg : sg + h2p;
                    double T = (l - CC - xiP) / KAP - sgt - MARG; if (T <= 0) continue;
                    int Kc = cellcons(oc, l + h2p, 1, rl, rh, sg, sg + h2p, 0, 0);
                    int oin = (l <= T - MARG) ? 1 : 0;
                    iv pv = prob(Kc, oc, 1, l, 0, T, 3 - oin, 0, 0, 0, 0, 0); nev++;
                    iv w = mulp(PI_IV, mk((l + h2p) * (l + h2p) - l * l));
                    P0 = add(P0, mulp(w, pv));
                }
            }
            if (P0.lo <= 0) continue;
            double gw = (xi <= 0.125 + 1e-15) ? gw1 : gw2;
            double glo = floor((xi - 1e-15) / gw) * gw, ghi = glo + gw; if (glo < 0) glo = 0;
            if (xi <= 0.125 + 1e-15 && ghi > 0.125) ghi = 0.125;
            if (glo != gcur_lo || ghi != gcur_hi) {   /* NupC0 (UP) on the xi-group (glo, ghi] */
                gcur_lo = glo; gcur_hi = ghi; double N = 0;
                for (double l = a_; l < a1_ - 1e-15; l += h3) for (double sg = s_; sg < s1_ - 1e-15; sg += hs)
                    for (double m = l, hm = hs; m < RHOBAR - 1e-15; m += hm) {
                        hm = (m < s1_ - 1e-15) ? hs : hu;   /* radial u-bins aligned with the sigma-bins inside B(o,s1) */
                        double rl[2] = {l, m}, rh[2] = {l + h3, m + hm};
                        int Kc = cellcons(OC2, l, 2, rl, rh, sg, sg + hs, 1, 0);
                        int nc = 8; double dfc = M_PI / nc;
                        for (int q = 0; q < nc; q++) {
                            double v = sector(l, h3, sg, hs, m, hm, q * dfc, (q + 1) * dfc, glo, ghi, Kc); nev++;
                            if (v > 1e-10) { double vf = 0; int nf = nphi / nc; for (int r = 0; r < nf; r++) { vf = RU(vf + sector(l, h3, sg, hs, m, hm, q * dfc + r * dfc / nf, q * dfc + (r + 1) * dfc / nf, glo, ghi, Kc)); nev++; } if (vf < v) v = vf; }
                            N = RU(N + v);
                        }
                    }
                double g = (RHOBAR - CC - ghi) / KAP - s1_, x0 = M_PI * g * g, rat = RHOBAR / g; if (rat < KAP) rat = KAP;
                double tail = KAP * rat * exp(-x0) * (x0 * x0 / 2 + 2 * x0 + 3) * 1.01 + 1e-300;
                Nup = RU(N + tail);
                if (det) fprintf(det, "GROUP %d %d %d (%.6f,%.6f] Nup=%.6e tail=%.2e\n", i1, i2, i3, glo, ghi, Nup, tail);
            }
            double T0 = RD(P0.lo - RU(Nup / 2));
            if (det && T0 <= 0) fprintf(det, "%d %d %d xi=%.10f P0lo=%.6e Nup=%.6e T0<=0\n", i1, i2, i3, xi, P0.lo, Nup);
            if (T0 <= 0) continue;
            iv NL_ = {0, 0}; double U = RU(PC.hi);   /* U = (PupC - NlowC/2)_+, NlowC accumulated (DOWN) until U = 0 */
            for (double l = a_; l < RHOBAR - 1e-15 && U > 0; l += h2n) {
                double rl[1] = {l}, rh[1] = {l + h2n};
                for (double sg = s_; sg < s1_ - 1e-15; sg += h2n) {
                    double T = (l + h2n - CC - xi) / KAP - sg + MARG;   /* u-hat at bin top */
                    int Kc = cellcons(oc, 0, 1, rl, rh, sg, sg + h2n, 0, 1);
                    int oin = (l <= T + MARG) ? 1 : 0;
                    iv pv = prob(Kc, oc, 0, 0, 0, 0, 0, 1, l + h2n, 0, T, 2 - oin); nev++;
                    iv w = mulp(PI_IV, mk((l + h2n) * (l + h2n) - l * l));
                    NL_ = add(NL_, mulp(w, pv));
                }
                U = RU(PC.hi - RD(NL_.lo / 2)); if (U < 0) U = 0;
            }
            double gpair = RD(dxi * RD(T0 - U));
            if (det) fprintf(det, "%d %d %d xi=%.10f P0lo=%.6e Nup=%.6e PCup=%.6e Nlow=%.6e U=%.3e gain=%.4e\n", i1, i2, i3, xi, P0.lo, Nup, PC.hi, NL_.lo, U, gpair > 0 ? gpair : 0);
            if (gpair > 0) { cellgain = RD(cellgain + gpair); npairs++; }
        }
        total_lo = RD(total_lo + cellgain);
        printf("CELL %d %d %d PC=[%.10e,%.10e] gain_lo=%.17e pairs=%d model=%.3e cum=%.8e evals=%ld\n", i1, i2, i3, PC.lo, PC.hi, cellgain, npairs, mg, total_lo, nev);
        fflush(stdout); if (det) fflush(det);
    }
    printf("RESULT gapsplit_a cells=%d red=%d certified_gain_lo=%.17e\n", ncell, red, total_lo);
    return 0;
}
