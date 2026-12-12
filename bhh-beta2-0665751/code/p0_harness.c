/* D4 s56: prints program A's per-element P0 enclosures [lo hi] (gapsplit_a.c prob(), unchanged, included as text) for one cell
   and one level. usage: p0_harness i1 i2 i3 xi */
#define main a_main
#include "gapsplit_a.c"
#undef main
int main(int argc, char **argv) {
    PI_IV.lo = M_PI; PI_IV.hi = nextafter(M_PI, 4);
    int i1 = atoi(argv[1]), i2 = atoi(argv[2]), i3 = atoi(argv[3]); double xi = atof(argv[4]);
    a_ = i1 / 16.0; a1_ = a_ + 1 / 16.0; b_ = i2 / 16.0; b1_ = b_ + 1 / 16.0; s_ = i3 / 16.0; s1_ = s_ + 1 / 16.0;
    double h2p = ldexp(1, -10); ocon oc[8];
    for (double l = a_; l < a1_ - 1e-15; l += h2p) { double rl[1] = {l}, rh[1] = {l + h2p};
        for (double sg = s_; sg < s1_ - 1e-15; sg += h2p) {
            double T = (l - CC - xi) / KAP - (sg + h2p) - MARG; if (T <= 0) { printf("0 0\n"); continue; }
            int Kc = cellcons(oc, l + h2p, 1, rl, rh, sg, sg + h2p, 0, 0); int oin = (l <= T - MARG) ? 1 : 0;
            iv pv = prob(Kc, oc, 1, l, 0, T, 3 - oin, 0, 0, 0, 0, 0); printf("%.17e %.17e\n", pv.lo, pv.hi); } }
    return 0; }
