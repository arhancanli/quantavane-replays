/* PR #697 (89a) replay, program B (Quantavane, our own code, 12 Dec 2026), written separately from prog_a.py.
 *
 * Counts N_col mod p = sum over x1..x4 of w w w w prod_{6 pairs} P_col for col = red (P) and blue (D - P), where the
 * fine matrix is P((a,s),(b,t)) = F[a][k][s][t] if b = nb[a][k], else D*Cc[a][b].  Method: P = Kc + Phi with disjoint
 * supports, so prod_6 P = sum over the 64 edge masks E of prod_E Phi prod_{not E} Kc.  The masks are grouped into S4
 * orbits found by this program (one representative each, times the orbit size).  For a representative, coarse
 * classes are assigned to the 4 vertices by depth-first search (vertices of E first, E-pairs must be neighbour
 * pairs, Kc factors pruned at zero); the fine sum over the vertices of E is done by generic variable elimination
 * (minimum degree; degree 3 is handled by conditioning).  No type-specific formulas.
 * Arithmetic: uint64 modulo primes p < 2^29 (a sum of at most 40 products < 2^58 is reduced once).
 * input: binary file from export_b.py.   usage: prog_b FILE p1 [p2 ...]   prints "B p red blue" per prime.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef uint64_t u64;
#define MQ 64
static long n, K, q; static u64 D;
static int64_t *Cc, *nb, *W, *F;
static int *kid;                    /* kid[a*n+b] = k with nb[a][k] = b, else -1 */
static u64 p, *Fr, *Kc, *wr, *om;
static int E[4][4], nv, asg[4];
static u64 pool[8][2][MQ * MQ];

typedef struct { int alive[4]; u64 u[4][MQ]; const u64 *pm[4][4]; } St;

static u64 elim(const St *S, int depth) {
    int v = -1, best = 9;
    for (int i = 0; i < 4; i++) if (S->alive[i]) {
        int d = 0; for (int j = 0; j < 4; j++) if (j != i && S->alive[j] && S->pm[i][j]) d++;
        if (d < best) { best = d; v = i; }
    }
    if (v < 0) return 1;
    int nbv[3], dg = 0;
    for (int j = 0; j < 4; j++) if (j != v && S->alive[j] && S->pm[v][j]) nbv[dg++] = j;
    St T = *S; T.alive[v] = 0;
    for (int j = 0; j < 4; j++) { T.pm[v][j] = NULL; T.pm[j][v] = NULL; }
    if (dg == 0) {
        u64 s = 0; for (int i = 0; i < q; i++) s += S->u[v][i];
        return (s % p) * elim(&T, depth + 1) % p;
    }
    if (dg == 1) {
        int x = nbv[0]; const u64 *M = S->pm[v][x];
        for (int t = 0; t < q; t++) {
            u64 acc = 0; for (int s = 0; s < q; s++) acc += S->u[v][s] * M[s * q + t];
            T.u[x][t] = S->u[x][t] * (acc % p) % p;
        }
        return elim(&T, depth + 1);
    }
    if (dg == 2) {
        int x = nbv[0], y = nbv[1]; const u64 *Mx = S->pm[v][x], *My = S->pm[v][y], *Old = S->pm[x][y];
        u64 A[MQ * MQ], *N = pool[depth][0], *NT = pool[depth][1];
        for (int s = 0; s < q; s++) for (int t = 0; t < q; t++) A[s * q + t] = S->u[v][s] * Mx[s * q + t] % p;
        for (int t = 0; t < q; t++) for (int r = 0; r < q; r++) {
            u64 acc = 0; for (int s = 0; s < q; s++) acc += A[s * q + t] * My[s * q + r];
            acc %= p; if (Old) acc = acc * Old[t * q + r] % p;
            N[t * q + r] = acc; NT[r * q + t] = acc;
        }
        T.pm[x][y] = N; T.pm[y][x] = NT;
        return elim(&T, depth + 1);
    }
    /* degree 3: condition on the fine index of v */
    u64 tot = 0;
    for (int s = 0; s < q; s++) {
        St U = T;
        for (int e = 0; e < 3; e++) { int x = nbv[e]; const u64 *M = S->pm[v][x];
            for (int t = 0; t < q; t++) U.u[x][t] = S->u[x][t] * M[s * q + t] % p; }
        tot = (tot + S->u[v][s] * elim(&U, depth + 1)) % p;
    }
    return tot;
}

static u64 fine_value(void) {
    St S; memset(&S, 0, sizeof S);
    for (int i = 0; i < nv; i++) { S.alive[i] = 1; for (int s = 0; s < q; s++) S.u[i][s] = wr[asg[i] * q + s]; }
    for (int i = 0; i < nv; i++) for (int j = 0; j < nv; j++) if (i != j && E[i][j])
        S.pm[i][j] = Fr + ((size_t)asg[i] * K + kid[asg[i] * n + asg[j]]) * q * q;
    return elim(&S, 0);
}

static u64 total;
static void dfs(int i, u64 coef) {
    if (i == 4) { total = (total + coef) % p; return; }
    int par = -1; for (int j = 0; j < i; j++) if (E[j][i]) { par = j; break; }
    long cnt = par >= 0 ? K : n;
    for (long ci = 0; ci < cnt; ci++) {
        int c = par >= 0 ? (int)nb[asg[par] * K + ci] : (int)ci;
        u64 cf = coef; int okk = 1;
        for (int j = 0; j < i && okk; j++) {
            if (E[j][i]) { if (kid[asg[j] * n + c] < 0) okk = 0; }
            else { u64 kv = Kc[asg[j] * n + c]; if (!kv) okk = 0; else cf = cf * kv % p; }
        }
        if (!okk) continue;
        asg[i] = c;
        if (i >= nv) cf = cf * om[c] % p;
        if (i == nv - 1) cf = cf * fine_value() % p;
        dfs(i + 1, cf);
    }
}

static const int EP[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
static int apply(int mask, const int *pm) {
    int out = 0;
    for (int e = 0; e < 6; e++) if (mask >> e & 1) {
        int a = pm[EP[e][0]], b = pm[EP[e][1]]; if (a > b) { int t = a; a = b; b = t; }
        for (int f = 0; f < 6; f++) if (EP[f][0] == a && EP[f][1] == b) out |= 1 << f;
    }
    return out;
}
static int nverts(int mask, int *prefix) {
    int used = 0; for (int e = 0; e < 6; e++) if (mask >> e & 1) used |= (1 << EP[e][0]) | (1 << EP[e][1]);
    int c = __builtin_popcount(used); *prefix = (used == (1 << c) - 1); return c;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: prog_b FILE p...\n"); return 2; }
    FILE *fp = fopen(argv[1], "rb"); int64_t h[4];
    if (!fp || fread(h, 8, 4, fp) != 4) { fprintf(stderr, "read\n"); return 2; }
    n = h[0]; K = h[1]; q = h[2]; D = (u64)h[3];
    if (q > MQ) { fprintf(stderr, "q too large\n"); return 2; }
    Cc = malloc(8 * n * n); nb = malloc(8 * n * K); W = malloc(8 * n * q); F = malloc(8 * n * K * q * q);
    if (fread(Cc, 8, n * n, fp) != (size_t)(n * n) || fread(nb, 8, n * K, fp) != (size_t)(n * K) ||
        fread(W, 8, n * q, fp) != (size_t)(n * q) || fread(F, 8, n * K * q * q, fp) != (size_t)(n * K * q * q)) { fprintf(stderr, "short\n"); return 2; }
    fclose(fp);
    /* own schema checks */
    kid = malloc(sizeof(int) * n * n); for (long i = 0; i < n * n; i++) kid[i] = -1;
    long bad = 0;
    for (long a = 0; a < n; a++) for (long k = 0; k < K; k++) {
        long b = nb[a * K + k];
        if (b < 0 || b >= n || b == a || kid[a * n + b] >= 0) bad++; else kid[a * n + b] = (int)k;
    }
    for (long a = 0; a < n; a++) for (long b = 0; b < n; b++) {
        if (Cc[a * n + b] != 0 && Cc[a * n + b] != 1) bad++;
        if (Cc[a * n + b] != Cc[b * n + a]) bad++;
        if ((kid[a * n + b] >= 0) != (kid[b * n + a] >= 0)) bad++;
    }
    for (long a = 0; a < n; a++) for (long k = 0; k < K; k++) {
        long b = nb[a * K + k]; if (b < 0 || b >= n || kid[b * n + a] < 0) continue; long rk = kid[b * n + a];
        for (long s = 0; s < q; s++) for (long t = 0; t < q; t++) {
            int64_t v = F[((a * K + k) * q + s) * q + t];
            if (v < 0 || (u64)v > D || v != F[((b * K + rk) * q + t) * q + s]) bad++;
        }
    }
    for (long i = 0; i < n * q; i++) if (W[i] < 1) bad++;
    printf("B schema violations %ld\n", bad); fflush(stdout);
    if (bad) { printf("RESULT B FAIL (schema)\n"); return 1; }
    /* orbit representatives of the 64 masks under S4 */
    int perms[24][4], np_ = 0;
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) for (int c = 0; c < 4; c++) for (int d = 0; d < 4; d++)
        if (a != b && a != c && a != d && b != c && b != d && c != d) { perms[np_][0] = a; perms[np_][1] = b; perms[np_][2] = c; perms[np_][3] = d; np_++; }
    int seen[64] = {0}, reps[64], mult[64], nr = 0, msum = 0;
    for (int m = 0; m < 64; m++) if (!seen[m]) {
        int orb[24], no = 0, rep = -1;
        for (int i = 0; i < 24; i++) { int x = apply(m, perms[i]); int f = 0; for (int j = 0; j < no; j++) if (orb[j] == x) f = 1; if (!f) orb[no++] = x; }
        for (int j = 0; j < no; j++) { seen[orb[j]] = 1; int pre; nverts(orb[j], &pre); if (pre && (rep < 0 || orb[j] < rep)) rep = orb[j]; }
        reps[nr] = rep; mult[nr] = no; nr++; msum += no;
    }
    printf("B %d orbits, sizes sum %d:", nr, msum); for (int i = 0; i < nr; i++) printf(" %d(x%d)", reps[i], mult[i]); printf("\n");
    Fr = malloc(8 * n * K * q * q); Kc = malloc(8 * n * n); wr = malloc(8 * n * q); om = malloc(8 * n);
    for (int ai = 2; ai < argc; ai++) {
        p = strtoull(argv[ai], NULL, 10);
        u64 res[2];
        for (long i = 0; i < n * q; i++) wr[i] = (u64)W[i] % p;
        for (long a = 0; a < n; a++) { u64 s = 0; for (long t = 0; t < q; t++) s += (u64)W[a * q + t]; om[a] = s % p; }
        for (int col = 0; col < 2; col++) {
            for (long i = 0; i < n * K * q * q; i++) Fr[i] = (col ? D - (u64)F[i] : (u64)F[i]) % p;
            for (long a = 0; a < n; a++) for (long b = 0; b < n; b++) {
                u64 cc = col ? 1 - (u64)Cc[a * n + b] : (u64)Cc[a * n + b];
                Kc[a * n + b] = kid[a * n + b] >= 0 ? 0 : (D % p) * cc % p;
            }
            u64 acc = 0;
            for (int r = 0; r < nr; r++) {
                int m = reps[r], pre; memset(E, 0, sizeof E);
                for (int e = 0; e < 6; e++) if (m >> e & 1) { E[EP[e][0]][EP[e][1]] = 1; E[EP[e][1]][EP[e][0]] = 1; }
                nv = nverts(m, &pre); total = 0;
                dfs(0, 1);
                acc = (acc + (u64)mult[r] * total) % p;
            }
            res[col] = acc;
        }
        printf("B %llu %llu %llu\n", (unsigned long long)p, (unsigned long long)res[0], (unsigned long long)res[1]); fflush(stdout);
    }
    return 0;
}
