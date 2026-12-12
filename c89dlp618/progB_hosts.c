/* Program B, part 2 (own C): all 8-vertex graphs by canonical augmentation (min over n! relabellings, orbit sums checked
   against 2^(n choose 2)), then for every class the average over all 8! orderings of <v(roots,first half),v(roots,second half)>.
   Usage: progB_hosts Lnum Gnum drop < input.  Prints RESULT B_HOSTS PASS/FAIL. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef __int128 i128;
#define MAXT 400
static int T, tk[MAXT], tnf[MAXT], tdim[MAXT];
static int64_t *gram[MAXT];
static int flagtab[MAXT][512];
static int typetab[4][1 << 15];
static int perm8[40320][8], nperm;
static void pr128(i128 x){ char b[64]; int i=63; b[i]=0; int neg=x<0; if(neg) x=-x; if(!x) b[--i]='0'; while(x){ b[--i]='0'+(int)(x%10); x/=10;} if(neg) b[--i]='-'; printf("%s", b+i);}
/* code over pairs (u,v), u<v, v>=lo, ordered by v then u, of the vertex list vs[0..n-1] */
static int pcode(const uint8_t *rows, const int *vs, int n, int lo){
  int c=0,b=0; for(int v=lo; v<n; v++) for(int u=0; u<v; u++){ if(rows[vs[u]]>>vs[v]&1) c|=1<<b; b++; } return c; }
static int tcode(const uint8_t *rows, const int *vs, int k){
  int c=0,b=0; for(int v=1; v<k; v++) for(int u=0; u<v; u++){ if(rows[vs[u]]>>vs[v]&1) c|=1<<b; b++; } return c; }
static void genperms(int n, int (*out)[8], int *cnt){ int a[8]; for(int i=0;i<n;i++) a[i]=i; *cnt=0;
  for(;;){ memcpy(out[(*cnt)++], a, sizeof a); int i=n-2; while(i>=0 && a[i]>a[i+1]) i--; if(i<0) break;
    int j=n-1; while(a[j]<a[i]) j--; int t=a[i]; a[i]=a[j]; a[j]=t; for(int l=i+1,r=n-1;l<r;l++,r--){t=a[l];a[l]=a[r];a[r]=t;} } }
/* hash set of uint64 keys */
#define HS (1<<20)
static uint64_t hkey[HS]; static char hused[HS];
static int hinsert(uint64_t k){ uint64_t h=(k*0x9E3779B97F4A7C15ULL)>>44; while(hused[h]){ if(hkey[h]==k) return 0; h=(h+1)&(HS-1);} hused[h]=1; hkey[h]=k; return 1; }
static uint8_t (*pb)[256];
static int (*pp)[8]; static int np;
static uint64_t canon(int n, const uint8_t *rows, long *aut){
  uint64_t best=~0ULL; long cnt=0;
  for(int q=0;q<np;q++){ uint64_t key=0; for(int i=0;i<n;i++) key|=(uint64_t)pb[q][rows[pp[q][i]]]<<(8*i);
    if(key<best){best=key;cnt=1;} else if(key==best) cnt++; }
  *aut=cnt; return best; }
int main(int argc, char **argv){
  long long Lnum = argc>1? atoll(argv[1]) : 19779979, Gnum = argc>2? atoll(argv[2]) : 982563; int drop = argc>3? atoi(argv[3]) : 0;
  memset(flagtab,-1,sizeof flagtab); memset(typetab,-1,sizeof typetab);
  if(scanf("%d",&T)!=1||T>MAXT) return 2;
  int64_t maxg=0;
  for(int t=0;t<T;t++){ int k,nf,dim,ne; if(scanf("%d %d %d %d",&k,&nf,&dim,&ne)!=4) return 2; tk[t]=k; tnf[t]=nf; tdim[t]=dim;
    uint8_t trow[8]={0}; for(int e=0;e<ne;e++){int a,b; if(scanf("%d %d",&a,&b)!=2) return 2; trow[a]|=1<<b; trow[b]|=1<<a;}
    int id[8]={0,1,2,3,4,5,6,7}; int tc=tcode(trow,id,k); if(typetab[k/2][tc]>=0){printf("duplicate type\n");return 3;} typetab[k/2][tc]=t;
    int h=(8-k)/2, n=k+h; int tp[40320][8]; int ntp; genperms(h, (int(*)[8])tp, &ntp);
    for(int f=0;f<nf;f++){ int fn,fe; if(scanf("%d %d",&fn,&fe)!=2||fn!=n) {printf("bad flag order\n");return 2;}
      uint8_t fr[8]={0}; for(int e=0;e<fe;e++){int a,b; if(scanf("%d %d",&a,&b)!=2) return 2; fr[a]|=1<<b; fr[b]|=1<<a;}
      if(tcode(fr,id,k)!=tc){printf("flag roots differ from type\n");return 3;}
      for(int q=0;q<ntp;q++){ int vs[8]; for(int i=0;i<k;i++) vs[i]=i; for(int i=0;i<h;i++) vs[k+i]=k+tp[q][i];
        int c=pcode(fr,vs,n,k); if(flagtab[t][c]>=0 && flagtab[t][c]!=f){printf("two flags share a code\n");return 3;} flagtab[t][c]=f; } }
    int64_t *R=malloc(sizeof(int64_t)*nf*dim); for(int i=0;i<nf*dim;i++) if(scanf("%lld",(long long*)&R[i])!=1) return 2;
    gram[t]=malloc(sizeof(int64_t)*nf*nf);
    for(int i=0;i<nf;i++) for(int j=0;j<nf;j++){ i128 s=0; for(int c=0;c<dim;c++) s+=(i128)R[i*dim+c]*R[j*dim+c];
      if(s>((i128)1<<62)||s< -((i128)1<<62)){printf("gram overflow\n");return 3;} gram[t][i*nf+j]=(int64_t)s; if(s>maxg) maxg=s; if(-s>maxg) maxg=-s; }
    free(R); }
  printf("types %d max|Gram| %lld\n", T, (long long)maxg);
  /* canonical augmentation n=1..8 */
  static uint64_t lev[9][20000]; static long levaut[9][20000]; int nlev[9]={0};
  lev[1][0]=0; levaut[1][0]=1; nlev[1]=1; int complete=1;
  for(int n=2;n<=8;n++){
    static int ptmp[40320][8]; genperms(n, ptmp, &np); pp=ptmp; pb=malloc(256*(size_t)np);
    for(int q=0;q<np;q++) for(int b=0;b<256;b++){ int o=0; for(int j=0;j<n;j++) if(b>>pp[q][j]&1) o|=1<<j; pb[q][b]=o; }
    memset(hused,0,sizeof hused);
    for(int g=0; g<nlev[n-1]; g++) for(int S=0; S<(1<<(n-1)); S++){
      uint8_t rows[8]={0}; for(int i=0;i<n-1;i++) rows[i]=(lev[n-1][g]>>(8*i))&0xff;
      for(int i=0;i<n-1;i++) if(S>>i&1){ rows[i]|=1<<(n-1); rows[n-1]|=1<<i; }
      long aut; uint64_t key=canon(n,rows,&aut);
      if(hinsert(key)){ lev[n][nlev[n]]=key; levaut[n][nlev[n]]=aut; nlev[n]++; } }
    long double dummy=0; (void)dummy; long long orb=0; for(int g=0;g<nlev[n];g++) orb+= np/levaut[n][g];
    long long tot = 1LL<<(n*(n-1)/2); printf("n=%d classes %d orbit sum %lld (2^%d = %lld)\n", n, nlev[n], orb, n*(n-1)/2, tot);
    if(orb!=tot) complete=0; free(pb); }
  int nh = nlev[8] - (drop?1:0); if(drop){ long long orb=0; for(int g=0;g<nh;g++) orb+=40320/levaut[8][g]; if(orb!=(1LL<<28)) complete=0;
    printf("drop: orbit sum %lld\n", orb); }
  genperms(8, perm8, &nperm);
  const i128 D = (i128)40320*100000000000000LL;
  i128 mn=0, sum=0; long neg=0; int first=1;
  for(int g=0; g<nh; g++){
    uint8_t rows[8]; for(int i=0;i<8;i++) rows[i]=(lev[8][g]>>(8*i))&0xff;
    long ind5=0, cl7=0; for(int s=0;s<256;s++){ int pc=__builtin_popcount(s); if(pc!=5&&pc!=7) continue; int e=0;
      for(int i=0;i<8;i++) if(s>>i&1) e+=__builtin_popcount(rows[i]&s); e/=2;
      if(pc==5 && e==0) ind5++; if(pc==7 && e==21) cl7++; }
    i128 acc=0;
    for(int q=0;q<nperm;q++){ const int *s=perm8[q];
      for(int k=0;k<=6;k+=2){ int h=(8-k)/2; int t=typetab[k/2][tcode(rows,s,k)]; if(t<0) continue;
        int v1[8], v2[8]; for(int i=0;i<k;i++){v1[i]=s[i]; v2[i]=s[i];} for(int i=0;i<h;i++){ v1[k+i]=s[k+i]; v2[k+i]=s[k+h+i]; }
        int f1=flagtab[t][pcode(rows,v1,k+h,k)], f2=flagtab[t][pcode(rows,v2,k+h,k)]; if(f1<0||f2<0) continue;
        acc+=gram[t][f1*tnf[t]+f2]; } }
    i128 N = (i128)ind5*(D/56) + (i128)Gnum*cl7*(D/8)/10000 - (i128)Lnum*(D/100000000000LL) - acc;
    if(first||N<mn){mn=N;first=0;} sum+=N; if(N<0) neg++; }
  printf("hosts %d min excess ", nh); pr128(mn); printf("/"); pr128(D); printf("; sum of excess "); pr128(sum); printf("; negatives %ld\n", neg);
  int ok = complete && neg==0 && nlev[8]==12346;
  printf("RESULT B_HOSTS %s L=%llde-11 gamma=%llde-4 hosts=%d min=", ok?"PASS":"FAIL", Lnum, Gnum, nh); pr128(mn); printf("\n");
  return ok?0:1; }
