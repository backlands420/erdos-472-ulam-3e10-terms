// Independent checker for Ulam greedy prime sequence (A389713).
// q1=3,q2=5, q_{n+1} = least prime q_n + q_i - 1, 1<=i<=n, i increasing.
// Usage: ./ulam                      -> bootstrap from n=2, print q_10,q_100,q_1000,q_1e6
//        ./ulam n0 q0 steps          -> restart from (n0,q0), run 'steps' steps
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64; typedef unsigned __int128 u128;

#define KMAX 20000          // stored prefix terms
#define BASELIM 2100000     // base primes (sqrt(4.4e12))
#define WBITS (1u<<25)      // odd numbers per window (range 2^26)

static u64 pre[KMAX+1];     // pre[1..KMAX]
static uint32_t *bp; static int nbp;
static uint8_t *win; static u64 L, H; // window covers odd x in [L, H)

static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powmod(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int mr(u64 n){ // deterministic for n < 3.3e24 with first 12 prime bases
  static const u64 B[12]={2,3,5,7,11,13,17,19,23,29,31,37};
  if(n<2)return 0; for(int i=0;i<12;i++){if(n==B[i])return 1; if(n%B[i]==0)return 0;}
  u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){u64 x=powmod(B[i],d,n); if(x==1||x==n-1)continue; int ok=0;
    for(int r=1;r<s;r++){x=mulmod(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;}
  return 1;
}

static void base_sieve(void){
  uint8_t *c=calloc(BASELIM+1,1); bp=malloc(sizeof(uint32_t)*200000); nbp=0;
  for(u64 i=2;i<=BASELIM;i++){ if(!c[i]){ if(i>2) bp[nbp++]=(uint32_t)i; for(u64 j=i*i;j<=BASELIM;j+=i)c[j]=1; } }
  free(c);
}

static void make_window(u64 start){ // start any; window of odd numbers from start|1
  L = start|1; H = L + 2*(u64)WBITS;
  if((u128)(H)>(u128)BASELIM*BASELIM){fprintf(stderr,"ERROR: window beyond base-prime range\n");exit(2);}
  memset(win,1,WBITS);
  for(int k=0;k<nbp;k++){ u64 p=bp[k]; u64 pp=p*p; if(pp>=H)break;
    u64 s; if(pp>=L) s=pp; else { s=((L+p-1)/p)*p; if(!(s&1)) s+=p; }
    for(u64 x=(s-L)>>1; x<WBITS; x+=p) win[x]=0; }
  if(L==1) win[0]=0; // 1 not prime
}
static long long nwin=0;
static inline int isprime_w(u64 x){ // x odd
  if(x>=H || x<L){ make_window(x > 64 ? x - 64 : 1); nwin++; }
  return win[(x-L)>>1];
}

int main(int argc,char**argv){
  base_sieve(); win=malloc(WBITS);
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  // bootstrap prefix (and optionally up to 1e6)
  pre[1]=3; pre[2]=5;
  int boot = (argc<4);
  u64 n=2, q=5, target = boot ? 1000000ULL : KMAX;
  u64 maxgap=0, maxi=0, spot=0, nstored=2;
  L=H=0;
  #define STEP_BODY \
    { u64 i, cand=0; int found=0; u64 lim = n < nstored ? n : nstored; \
      for(i=1;i<=lim;i++){ cand=q+pre[i]-1; if(isprime_w(cand)){found=1;break;} } \
      if(!found){fprintf(stderr,"ERROR: no prime candidate at n=%llu q=%llu with i<=%llu\n",(unsigned long long)n,(unsigned long long)q,(unsigned long long)lim);exit(3);} \
      if((n & 0xFFFFF)==0){ /* MR spot check: chosen prime, rejected composite */ \
        if(!mr(cand)){fprintf(stderr,"ERROR MR: %llu not prime\n",(unsigned long long)cand);exit(4);} \
        for(u64 j=1;j<i;j++) if(mr(q+pre[j]-1)){fprintf(stderr,"ERROR MR: rejected %llu is prime\n",(unsigned long long)(q+pre[j]-1));exit(4);} \
        spot++; } \
      if(i>maxi)maxi=i; if(cand-q>maxgap)maxgap=cand-q; q=cand; n++; \
      if(n<=KMAX){pre[n]=q; nstored=n;} }
  while(n<target){ STEP_BODY
    if(boot && (n==10||n==100||n==1000||n==1000000)) printf("q_%llu = %llu\n",(unsigned long long)n,(unsigned long long)q); }
  printf("prefix: stored %llu terms, q_%d=%llu; bootstrap max i=%llu maxgap=%llu\n",(unsigned long long)nstored,KMAX,(unsigned long long)pre[KMAX],(unsigned long long)maxi,(unsigned long long)maxgap);
  if(boot){ printf("MR spot checks: %llu\n",(unsigned long long)spot); return 0; }
  n=strtoull(argv[1],0,10); q=strtoull(argv[2],0,10); u64 steps=strtoull(argv[3],0,10);
  if(!mr(q)){fprintf(stderr,"ERROR: start q not prime\n");return 5;}
  u64 end=n+steps; maxgap=0; maxi=0; spot=0; L=H=0; nwin=0;
  while(n<end){ STEP_BODY
    if(n%100000000ULL==0){clock_gettime(CLOCK_MONOTONIC,&t1);
      printf("  n=%llu q=%llu maxgap=%llu maxi=%llu t=%.1fs\n",(unsigned long long)n,(unsigned long long)q,(unsigned long long)maxgap,(unsigned long long)maxi,(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec));fflush(stdout);} }
  if(!mr(q)){fprintf(stderr,"ERROR: final q not prime by MR\n");return 6;}
  clock_gettime(CLOCK_MONOTONIC,&t1);
  printf("RESULT n=%llu q=%llu maxgap=%llu maxi=%llu windows=%lld MRspots=%llu time=%.1fs\n",(unsigned long long)n,(unsigned long long)q,(unsigned long long)maxgap,(unsigned long long)maxi,nwin,(unsigned long long)spot,(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec));
  return 0;
}
