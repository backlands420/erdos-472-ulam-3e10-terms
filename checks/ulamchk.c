/* Independent re-computation for Erdős #472 (written separately from ulam.c).
   Different sieve: bit-packed odd-only bitset over windows of 2^30 numbers, sieved inline (single thread),
   windows overlap by 2^20 so every candidate lies in the current window; every 65536th primality decision
   is re-tested with deterministic Miller-Rabin (bases = first 12 primes). Prints the same checkpoints. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned long long U; typedef unsigned __int128 W;
static U mulm(U a,U b,U m){return (W)a*b%m;} static U pw(U a,U e,U m){U r=1;a%=m;while(e){if(e&1)r=mulm(r,a,m);a=mulm(a,a,m);e>>=1;}return r;}
static int mr(U n){ static const U B[12]={2,3,5,7,11,13,17,19,23,29,31,37}; if(n<2)return 0; for(int i=0;i<12;i++) if(n%B[i]==0) return n==B[i]; U d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){U x=pw(B[i],d,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulm(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
static U *bp; static long nb; static uint64_t *bits; static U WL, WR; /* window [WL,WR) */
#define WSIZE (1ULL<<30)
#define OVER (1ULL<<20)
static void build(U L){ WL=L; WR=L+WSIZE; U nbits=WSIZE/2; memset(bits,0xff,nbits/8); /* bit j <-> WL+2j+1 (WL even) */
  if(L==0) bits[0]&=~1ULL;
  for(long i=1;i<nb;i++){ U p=bp[i]; if(p*p>=WR) break; U s=p*p; if(s<WL){ s=(WL+p-1)/p*p; if(!(s&1)) s+=p; } for(U m=s;m<WR;m+=2*p){ U j=(m-WL)>>1; bits[j>>6]&=~(1ULL<<(j&63)); } } }
static int isp(U v){ if(v<WL || v>=WR){ fprintf(stderr,"window miss %llu\n",v); exit(4);} U j=(v-WL)>>1; return (bits[j>>6]>>(j&63))&1; }
int main(int argc,char**argv){ U N=strtoull(argv[1],0,10), QMAX=strtoull(argv[2],0,10);
  U P=(U)sqrtl((long double)QMAX)+WSIZE/1000+10; P=(U)sqrtl((long double)(QMAX+WSIZE))+10; char*c=calloc(P+1,1); bp=malloc(8*(P/2+100)); for(U i=2;i<=P;i++) if(!c[i]){bp[nb++]=i; for(U j=i*i;j<=P;j+=i)c[j]=1;}
  bits=malloc(WSIZE/16+64); build(0);
  U cap=2000000; U *q=malloc(8*cap); q[0]=3;q[1]=5; U n=2,cur=5,S=0,mg=2,ga=0,dec=0,cp=10,mrc=0; U fnv=1469598103934665603ULL;
  while(n<N){ if(cur+OVER>=WR) build(cur-(cur&1)); U i;
    for(i=0;;i++){ if(i>=n||i>=cap){fprintf(stderr,"stuck/overflow at n=%llu\n",n);return 2;} U cd=cur+q[i]-1; dec++; int pr=isp(cd);
      if((dec&65535)==0){ mrc++; if(pr!=mr(cd)){fprintf(stderr,"MR disagreement at %llu\n",cd);return 3;} } if(pr) break; }
    U nx=cur+q[i]-1; if(i+1>S)S=i+1; if(q[i]-1>mg){mg=q[i]-1;ga=n;} if(n<cap) q[n]=nx; n++; cur=nx; fnv=(fnv^cur)*1099511628211ULL;
    if(n==cp){ printf("fnv(q_3..q_N)=%016llx N=%llu q_N=%llu S_N=%llu maxgap=%llu (first at transition n=%llu) decisions=%llu MRchecks=%llu\n",fnv,n,cur,S,mg,ga,dec,mrc); fflush(stdout); cp*=10; } }
  printf("FINAL fnv(q_3..q_N)=%016llx N=%llu q_N=%llu S_N=%llu maxgap=%llu (first at transition n=%llu) decisions=%llu MRchecks=%llu\n",fnv,n,cur,S,mg,ga,dec,mrc);
  return 0; }
