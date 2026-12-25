// Erdős #472 (Ulam): q1=3,q2=5, q_{n+1} = least prime of the form q_n + q_i - 1, 1<=i<=n.
// Exact walk with a deterministic segmented Eratosthenes sieve (fixed windows, sieved ahead by worker threads).
// Output: checkpoints at powers of 10 (N, q_N, S_N = max source index, max gap, decisions), SHA-256 of q_1..q_{1e7} (LE uint32)
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
typedef uint64_t u64; typedef uint32_t u32;
#define SEGN (1ULL<<25)          // numbers per window (odd-only bytes: SEGN/2)
#define RING 16
static u32 *bp; static long nbp; static u64 QMAX;
static uint8_t *ring[RING]; static atomic_long ready[RING]; static atomic_long nextw; static atomic_long consumed;
static void sieve_window(long k, uint8_t *b){ u64 L=(u64)k*SEGN, R=L+SEGN; memset(b,1,SEGN/2); // b[j] <-> L+2j+1
  if(k==0) b[0]=0; // 1 not prime
  for(long i=1;i<nbp;i++){ u64 p=bp[i]; if(p*p>=R) break; u64 s=p*p; if(s<L){ s=(L+p-1)/p*p; if(!(s&1)) s+=p; } for(u64 m=s;m<R;m+=2*p) b[(m-L)>>1]=0; } }
static void* worker(void*u){ (void)u; for(;;){ long k=atomic_fetch_add(&nextw,1); if((u64)k*SEGN>QMAX+SEGN) return 0; 
    while(k-atomic_load(&consumed)>=RING-1) { struct timespec ts={0,200000}; nanosleep(&ts,0);} // wait for slot
    sieve_window(k,ring[k%RING]); atomic_store(&ready[k%RING],k+1); } }
static inline int isprime_odd(u64 v, long *curk){ long k=v/SEGN; while(atomic_load(&ready[k%RING])!=k+1){ struct timespec ts={0,100000}; nanosleep(&ts,0);} return ring[k%RING][(v-(u64)k*SEGN)>>1]; }
// --- sha256 (compact) ---
typedef struct{uint32_t s[8]; uint8_t buf[64]; u64 len; int bl;} SHA; static const uint32_t K[64]={0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
#define ROR(x,n) (((x)>>(n))|((x)<<(32-(n))))
static void sha_blk(SHA*c,const uint8_t*p){uint32_t w[64],a,b,cc,d,e,f,g,h;for(int i=0;i<16;i++)w[i]=(p[4*i]<<24)|(p[4*i+1]<<16)|(p[4*i+2]<<8)|p[4*i+3];for(int i=16;i<64;i++){uint32_t s0=ROR(w[i-15],7)^ROR(w[i-15],18)^(w[i-15]>>3),s1=ROR(w[i-2],17)^ROR(w[i-2],19)^(w[i-2]>>10);w[i]=w[i-16]+s0+w[i-7]+s1;}
a=c->s[0];b=c->s[1];cc=c->s[2];d=c->s[3];e=c->s[4];f=c->s[5];g=c->s[6];h=c->s[7];for(int i=0;i<64;i++){uint32_t S1=ROR(e,6)^ROR(e,11)^ROR(e,25),ch=(e&f)^(~e&g),t1=h+S1+ch+K[i]+w[i],S0=ROR(a,2)^ROR(a,13)^ROR(a,22),mj=(a&b)^(a&cc)^(b&cc),t2=S0+mj;h=g;g=f;f=e;e=d+t1;d=cc;cc=b;b=a;a=t1+t2;}
c->s[0]+=a;c->s[1]+=b;c->s[2]+=cc;c->s[3]+=d;c->s[4]+=e;c->s[5]+=f;c->s[6]+=g;c->s[7]+=h;}
static void sha_init(SHA*c){uint32_t i0[8]={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};memcpy(c->s,i0,32);c->len=0;c->bl=0;}
static void sha_upd(SHA*c,const uint8_t*p,size_t n){for(size_t i=0;i<n;i++){c->buf[c->bl++]=p[i];if(c->bl==64){sha_blk(c,c->buf);c->bl=0;}}c->len+=n;}
static void sha_fin(SHA*c,char*out){u64 bits=c->len*8;uint8_t z=0x80;sha_upd(c,&z,1);z=0;while(c->bl!=56)sha_upd(c,&z,1);uint8_t L[8];for(int i=0;i<8;i++)L[i]=bits>>(56-8*i);sha_upd(c,L,8);for(int i=0;i<8;i++)sprintf(out+8*i,"%08x",c->s[i]);}
int main(int argc,char**argv){ u64 N=strtoull(argv[1],0,10); QMAX=strtoull(argv[2],0,10); int TH=atoi(argv[3]); u64 SHAN=10000000;
  u64 P=(u64)sqrtl((long double)(QMAX+SEGN*2))+10; char*c=calloc(P+1,1); bp=malloc(4*(P/2+100)); for(u64 i=2;i<=P;i++) if(!c[i]){bp[nbp++]=i; for(u64 j=i*i;j<=P;j+=i)c[j]=1;}
  for(int i=0;i<RING;i++){ ring[i]=malloc(SEGN/2); atomic_store(&ready[i],-1);} atomic_store(&nextw,0); atomic_store(&consumed,0);
  pthread_t th[16]; for(int t=0;t<TH;t++) pthread_create(&th[t],0,worker,0);
  u64 HEAD=1000000; u64 *q=malloc(8*HEAD); q[0]=3;q[1]=5; u64 n=2; // n = number of terms
  u64 cur=5, S=0, maxgap=2, dec=0, gapat=0; u64 next_cp=10; SHA sh; sha_init(&sh); uint32_t v; v=3; sha_upd(&sh,(uint8_t*)&v,4); v=5; sha_upd(&sh,(uint8_t*)&v,4);
  long curk=0; u64 fnv=1469598103934665603ULL; u64 maxsrcidx_used=0;
  while(n<N){ // find s(n): least i with cur + q_i - 1 prime
    u64 i; for(i=0;;i++){ if(i>=n || i>=HEAD){ fprintf(stderr,"source index overflow or termination at n=%llu\n",(unsigned long long)n); return 2; }
      u64 cand=cur+q[i]-1; dec++; if(cand>QMAX){fprintf(stderr,"QMAX too small\n");return 3;}
      if(isprime_odd(cand,&curk)) break; }
    u64 nxt=cur+q[i]-1; if(i+1>S) S=i+1; if(q[i]-1>maxgap){maxgap=q[i]-1; gapat=n;}
    if(n<HEAD) q[n]=nxt; n++; cur=nxt; fnv=(fnv^cur)*1099511628211ULL;
    // release windows fully behind cur
    { long kk=(long)(cur/SEGN); if(kk-1>atomic_load(&consumed)) atomic_store(&consumed,kk-1); }
    if(n<=SHAN){ v=(uint32_t)cur; sha_upd(&sh,(uint8_t*)&v,4); if(n==SHAN){ char hx[65]; sha_fin(&sh,hx); printf("SHA256(q_1..q_%llu, LE uint32) = %s\n",(unsigned long long)SHAN,hx); fflush(stdout);} }
    if(n==next_cp){ printf("fnv(q_3..q_N)=%016llx ",(unsigned long long)fnv); printf("N=%llu q_N=%llu S_N=%llu maxgap=%llu (first at transition n=%llu) decisions=%llu\n",(unsigned long long)n,(unsigned long long)cur,(unsigned long long)S,(unsigned long long)maxgap,(unsigned long long)gapat,(unsigned long long)dec); fflush(stdout); next_cp*=10; }
    if(n%1000000000ULL==0 && n>=10000000000ULL){ printf("MILESTONE N=%llu q_N=%llu\n",(unsigned long long)n,(unsigned long long)cur); fflush(stdout); }
  }
  printf("FINAL fnv(q_3..q_N)=%016llx N=%llu q_N=%llu S_N=%llu maxgap=%llu (first at transition n=%llu) decisions=%llu\n",(unsigned long long)fnv,(unsigned long long)n,(unsigned long long)cur,(unsigned long long)S,(unsigned long long)maxgap,(unsigned long long)gapat,(unsigned long long)dec);
  fflush(stdout); _exit(0); }
