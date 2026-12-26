// Erdos 980: least k-th power nonresidue n_k(p), p = 1 mod k, k=2..12, primes p < X (X<=2^30).
// usage: s980 X   -> for decades 10^3..10^e (<=X): count,sum,max,first p of max, distribution for each k
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef uint64_t u64; typedef uint32_t u32;
#define KMIN 2
#define KMAX 12
#define ND 10   // decades 10^1..10^9 -> index 0..8 (p<10^(d+1)? see below)
#define DMAX 256
typedef struct { u64 cnt,sum; u32 mx; u64 mxp; u64 dist[DMAX]; } Acc;
typedef unsigned __int128 u128;
static u64 ninv64(u64 p){ u64 x=p; for(int i=0;i<6;i++) x*=2-p*x; return -x; }
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10); u64 LO=argc>2?strtoull(argv[2],0,10):0;
  int e=0; { u64 t=1; while(t*10<=X){t*=10;e++;} } // X = 10^e
  u64 thr[16]; thr[0]=1; for(int i=1;i<=e;i++) thr[i]=thr[i-1]*10; // bin d: thr[d] <= p < thr[d+1]
  u64 small=1; while(small*small<=X) small++;
  char*sv=calloc(small+1,1); u32*sp=malloc(4*(small+10)); int nsp=0;
  for(u64 i=2;i<=small;i++) if(!sv[i]){sp[nsp++]=i; for(u64 j=i*i;j<=small;j+=i) sv[j]=1;}
  int nt=omp_get_max_threads();
  Acc (*A)[16][KMAX+1]=calloc(nt,sizeof(*A));
  const u64 SEG=1<<24; u64 nseg=(X+SEG-1)/SEG;
  #pragma omp parallel
  {
    int t=omp_get_thread_num(); unsigned char*s=malloc(SEG);
    #pragma omp for schedule(dynamic,1)
    for(u64 g=LO/SEG;g<nseg;g++){
      u64 lo=g*SEG, hi=lo+SEG; if(hi>X)hi=X;
      memset(s,1,hi-lo); if(lo==0){s[0]=0; if(hi>1)s[1]=0;}
      for(int i=0;i<nsp;i++){ u64 p=sp[i]; if(p*p>=hi)break; u64 m=(lo+p-1)/p*p; if(m<p*p)m=p*p; for(;m<hi;m+=p)s[m-lo]=0; }
      int d=0;
      for(u64 p=lo;p<hi;p++){ if(!s[p-lo]||p<3||p<LO) continue;
        while(d<e && p>=thr[d+1]) d++;
        u64 P=p, ni=ninv64(P); u64 one=(u64)(((u128)1<<64)%P);
        for(int k=KMIN;k<=KMAX;k++){ if((P-1)%k) continue; u64 ex=(P-1)/k; u32 val=0;
          for(int qi=0;;qi++){ u32 q=sp[qi]; // primes in order (q<=small>=...); extend if needed
            if(qi>=nsp||q>=P){ val=0; break; }
            u64 qm=(u64)(((u128)q<<64)%P); u64 r=one, b=qm; u64 x=ex;
            while(x){ if(x&1){ u128 tt=(u128)r*b; u64 m=(u64)tt*ni; u128 uu=(tt+(u128)m*P)>>64; u64 u=(u64)uu; r=u>=P?u-P:u; }
                      x>>=1; if(x){ u128 tt=(u128)b*b; u64 m=(u64)tt*ni; u128 uu=(tt+(u128)m*P)>>64; u64 u=(u64)uu; b=u>=P?u-P:u; } }
            if(r!=one){ val=q; break; } }
          if(val==0){ fprintf(stderr,"no nonresidue found p=%llu k=%d\n",(unsigned long long)P,k); exit(2); }
          Acc*a=&A[t][d][k]; a->cnt++; a->sum+=val; if(val>a->mx||(val==a->mx&&P<a->mxp)){a->mx=val;a->mxp=P;} if(val<DMAX) a->dist[val]++; else {fprintf(stderr,"big %u\n",val);exit(3);} }
      }
    }
    free(s);
  }
  if(argc>2){ for(int k=KMIN;k<=KMAX;k++){ u64 cnt=0,sum=0; u32 mx=0; u64 mxp=0; u64 dist[DMAX]={0};
      for(int d=0;d<=e;d++) for(int t=0;t<nt;t++){ Acc*a=&A[t][d][k]; cnt+=a->cnt; sum+=a->sum; for(int v=0;v<DMAX;v++)dist[v]+=a->dist[v]; if(a->cnt&&(a->mx>mx||(a->mx==mx&&a->mxp<mxp))){mx=a->mx;mxp=a->mxp;} }
      printf("window p in [%llu,%llu) k=%d count=%llu sum=%llu max=%u firstp=%llu dist:",(unsigned long long)LO,(unsigned long long)X,k,(unsigned long long)cnt,(unsigned long long)sum,mx,(unsigned long long)mxp);
      for(int v=0;v<DMAX;v++) if(dist[v]) printf(" %d:%llu",v,(unsigned long long)dist[v]); printf("\n"); } return 0; }
  // combine; report cumulative for X=10^3..10^e (p<10^j  means bins d< j)
  for(int j=3;j<=e;j++){
    for(int k=KMIN;k<=KMAX;k++){
      u64 cnt=0,sum=0; u32 mx=0; u64 mxp=0; u64 dist[DMAX]={0};
      for(int d=0;d<j;d++) for(int t=0;t<nt;t++){ Acc*a=&A[t][d][k]; cnt+=a->cnt; sum+=a->sum; for(int v=0;v<DMAX;v++)dist[v]+=a->dist[v];
        if(a->mx>mx||(a->mx==mx&&a->cnt&&a->mxp<mxp)){mx=a->mx;mxp=a->mxp;} }
      printf("X=10^%d k=%d count=%llu sum=%llu max=%u firstp=%llu dist:",j,k,(unsigned long long)cnt,(unsigned long long)sum,mx,(unsigned long long)mxp);
      for(int v=0;v<DMAX;v++) if(dist[v]) printf(" %d:%llu",v,(unsigned long long)dist[v]);
      printf("\n"); }
  }
  return 0;}
