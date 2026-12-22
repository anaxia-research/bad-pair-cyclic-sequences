/* Exact check of the bad-pair bound for one radius k.
   States: k-bit words b_0..b_{k-1} (b_0 = most significant bit).
   Edge v -> ((v<<1)|x) mod 2^k reads the (k+1)-bit window b_0..b_{k-1}x;
   its cost c = #{1<=j<=k : b_j = b_0} is the number of bad pairs (0,j).
   With z_k = num/den in lowest terms, the edge weight is den*c - num.
   Bellman-Ford from a virtual source (all potentials 0) reaches a fixed point
   iff no closed walk has negative weight, i.e. iff every cyclic sequence of
   length n >= 2k+1 has at least z_k*n bad pairs.  At the fixed point the
   potentials d satisfy d[u] <= d[v] + w(v->u) on every edge (a certificate);
   this is re-checked edge by edge after convergence.
   Potentials lie in [-4095, 0] and are stored in 12 bits (two per three
   bytes); the program stops with OVERFLOW if a value would leave this range.  Complementing every bit maps edges
   to edges of the same weight, so the iteration keeps d[v] = d[~v]; only words
   with b_0 = 0 are stored (3*2^(k-2) bytes of memory, 12 GiB for k = 34).  The final
   re-check runs over all 2^(k+1) edges of the full graph.                  */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <stdint.h>
static long tau(long n){ return n>1 ? n*(n-1)/2 : 0; }
static long gcd(long a,long b){ while(b){ long t=a%b; a=b; b=t; } return a; }
static inline int GET(const uint8_t *P,long i){ const uint8_t *p=P+(i>>1)*3; unsigned x=p[0]|(p[1]<<8)|(p[2]<<16); return -(int)((i&1)? (x>>12) : (x&4095)); }
static inline void PUT(uint8_t *P,long i,int val){ uint8_t *p=P+(i>>1)*3; unsigned x=p[0]|(p[1]<<8)|(p[2]<<16); unsigned e=(unsigned)(-val);
  if(i&1) x=(x&4095)|(e<<12); else x=(x&~4095u)|e; p[0]=x&255; p[1]=(x>>8)&255; p[2]=(x>>16)&255; }
int main(int argc,char**argv){
  if(argc<2){ fprintf(stderr,"usage: verify k\n"); return 2; }
  int k=atoi(argv[1]);
  /* z_k = min over k/2 <= t <= k+1 of (tau(t)+tau(k+1-t))/t */
  long num=-1,den=1; int tbest=0;
  for(int t=1;t<=k+1;t++){ if(2*t<k) continue; long g=tau(t)+tau(k+1-t);
    if(num<0 || g*den<num*t){ num=g; den=t; tbest=t; } }
  long q=gcd(num,den); long N=num/q, D=den/q;
  long V=1L<<k, H=V>>1; uint8_t *P=malloc((size_t)(H/2)*3+8); int16_t *d=0; if(!P){ printf("k=%d out of memory\n",k); return 1; }
  for(long i=0;i<(H/2)*3+8;i++) P[i]=0;
#define CAN(u) ((((u)>>(k-1))&1) ? ((~(u))&(V-1)) : (u))
  clock_t c0=clock(); int changed=1; long it=0;
  while(changed && it<=V+1){
    changed=0; it++;
    for(long v=0;v<H;v++){
      int b0=0; int ones=__builtin_popcountl(v&((V>>1)-1));
      int eq=(k-1)-ones;
      for(int x=0;x<2;x++){
        long u=((v<<1)|x)&(V-1); long cu=CAN(u); long c=eq+(x==b0); int w=(int)(D*c-N);
        int nv=GET(P,v)+w; if(nv<GET(P,cu)){ if(nv<-4095){ printf("k=%d OVERFLOW\n",k); return 1; } PUT(P,cu,nv); changed=1; }
      }
    }
  }
  /* certificate re-check */
  long viol=0; int dmin=0;
  for(long v=0;v<V;v++){
    long cv=CAN(v); int dv=GET(P,cv); if(dv<dmin) dmin=dv;
    int b0=(v>>(k-1))&1; int ones=__builtin_popcountl(v&((V>>1)-1)); int eq=b0? ones : (k-1)-ones;
    for(int x=0;x<2;x++){ long u=((v<<1)|x)&(V-1); long c=eq+(x==b0); int w=(int)(D*c-N); if(GET(P,CAN(u))>dv+w) viol++; }
  }
  /* attainment: the cyclic word (0^t 1^t)^m with n=2tm >= 2k+1 has exactly z_k*n bad pairs (direct count) */
  long n=2*tbest; while(n<2*k+1) n+=2*tbest; long bad=0; for(long x=0;x<n;x++) for(int j=1;j<=k;j++){ int a=(x%(2*tbest))<tbest, b=(((x+j)%n)%(2*tbest))<tbest; if(a==b) bad++; }
  printf("k=%d z_k=%ld/%ld (t=%d) passes=%ld certificate_violations=%ld min_potential=%d n=%ld bad=%ld z*n=%ld/%ld time=%.1fs  RESULT: %s\n",
     k,N,D,tbest,it,viol,dmin,n,bad,N*n,D,(double)(clock()-c0)/CLOCKS_PER_SEC,(!changed&&viol==0)?"a_k = z_k":"FAIL");
  free(P); return 0;
}
