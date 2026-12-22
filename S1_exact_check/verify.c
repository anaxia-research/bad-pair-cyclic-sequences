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
   Potentials are stored as 16-bit integers (2^(k+1) bytes of memory); the
   program stops with OVERFLOW if a value would leave the 16-bit range.     */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <stdint.h>
static long tau(long n){ return n>1 ? n*(n-1)/2 : 0; }
static long gcd(long a,long b){ while(b){ long t=a%b; a=b; b=t; } return a; }
int main(int argc,char**argv){
  if(argc<2){ fprintf(stderr,"usage: verify k\n"); return 2; }
  int k=atoi(argv[1]);
  /* z_k = min over k/2 <= t <= k+1 of (tau(t)+tau(k+1-t))/t */
  long num=-1,den=1; int tbest=0;
  for(int t=1;t<=k+1;t++){ if(2*t<k) continue; long g=tau(t)+tau(k+1-t);
    if(num<0 || g*den<num*t){ num=g; den=t; tbest=t; } }
  long q=gcd(num,den); long N=num/q, D=den/q;
  long V=1L<<k; int16_t *d=malloc(V*sizeof(int16_t)); if(!d){ printf("k=%d out of memory\n",k); return 1; }
  for(long v=0;v<V;v++) d[v]=0;
  clock_t c0=clock(); int changed=1; long it=0;
  while(changed && it<=V+1){
    changed=0; it++;
    for(long v=0;v<V;v++){
      int b0=(v>>(k-1))&1; int ones=__builtin_popcountl(v&((V>>1)-1));
      int eq=b0? ones : (k-1)-ones;
      for(int x=0;x<2;x++){
        long u=((v<<1)|x)&(V-1); long c=eq+(x==b0); int w=(int)(D*c-N);
        int nv=d[v]+w; if(nv<d[u]){ if(nv<-32000){ printf("k=%d OVERFLOW\n",k); return 1; } d[u]=(int16_t)nv; changed=1; }
      }
    }
  }
  /* certificate re-check */
  long viol=0; int dmin=0;
  for(long v=0;v<V;v++){
    if(d[v]<dmin) dmin=d[v];
    int b0=(v>>(k-1))&1; int ones=__builtin_popcountl(v&((V>>1)-1)); int eq=b0? ones : (k-1)-ones;
    for(int x=0;x<2;x++){ long u=((v<<1)|x)&(V-1); long c=eq+(x==b0); int w=(int)(D*c-N); if((int)d[u]>(int)d[v]+w) viol++; }
  }
  /* attainment: the cyclic word (0^t 1^t)^m with n=2tm >= 2k+1 has exactly z_k*n bad pairs (direct count) */
  long n=2*tbest; while(n<2*k+1) n+=2*tbest; long bad=0; for(long x=0;x<n;x++) for(int j=1;j<=k;j++){ int a=(x%(2*tbest))<tbest, b=(((x+j)%n)%(2*tbest))<tbest; if(a==b) bad++; }
  printf("k=%d z_k=%ld/%ld (t=%d) passes=%ld certificate_violations=%ld min_potential=%d n=%ld bad=%ld z*n=%ld/%ld time=%.1fs  RESULT: %s\n",
     k,N,D,tbest,it,viol,dmin,n,bad,N*n,D,(double)(clock()-c0)/CLOCKS_PER_SEC,(!changed&&viol==0)?"a_k = z_k":"FAIL");
  free(d); return 0;
}
