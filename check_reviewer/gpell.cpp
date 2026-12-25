// Independent generator (referee). Method: Diophantine parametrisation, no sieve over u.
// For squarefree k = core(C*(d-v)(d+v)), the u with core((u-d)(u+d)) = k are exactly
// u = d + g*c1*x^2, u + d = g*c2*y^2 with g | 2d, c1*c2 = k, x>=1 (take g = gcd(u-d,u+d)).
// Enumerate the variable with the larger coefficient, test the other for being a square.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <map>
#include <algorithm>
#include <omp.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 isq(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
static u64 csq(u64 n){ u64 r=isq(n); return r*r==n? r : r+1; } // ceil sqrt
static void fac(u64 n, std::map<u64,int>& m){ for(u64 p=2;p*p<=n;p+= (p==2?1:2)){ while(n%p==0){m[p]++;n/=p;} } if(n>1) m[n]++; }
int main(int argc,char**argv){
 u64 d=strtoull(argv[1],0,10), M=strtoull(argv[2],0,10), C=strtoull(argv[3],0,10), Ulo=strtoull(argv[4],0,10), Uhi=strtoull(argv[5],0,10); // u in [Ulo,Uhi] inclusive
 if(Ulo<d+1) Ulo=d+1; if(Uhi>2*M) Uhi=2*M;
 std::map<u64,std::vector<u64>> V; std::map<u64,std::vector<u64>> PR;
 for(u64 v=0; v<d; v++){ std::map<u64,int> m; fac(C,m); fac(d-v,m); fac(d+v,m); u64 k=1; std::vector<u64> pr; for(auto&e:m) if(e.second&1){ k*=e.first; pr.push_back(e.first);} V[k].push_back(v); PR[k]=pr; }
 std::vector<u64> G; for(u64 g=1; g<=2*d; g++) if((2*d)%g==0) G.push_back(g);
 std::vector<u64> Ks; for(auto&e:V) Ks.push_back(e.first);
 fprintf(stderr,"distinct k %zu, divisors of 2d %zu\n",Ks.size(),G.size());
 std::vector<std::vector<std::pair<u64,u64>>> out(Ks.size());
 u64 iters=0;
 #pragma omp parallel for schedule(dynamic,16) reduction(+:iters)
 for(size_t ki=0; ki<Ks.size(); ki++){
  u64 k=Ks[ki]; auto& pr=PR[k]; int w=pr.size(); std::vector<u64> us;
  for(int s=0;s<(1<<w);s++){ u64 c1=1; for(int i=0;i<w;i++) if(s>>i&1) c1*=pr[i]; u64 c2=k/c1;
   for(u64 g:G){ u64 h=2*d/g;
    if(c1>=c2){ // u-d = g c1 x^2
      if((u128)g*c1 > Uhi-d) continue;
      u64 gc=g*c1; u64 xmin=csq((Ulo-d+gc-1)/gc); if(xmin<1) xmin=1; u64 xmax=isq((Uhi-d)/gc);
      for(u64 x=xmin;x<=xmax;x++){ iters++; u64 t=h+c1*x*x; if(t%c2) continue; u64 y2=t/c2, y=isq(y2); if(y*y!=y2) continue; us.push_back(d+gc*x*x); }
    } else { // u+d = g c2 y^2
      if((u128)g*c2 > Uhi+d) continue;
      u64 gc=g*c2; u64 ymin=csq((Ulo+d+gc-1)/gc); u64 ymax=isq((Uhi+d)/gc);
      for(u64 y=ymin;y<=ymax;y++){ iters++; u64 t=c2*y*y; if(t<=h) continue; t-=h; if(t%c1) continue; u64 x2=t/c1, x=isq(x2); if(x*x!=x2||x<1) continue; us.push_back(gc*y*y-d); }
    }
   }
  }
  std::sort(us.begin(),us.end()); us.erase(std::unique(us.begin(),us.end()),us.end());
  for(u64 u:us){ if(u<Ulo||u>Uhi) continue; // sanity: verify core((u-d)(u+d))==k exactly: (u^2-d^2)/k must be a square
    u128 N=(u128)(u-d)*(u+d); if(N%k){fprintf(stderr,"BUG\n");exit(1);} u128 q=N/k; u64 r=(u64)sqrtl((long double)q); while((u128)r*r>q) r--; while((u128)(r+1)*(r+1)<=q) r++; if((u128)r*r!=q){fprintf(stderr,"BUG2\n");exit(1);}
    for(u64 v:V[k]){ if((u+v)&1) continue; u64 a=(u+v)/2, b=(u-v)/2; if(b<1||a>M) continue; out[ki].push_back({a,b}); if(v>0) out[ki].push_back({b,a}); } }
 }
 u64 cnt=0; for(auto&o:out) for(auto&p:o){ printf("%lu %lu\n",p.first,p.second); cnt++; }
 fprintf(stderr,"pairs %lu iters %lu\n",cnt,iters);
}
