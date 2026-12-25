// direct brute force: all (u,v), u in [U0,U1], 0<=v<d, u≡v mod 2, test C*(u^2-d^2)*(d^2-v^2) is a perfect square (exact 128-bit after residue filter)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
typedef uint64_t u64; typedef unsigned __int128 u128;
static bool issq(u128 n){ long double s=sqrtl((long double)n); u128 r=(u128)s; while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r*r==n; }
int main(int argc,char**argv){ u64 d=strtoull(argv[1],0,10),M=strtoull(argv[2],0,10),C=strtoull(argv[3],0,10),U0=strtoull(argv[4],0,10),U1=strtoull(argv[5],0,10);
 if(U0<d+1)U0=d+1; if(U1>2*M)U1=2*M;
 const u64 m=64ull*63*65*11; std::vector<char> sq(m,0); for(u64 i=0;i<m;i++) sq[(i*i)%m]=1;
 std::vector<u64> r2(d); std::vector<u128> F(d); for(u64 v=0;v<d;v++){ F[v]=(u128)C*(d*d-v*v); r2[v]=(u64)(F[v]%m); }
 u64 cnt=0;
 for(u64 u=U0;u<=U1;u++){ u128 N1=(u128)u*u-(u128)d*d; u64 r1=(u64)(N1%m);
  for(u64 v=(u&1); v<d; v+=2){ if(!sq[(r1*r2[v])%m]) continue;
    // exact: N1*F[v] may exceed 128 bits? N1<4e22, F<1e12 -> 4e34 < 3.4e38 ok
    if(!issq(N1*F[v])) continue; u64 a=(u+v)/2,b=(u-v)/2; if(b<1||a>M) continue; printf("%lu %lu\n",a,b); cnt++; if(v>0){printf("%lu %lu\n",b,a);cnt++;} } }
 fprintf(stderr,"pairs %lu\n",cnt); }
