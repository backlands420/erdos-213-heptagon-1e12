# On-line case, unbounded: P=(x,0). 4d^2|PQ_j|^2 = (2dx - c_j)^2 + C s_j^2, c_j = p^2-q^2+d^2. Integral r: (2dr)^2 - X^2 = C s_j^2, X=2dx-c_j.
# Enumerate all factorisations N=C s_j^2 = (R-X)(R+X); count x (any real P on the line with rational... we require x such that dists integral; x need not be integer a priori) 
import json, itertools, collections
from sympy import divisors
from math import isqrt
D=json.load(open('/tmp/rev213/hepta22270.json'))['distance_matrix']; d=D[0][1]; C=2002; n=7
# char of all 35 triangles
def core(N):
    from sympy import factorint
    k=1
    for p,e in factorint(N).items():
        if e&1: k*=p
    return k
chars=set()
for i,j,k in itertools.combinations(range(n),3):
    a,b,c=D[i][j],D[i][k],D[j][k]; N=(a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c); assert N>0; chars.add(core(N))
print('triangle characteristics',chars)
cnt=collections.Counter()
for j in range(2,n):
    p,q=D[0][j],D[1][j]; cj=p*p-q*q+d*d; u=p+q; v=abs(p-q); N=(u*u-d*d)*(d*d-v*v); s2=N//C; assert s2*C==N
    xs=set()
    for e in divisors(N):
        f=N//e
        if e>f or (e+f)%2: continue
        R=(e+f)//2; X=(f-e)//2
        if R%(2*d): continue
        for Xs in (X,-X):
            if (Xs+cj)%(2*d)==0: xs.add((Xs+cj)//(2*d))
            # also rational x: P on line with integral distances to A,B requires x integer (|x|, |x-d| integers) 
    print('vertex',j,'integer x with integral distance:',len(xs))
    xs-={0,d}; print("  excluding anchors:",len(xs))
    for x in xs: cnt[x]+=1
print('max # integral distances among vertices 2..6 on the line (plus 2 for A,B):', max(cnt.values())+2 if cnt else 2, [x for x in cnt if cnt[x]==max(cnt.values())])
