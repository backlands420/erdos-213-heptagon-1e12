# Referee's exact checker, pure integers. Coordinates: A=(0,0), B=(d,0). For a point with distances (a,b) to A,B:
# 2d*x = a^2-b^2+d^2, (2d*y)^2 = (u^2-d^2)(d^2-v^2) = C*s^2 (char C). Then
# 4d^2 |PQ|^2 = ((a^2-b^2)-(p^2-q^2))^2 + C*(sP - sQ)^2 with signed s.
import sys, json, itertools, collections
from math import isqrt
H=json.load(open(sys.argv[1])); D=H['distance_matrix']; C=2002; d=D[0][1]; M=int(sys.argv[3]); n=len(D)
def s_of(a,b):
    u=a+b; v=abs(a-b); N=(u*u-d*d)*(d*d-v*v)
    assert N>0 and N%C==0; s=isqrt(N//C); assert s*s*C==N, (a,b); return s
S=[None,None]+[s_of(D[0][j],D[1][j]) for j in range(2,n)]
def d2x4(a,b,sa,p,q,sq): return ((a*a-b*b)-(p*p-q*q))**2 + C*(sa-sq)**2
sig=None
for pat in itertools.product((1,-1),repeat=n-3):
    sg=[0,0,1]+list(pat)
    if all(d2x4(D[0][i],D[1][i],sg[i]*S[i],D[0][j],D[1][j],sg[j]*S[j])==4*d*d*D[i][j]**2 for i in range(2,n) for j in range(2,n)):
        assert sig is None; sig=sg
assert sig is not None; print('signs',sig,'(unique, all 10 inner distances reproduced)')
hist=collections.Counter(); hits=[]; six=[]; npts=0; nonchar=0
for line in open(sys.argv[2]):
    a,b=map(int,line.split()); assert 1<=a<=M and 1<=b<=M and abs(a-b)<d<a+b
    s=s_of(a,b)
    for side in (1,-1):
        npts+=1; cnt=2; js=[]
        for j in range(2,n):
            N=d2x4(a,b,side*s,D[0][j],D[1][j],sig[j]*S[j])
            if N%(4*d*d): continue
            q=N//(4*d*d); r=isqrt(q)
            if r*r==q and 1<=r<=M: cnt+=1; js.append((j,r))
        hist[cnt]+=1
        if cnt>=6: six.append((a,b,side,js))
        if cnt==n: hits.append((a,b,side))
print('points',npts,'hist',sorted(hist.items())); print('>=6:'); [print(' ',x) for x in six]; print('full hits',hits)
