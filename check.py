# exact check of candidate (a,b) pairs: P at distance a from vertex 0, b from vertex 1, both sides of line 01.
import sys,json
from fractions import Fraction as Fr
from math import isqrt
H=json.load(open(sys.argv[1])); D=H['distance_matrix']; M=int(sys.argv[3]); n=len(D); d=D[0][1]
def rsqrt(q):  # exact sqrt of nonneg rational or None
  q=Fr(q); 
  if q<0: return None
  a,b=q.numerator,q.denominator; ra,rb=isqrt(a),isqrt(b)
  return Fr(ra,rb) if ra*ra==a and rb*rb==b else None
X=[Fr(D[0][j]**2-D[1][j]**2+d*d,2*d) for j in range(n)]; Y2=[D[0][j]**2-X[j]**2 for j in range(n)]
# signs: sigma_j relative to vertex 2
sg=[0]*n; ref=2; sg[ref]=1
for j in range(n):
  if j in (0,1) or j==ref: continue
  pr=rsqrt(Y2[ref]*Y2[j]); assert pr is not None
  for s in (1,-1):
    if (X[ref]-X[j])**2+Y2[ref]+Y2[j]-2*s*pr==D[ref][j]**2: sg[j]=s
  assert sg[j]!=0
# verify whole matrix
for i in range(n):
  for j in range(n):
    if i in(0,1) or j in (0,1) or i==j: continue
    pr=rsqrt(Y2[i]*Y2[j]); assert (X[i]-X[j])**2+Y2[i]+Y2[j]-2*sg[i]*sg[j]*pr==D[i][j]**2
ncand=0; hits=0; best=0
for line in open(sys.argv[2]):
  a,b=map(int,line.split()); x=Fr(a*a-b*b+d*d,2*d); y2=a*a-x*x
  if y2<=0: continue
  for side in (1,-1):
    ncand+=1; ok=2
    for j in range(2,n):
      pr=rsqrt(y2*Y2[j])
      if pr is None: continue
      q=(x-X[j])**2+y2+Y2[j]-2*side*sg[j]*pr
      r=rsqrt(q)
      if r is None or r.denominator!=1 or r<1 or r>M: continue
      ok+=1
    if ok>best: best=ok; bests=[]
    if ok==best: bests.append((a,b,side))
    if ok==n: hits+=1; print('HIT',a,b,side)
print('best examples',bests[:10]); print('candidates',ncand,'full hits',hits,'max integral distances',best)
