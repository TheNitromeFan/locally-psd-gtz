"""Exact polynomial Grassmann charts for P=D M D with rational M,D^2.
No third-party dependencies. Coordinates vary the nonpivot rows of R;
Y=D R and R[pivot]=I. The projection is Y(Y'Y)^-1Y'.
"""
from fractions import Fraction as F
from itertools import combinations,permutations
J=list(combinations(range(7),3));DIM=12;ZERO=(0,)*DIM

def inverse(B):
 n=len(B);A=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(B)]
 for j in range(n):
  k=next(k for k in range(j,n) if A[k][j]);A[j],A[k]=A[k],A[j]
  v=A[j][j];A[j]=[x/v for x in A[j]]
  for k in range(n):
   if k==j:continue
   v=A[k][j];A[k]=[x-v*y for x,y in zip(A[k],A[j])]
 return [row[n:] for row in A]

def multiply(a,b):
 c={}
 for m,x in a.items():
  for n,y in b.items():
   k=tuple(i+j for i,j in zip(m,n));c[k]=c.get(k,F(0))+x*y
 return {k:x for k,x in c.items() if x}

def const(x):return {ZERO:F(x)} if x else {}
def plus(a,b):
 c=a.copy()
 for k,x in b.items():c[k]=c.get(k,F(0))+x
 return {k:x for k,x in c.items() if x}
def det3(M):
 out={}
 for pi in permutations(range(3)):
  p=const((-1)**sum(pi[i]>pi[j] for i in range(3) for j in range(i+1,3)))
  for i in range(3):p=multiply(p,M[i][pi[i]])
  out=plus(out,p)
 return out

def frame_chart(M,d2,pivot,scales=None):
 M=[[F(x) for x in row] for row in M];d2=list(map(F,d2));pivot=tuple(pivot)
 inv=inverse([[M[i][j] for j in pivot] for i in pivot])
 R=[[sum(M[i][pivot[k]]*inv[k][j] for k in range(3)) for j in range(3)] for i in range(7)]
 assert [[R[i][j] for j in range(3)] for i in pivot]==[[F(i==j) for j in range(3)] for i in range(3)]
 coords=[(i,j) for i in range(7) if i not in pivot for j in range(3)]
 if scales is None:scales=[F(1)]*12
 Y=[[const(R[i][j]) for j in range(3)] for i in range(7)]
 for k,((i,j),scale) in enumerate(zip(coords,scales)):
  m=list(ZERO);m[k]=1;Y[i][j]=plus(Y[i][j],{tuple(m):F(scale)})
 qs=[]
 for I in J:
  p=det3([Y[i] for i in I]);q=multiply(p,p);weight=d2[I[0]]*d2[I[1]]*d2[I[2]]
  qs.append({m:weight*x for m,x in q.items()})
 N0=sum(q.get(ZERO,F(0)) for q in qs)
 active=[];polys=[];grad=[]
 for S in J:
  ar=[sum(q.get(ZERO,F(0)) for I,q in zip(J,qs) if len(set(I)&set(S))==r)/N0 for r in range(4)]
  L1=sum(c*x for c,x in zip([-3,4,11,18],ar));L2=sum(c*x for c,x in zip([3,-11,24,108],ar));L3=sum(c*x for c,x in zip([-1,6,-36,216],ar))
  if L3!=0 or L1<=0 or L2<=0:continue
  active.append(S);p={}
  for I,q in zip(J,qs):
   c=[-1,6,-36,216][len(set(I)&set(S))]
   for m,x in q.items():p[m]=p.get(m,F(0))+c*x
  p={m:x for m,x in p.items() if x};assert p.get(ZERO,0)==0;polys.append(p)
  g=[]
  for k in range(12):
   m=list(ZERO);m[k]=1;g.append(p.get(tuple(m),F(0)))
  grad.append(g)
 return {'R':R,'d2':d2,'pivot':pivot,'coords':coords,'scales':scales,'qs':qs,'N0':N0,'active':active,'polynomials':polys,'gradient':grad,'remainder_bounds':[sum(abs(v) for m,v in p.items() if sum(m)>=2) for p in polys]}
