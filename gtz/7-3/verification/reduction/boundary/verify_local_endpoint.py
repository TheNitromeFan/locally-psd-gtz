"""Exact arithmetic audit of the sharp local GTZ(7,3) endpoint theorem.
Python standard library only. Rebuilds every chart determinant from scratch.
"""
from fractions import Fraction as F
from itertools import combinations,permutations
from pathlib import Path
import json
ROOT=Path(__file__).parent
nvar=12;zero=(0,)*nvar
# Coefficients a+b*r, where r^2=5/3. No numerical square roots.
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def times(a,b):return (a[0]*b[0]+F(5,3)*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def polyadd(a,b):
 c=a.copy()
 for m,x in b.items():
  y=plus(c.get(m,(F(0),F(0))),x)
  if y!=(0,0):c[m]=y
  else:c.pop(m,None)
 return c
def polymul(a,b):
 c={}
 for m,x in a.items():
  for n,y in b.items():
   k=tuple(i+j for i,j in zip(m,n));z=plus(c.get(k,(F(0),F(0))),times(x,y))
   if z!=(0,0):c[k]=z
   else:c.pop(k,None)
 return c
def scaled(a,x):return {m:times(v,x) for m,v in a.items() if times(v,x)!=(0,0)}
def const(a=0,b=0):return {zero:(F(a),F(b))} if a or b else {}
def variable(i,a=1,b=0):
 m=list(zero);m[i]=1;return {tuple(m):(F(a),F(b))}
def determinant(M):
 p={}
 for pi in permutations(range(3)):
  sg=(-1)**sum(pi[i]>pi[j] for i in range(3) for j in range(i+1,3));v=const(sg)
  for i in range(3):v=polymul(v,M[i][pi[i]])
  p=polyadd(p,v)
 return p
Y=[
 [const(1),{},{}],
 [polyadd(const(1),variable(0)),variable(1,0,1),variable(2,0,1)],
 [polyadd(const(1),variable(3)),variable(4,0,1),variable(5,0,1)],
 [{},const(1),{}],
 [polyadd(const(0,1),variable(6,0,1)),polyadd(const(-1),variable(7)),variable(8)],
 [{},{},const(1)],
 [polyadd(const(0,1),variable(9,0,1)),variable(10),polyadd(const(-1),variable(11))]
]
J=list(combinations(range(7),3));q=[]
for I in J:
 p=determinant([Y[i] for i in I]);qq=polymul(p,p)
 assert all(v[1]==0 for v in qq.values()),I
 q.append({m:v[0] for m,v in qq.items()})
active=[tuple(sorted([i,j,k])) for i in range(3) for j in[3,4] for k in[5,6]]+list(combinations(range(3,7),3))
coefs=[-1,6,-36,216];f=[]
for S in active:
 p={}
 for I,qq in zip(J,q):
  c=coefs[len(set(I)&set(S))]
  for m,x in qq.items():p[m]=p.get(m,F(0))+c*x
 p={m:x for m,x in p.items() if x}
 assert p.get(zero,0)==0
 f.append(p)
A=[]
for p in f:
 row=[]
 for i in range(12):
  m=list(zero);m[i]=1;z=p.get(tuple(m),F(0))*F(3,2)
  assert z.denominator==1;row.append(int(z))
 A.append(row)
data=json.loads((ROOT/'local_endpoint_integer.json').read_text())
assert A==data['A']
assert [[i+1 for i in S] for S in active]==data['active_triples']
weights=[3]*12+[5]*4
assert all(sum(w*row[j] for w,row in zip(weights,A))==0 for j in range(12))
for I in J:
    coefficient=sum(w*coefs[len(set(I)&set(S))] for w,S in zip(weights,active))
    expected=196 if I==(0,1,2) else -245 if len(set(I)&{0,1,2})==2 else -588 if len(set(I)&{0,1,2})==1 and (set(I)&{3,4,5,6}) in ({3,4},{5,6}) else 0
    assert coefficient==expected
ids=data['pivot_rows'];B=[[F(v) for v in A[i]] for i in ids]
Aug=[row+[F(i==j) for j in range(12)] for i,row in enumerate(B)]
det=F(1)
for j in range(12):
 k=next(k for k in range(j,12) if Aug[k][j])
 if k!=j:Aug[k],Aug[j]=Aug[j],Aug[k];det=-det
 v=Aug[j][j];det*=v;Aug[j]=[x/v for x in Aug[j]]
 for k in range(12):
  if k==j:continue
  v=Aug[k][j];Aug[k]=[x-v*y for x,y in zip(Aug[k],Aug[j])]
assert det==data['determinant']!=0
C=max(sum(abs(x) for x in row[12:]) for row in Aug)
assert C==F(4,441)
# The largest positive linear term is >= c*rho, rho=||x||_infinity.
c=F(2,3)*F(3,53)/C
assert c==F(441,106)
Ks=[sum(abs(v) for m,v in p.items() if sum(m)>=2) for p in f]
K=max(Ks)
radius=min(F(1,100),c/(2*K))
assert sum(qq.get(zero,0) for qq in q)==F(56,3)
N0=F(56,3)
for S in active:
    spectrum=[F(1,7),F(1,2),F(3,4)] if len(set(S)&{0,1,2})==1 else [F(1,7),F(5,8),F(1)]
    ar=[sum(qq.get(zero,0) for I,qq in zip(J,q) if len(set(I)&set(S))==r)/N0 for r in range(4)]
    assert sum(r*ar[r] for r in range(4))==sum(spectrum)
    assert ar[2]+3*ar[3]==sum(spectrum[i]*spectrum[j] for i in range(3) for j in range(i+1,3))
    assert ar[3]==spectrum[0]*spectrum[1]*spectrum[2]
assert all(qq.get(zero,0)==0 for I,qq in zip(J,q) if I not in active)
# Conservative projection and normalization bounds from ||Delta Y||_F<=4*rho:
# rho<=1/100 implies both sigma_min(Y)>1 and ||Y||<3, so
# ||P-P0||<=8*rho<5/14, N<3^6=729.
assert F(8,100)<F(5,14)
assert c/(2*343*729)==F(1,120204)
# A simple rational radius for a concise theorem.
simple_radius=F(1,200000)
assert simple_radius<=radius
report={'status':'PASS','gradient_rank':12,'active_count':16,'linear_constant':str(c),'remainder_bounds':[str(x) for x in Ks],'remainder_bound_K':str(K),'certified_radius':str(radius),'simple_radius':str(simple_radius),'growth_constant':'1/120204','determinant':str(det),'inverse_infinity_norm':str(C)}
print(json.dumps(report,indent=2))
