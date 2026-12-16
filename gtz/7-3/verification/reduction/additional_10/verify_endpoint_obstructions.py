#!/usr/bin/env python3
"""Exact sharp frames in the weak relaxations of branches 0, 1, 32803.

Standard library only; no external input files. Arithmetic is in Q(sqrt(r)).
Checks projection identities, all35 shifted block tests, baseline scalar
constraints, all448 exclusion-enabled pivot quartics, new spectral facets,
and the new variance constraints. Also checks lambda_max >= 3/7 for each
triple by Sylvester's positive-definiteness criterion. These feasible
points in the closed relaxations are
not strict GTZ counterexamples.
"""
from fractions import Fraction as F
from itertools import combinations,permutations

RAD=15
def q(a=0,b=0):return (F(a),F(b))
def add(*xs):return (sum(x[0] for x in xs),sum(x[1] for x in xs))
def neg(x):return (-x[0],-x[1])
def sub(x,y):return add(x,neg(y))
def mul(x,y):return (x[0]*y[0]+RAD*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def scale(a,x):return mul(q(a),x)
def sgn(x):
 a,b=x
 if b==0:return (a>0)-(a<0)
 if a==0:return (b>0)-(b<0)
 if a>0 and b>0:return 1
 if a<0 and b<0:return -1
 v=a*a-RAD*b*b
 return ((v>0)-(v<0))*(1 if a>0 else -1)
def det(A):
 n=len(A);v=q()
 for pi in permutations(range(n)):
  x=q((-1)**sum(pi[i]>pi[j] for i in range(n) for j in range(i+1,n)))
  for i in range(n):x=mul(x,A[i][pi[i]])
  v=add(v,x)
 return v
def submatrix(A,I):return [[A[i][j] for j in I] for i in I]
def rational(x):
 assert x[1]==0
 return x[0]
def shifted(P,I):
 return [[sub(P[i][j],q(F(1,7) if i==j else 0)) for j in I] for i in I]
def psd(A):
 return all(sgn(det(submatrix(A,I)))>=0 for k in range(1,len(A)+1) for I in combinations(range(len(A)),k))

def construction(branch):
 global RAD
 if branch==0:
  RAD=15;P=[]
  for i in range(7):
   row=[]
   for j in range(7):
    if i==6 and j==6:v=q(F(5,7))
    elif i==6 or j==6:v=q(0,F(-1,21))
    elif i//2==j//2:v=q(F(8,21))
    else:v=q(F(-5,42))
    row.append(v)
   P.append(row)
  return P,set()
 if branch==1:
  RAD=15;P=[]
  for i in range(7):
   row=[]
   for j in range(7):
    if i<3 and j<3:v=q(F(3,14))
    elif i<3 or j<3:v=q(0,F(1,28))
    elif i==j:v=q(F(33,56))
    elif (i-3)//2==(j-3)//2:v=q(F(-23,56))
    else:v=q(F(5,56))
    row.append(v)
   P.append(row)
  return P,{(0,1,2)}
 if branch==32803:
  RAD=2;P=[]
  for i in range(7):
   row=[]
   for j in range(7):
    if i<4 and j<4:v=q(F(3,14))
    elif i<4 or j<4:v=q(0,F(-1,14))
    else:v=q((1 if i==j else 0)-F(2,7))
    row.append(v)
   P.append(row)
  return P,set(combinations(range(4),3))
 raise ValueError(branch)

def verify(branch):
 P,marked=construction(branch);J=list(combinations(range(7),3))
 assert all(add(*(mul(P[i][k],P[k][j]) for k in range(7)))==P[i][j] for i in range(7) for j in range(7))
 d=[rational(P[i][i]) for i in range(7)]
 assert sum(d)==3
 assert all(F(1,7)<=v<=F(5,7) for v in d)
 assert min(d)<=F(8,21)
 bij={T:rational(det(submatrix(P,T))) for T in combinations(range(7),2)}
 assert all(35*sum(d[i] for i in T)-98*b>=8 for T,b in bij.items())
 qq={T:rational(det(submatrix(P,T))) for T in J}
 assert min(qq.values())>=0 and sum(qq.values())==1
 good=0;observed=set();shifted_zero=0;new_facets=0
 for S in J:
  A=shifted(P,S);L3=343*rational(det(A))
  # lambda_max(P[S]) >= 3/7 iff (3/7)I-P[S] is not positive
  # definite. Sylvester's criterion uses all leading principal minors.
  upper=[[sub(q(F(3,7) if i==j else 0),P[S[i]][S[j]])
          for j in range(3)] for i in range(3)]
  assert any(sgn(det(submatrix(upper,tuple(range(k)))))<=0
             for k in range(1,4))
  L2=49*sum(rational(det(submatrix(A,T))) for T in combinations(range(3),2))
  tr=sum(d[i] for i in S)
  assert F(9,14)<=tr<=F(15,7)
  if L3>0:
   observed.add(S);assert L2<0 and tr<=F(9,7)
  if psd(A):good+=1;assert L3==0
  if L3==0:shifted_zero+=1;assert psd(A)
  if S not in marked:assert L3<=0
  else:
   assert qq[S]==0
   for T in combinations(S,2):
    a=sum(d[i] for i in T);b=bij[T]
    assert 7*a-49*b-1>=0 and a<=F(8,7)
   for T in J:
    if set(S).isdisjoint(T):assert sum(d[i] for i in T)>=1
  ar=[sum(v for T,v in qq.items() if len(set(T)&set(S))==r) for r in range(4)]
  C=set(range(7))-set(S);comp=list(combinations(sorted(C),3))
  hasmarked=any(T in marked for T in comp)
  hasunmarked=any(T not in marked for T in comp)
  if hasmarked:
   assert sum(a*b for a,b in zip((-37,6,0,0),ar))>=0;new_facets+=1
  if S not in marked and hasunmarked:
   assert sum(a*b for a,b in zip((-129,144,-24,4),ar))>=0;new_facets+=1
  if S not in marked and hasunmarked and hasmarked:
   assert sum(a*b for a,b in zip((-216,36,-6,1),ar))>=0;new_facets+=1
 assert observed==marked
 assert good=={0:20,1:16,32803:13}[branch]
 assert good==shifted_zero
 Hvals=[]
 for i in range(7):
  neighbors=[j for j in range(7) if j!=i];D=d[i]
  for mask in range(64):
   E=[j for r,j in enumerate(neighbors) if mask>>r&1];m=len(E)
   FF=sum(d[j] for j in E);B=sum(bij[tuple(sorted((i,j)))] for j in E)
   H=(m+15)*D-7*(m+3)*D*D-14*D*FF+7*(7*D+1)*B
   assert H>=0;Hvals.append(H)
 SS=sum(v*v for v in d);W=7*SS-9
 assert 1113*SS-1438>=0
 assert 28*W*W+135*W-6>=0
 # Repeated projection rows imply at most five distinct row directions,
 # so the seven rank-one row outer products have span at most five.
 distinct=len({tuple(row) for row in P})
 assert distinct<=5
 print('PASS endpoint branch',branch,'good triples',good,'marked',len(marked),
       'distinct directions <=',distinct,'pivot quartics',len(Hvals),
       'zero pivot quartics',sum(v==0 for v in Hvals),
       'new spectral facets',new_facets,'variance',SS-F(9,7))

if __name__=='__main__':
 for branch in (0,1,32803):verify(branch)
