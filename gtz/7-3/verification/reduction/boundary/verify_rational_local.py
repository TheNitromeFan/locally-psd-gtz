"""Verify explicit sharp local minima of GTZ(7,3), with rational charts.
Standard library only. Run with a certificate JSON path.
"""
from rational_chart import *
from math import isqrt
from pathlib import Path
import json,sys

def rank_pivots(rows):
 basis=[];piv=[];ids=[]
 for i,row in enumerate(rows):
  v=list(map(F,row))
  for k,b in zip(piv,basis):
   a=v[k];v=[x-a*y for x,y in zip(v,b)]
  nz=next((j for j,x in enumerate(v) if x),None)
  if nz is None:continue
  a=v[nz];v=[x/a for x in v]
  basis.append(v);piv.append(nz);ids.append(i)
 return ids

def positive_definite(M):
 A=[row.copy() for row in M]
 for i in range(len(A)):
  if A[i][i]<=0:return False
  for j in range(i+1,len(A)):
   for k in range(i+1,len(A)):A[j][k]-=A[j][i]*A[i][k]/A[i][i]
 return True

def verify(path):
 data=json.loads(Path(path).read_text());M=[[F(x) for x in row] for row in data['M']];d2=list(map(F,data['diagonal_squares']));pivot=data['pivot']
 assert all(x>0 for x in d2)
 assert all(M[i][j]==M[j][i] for i in range(7) for j in range(7))
 assert all(sum(M[i][k]*d2[k]*M[k][j] for k in range(7))==M[i][j] for i in range(7) for j in range(7))
 assert sum(d2[i]*M[i][i] for i in range(7))==3
 c=frame_chart(M,d2,pivot,data.get('coordinate_scales'))
 assert c['active']==[tuple(x) for x in data['active']]
 G=c['gradient'];w=list(map(F,data['weights']));assert len(w)==len(G) and min(w)>0
 assert all(sum(wi*row[j] for wi,row in zip(w,G))==0 for j in range(12))
 ids=rank_pivots(G);assert len(ids)==12
 B=[G[i] for i in ids];Bi=inverse(B);C=max(sum(abs(x) for x in row) for row in Bi)
 kappa=min(w)/((sum(w)-min(w))*C)
 K=max(c['remainder_bounds']);assert K>0
 # Reconstruct and verify endpoint spectral tests.
 q0=[q.get(ZERO,F(0)) for q in c['qs']];N0=c['N0'];gaps=[];marked=[]
 for S in J:
  ar=[sum(q for I,q in zip(J,q0) if len(set(I)&set(S))==r)/N0 for r in range(4)]
  L1=sum(a*x for a,x in zip([-3,4,11,18],ar));L2=sum(a*x for a,x in zip([3,-11,24,108],ar));L3=sum(a*x for a,x in zip([-1,6,-36,216],ar))
  assert not(L1>0 and L2>0 and L3>0)
  if L3>0:marked.append(S)
  if S in c['active']:
   assert L1>0 and L2>0 and L3==0
   gaps.append(F(7,6)*L2/49)
 gap=min(gaps);assert gap>0
 R=c['R'];Rgram=[[sum(d2[i]*R[i][j]*R[i][k] for i in range(7)) for k in range(3)] for j in range(3)]
 assert positive_definite([[Rgram[i][j]-F(i==j) for j in range(3)] for i in range(3)])
 # For rho=||x||_infinity, ||DeltaY||_F <= D*rho.
 perturb_sq=sum(d2[i]*F(scale)**2 for (i,j),scale in zip(c['coords'],c['scales']))
 D=isqrt(perturb_sq.numerator//perturb_sq.denominator)
 if D*D<perturb_sq:D+=1
 assert D*D>=perturb_sq
 # N(x) <= N0 + KN*rho for rho<=1.
 Npoly={}
 for qq in c['qs']:
  for m,v in qq.items():Npoly[m]=Npoly.get(m,F(0))+v
 KN=sum(abs(v) for m,v in Npoly.items() if m!=ZERO)
 radius=min(F(1),kappa/(2*K),F(1,2*D),gap/(6*D),N0/KN)
 growth=kappa/(1372*N0)
 return {'status':'PASS','file':str(path),'active_count':len(G),'rank':12,'marked':marked,'R0':[[str(x) for x in row] for row in R],'N0':str(N0),'gradient_inverse_infinity':str(C),'linear_constant':str(kappa),'remainder_K':str(K),'projection_perturbation_factor':3*D,'minimum_second_eigenvalue_gap_bound':str(gap),'normalization_remainder':str(KN),'radius':str(radius),'growth_constant':str(growth),'pivot_gradient_rows':ids}
if __name__=='__main__':print(json.dumps(verify(sys.argv[1]),indent=2))
