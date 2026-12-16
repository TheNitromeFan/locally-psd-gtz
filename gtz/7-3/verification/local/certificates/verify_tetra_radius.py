"""Standard-library exact constants for an explicit empty-endpoint neighborhood.
This proves a local exclusion via the accompanying analytic lemma, not a
global GTZ exclusion. No floating-point operations or third-party imports.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations,product,combinations
import json,time,hashlib
from rational_chart import frame_chart,inverse,J,ZERO
HERE=Path(__file__).resolve().parent

def canonical_centers():
 # Codes 0,+/-1,+/-2 denote 0,+/-1,+/-sqrt(3/5).
 base=((1,1,2),(1,1,2),(1,0,0),(0,1,0));centers=set();order={-1:-2,-2:-1,0:0,2:1,1:2}
 for rp in permutations(range(4)):
  for cp in permutations(range(3)):
   for signs in product((-1,1),repeat=6):
    rr=signs[:4];cc=(1,)+signs[4:];X=tuple(tuple(base[rp[r]][cp[c]]*rr[r]*cc[c] for c in range(3)) for r in range(4))
    if X[0][0]!=1 or any(v<0 for v in X[0]) or any(row[0]<0 for row in X):continue
    if order[X[0][1]]<order[X[0][2]]:continue
    if not(order[X[1][0]]>=order[X[2][0]]>=order[X[3][0]]):continue
    centers.add(X)
 return sorted(centers)

def main():
 start=time.time();data=json.loads((HERE/'empty_four_2221_local.json').read_text());improved=json.loads((HERE/'tetra_radius_candidate.json').read_text());M=[[F(x) for x in row] for row in data['M']];d2=list(map(F,data['diagonal_squares']));c=frame_chart(M,d2,data['pivot']);G=c['gradient']
 assert d2==[F(4)]*6+[F(60)] and data['pivot']==[0,2,4]
 assert all(M[i][j]==M[j][i] for i in range(7) for j in range(7))
 assert all(sum(M[i][k]*d2[k]*M[k][j] for k in range(7))==M[i][j] for i in range(7) for j in range(7))
 assert sum(d2[i]*M[i][i] for i in range(7))==3
 R=c['R'];gram=[[sum(d2[i]*R[i][j]*R[i][k] for i in range(7)) for k in range(3)] for j in range(3)]
 assert gram==[[F(8*(j==k))+F(20,3) for k in range(3)] for j in range(3)]
 assert len(c['active'])==20 and c['N0']==1792
 allcoords=set();weight_sums=[];combined_bounds=[];gradient_equations=0
 for row in improved['positive_coordinate_representations']:
  j=row['coordinate'];sg=row['sign'];assert 0<=j<12 and sg in (-1,1);assert (j,sg) not in allcoords;allcoords.add((j,sg));ids=row['indices'];ww=list(map(F,row['weights']));assert len(ids)==len(ww) and min(ww)>=0
  assert all(sum(w*G[i][k] for i,w in zip(ids,ww))==(sg if k==j else 0) for k in range(12));gradient_equations+=12
  assert sum(ww)==F(row['weight_sum']);weight_sums.append(sum(ww))
  combined={}
  for i,w in zip(ids,ww):
   for mon,v in c['polynomials'][i].items():combined[mon]=combined.get(mon,F(0))+w*v
  assert combined.get(ZERO,F(0))==0
  combined_bounds.append([sum(abs(v) for mon,v in combined.items() if sum(mon)==degree) for degree in range(2,7)])
 assert allcoords==set(product(range(12),(-1,1)))
 kappa=1/max(weight_sums);assert kappa==F(improved['linear_constant'])==F(22400,9)
 coeffs=[[sum(abs(v) for mon,v in p.items() if sum(mon)==degree) for degree in range(2,7)] for p in c['polynomials']]
 assert coeffs==[[F(v) for v in row] for row in improved['coefficient_bounds_by_degree']]
 # Bound the nonnegative polynomial combinations AFTER exact cancellation.
 def slope(r):return min((1-sum(K*r**(degree-1) for degree,K in enumerate(row,2)))/W for row,W in zip(combined_bounds,weight_sums))
 delta=F(1,54);margin=slope(delta);assert margin>25
 half_delta=F(1,128);assert slope(half_delta)>=kappa/2
 Npoly={}
 for qq in c['qs']:
  for mon,v in qq.items():Npoly[mon]=Npoly.get(mon,F(0))+v
 KN=sum(abs(v) for mon,v in Npoly.items() if mon!=ZERO);assert KN==761344
 Nbounds=[sum(abs(v) for mon,v in Npoly.items() if sum(mon)==degree) for degree in range(1,7)]
 assert Nbounds==list(map(F,[14336,58880,144384,225792,211968,105984]))
 assert c['N0']+sum(K*delta**degree for degree,K in enumerate(Nbounds,1))<=2*c['N0']
 # The 20 active spectra are exactly (1/7,1/2,1/2) or (1/7,1/2,5/6).
 spectra={}
 for S in c['active']:
  trace=sum(d2[i]*M[i][i] for i in S)
  e2=sum(d2[i]*d2[j]*(M[i][i]*M[j][j]-M[i][j]*M[j][i]) for i,j in combinations(S,2))
  determinant=c['qs'][J.index(S)].get(ZERO,F(0))/c['N0']
  choices=[(F(1,7),F(1,2),F(1,2)),(F(1,7),F(1,2),F(5,6))]
  hit=[spec for spec in choices if sum(spec)==trace and sum(a*b for a,b in combinations(spec,2))==e2 and spec[0]*spec[1]*spec[2]==determinant];assert len(hit)==1
  key=','.join(map(str,hit[0]));spectra[key]=spectra.get(key,0)+1
 perturb_sq=sum(d2[i] for i,j in c['coords']);assert perturb_sq==216 and perturb_sq<=15**2
 assert F(14,5)**2<8 and delta<=F(1,50)
 # Projection difference <= E/(sigma-E)+E/sigma <=12*rho.
 assert F(15)*(F(2,5)+F(5,14))<12 and 12*delta+F(1,8)<F(5,14)
 epsilon=F(1,256)
 # ||A0^{-1}||_1=1+sqrt(5/3)<23/10, ||E||_1<=2epsilon.
 # Every local row residual is <=2epsilon; no small denominator is hidden.
 assert F(13,10)**2>F(5,3)
 inverse_bound=F(23,10)/(1-2*F(23,10)*epsilon);assert inverse_bound==F(2944,1257)
 assert 2*inverse_bound<F(25,4) and 2*inverse_bound*epsilon==F(23,1257)<delta
 centers=canonical_centers()
 report=dict(status='PASS',endpoint='empty_four_2221',active_polynomials=20,positive_coordinate_representations=24,exact_gradient_equations=gradient_equations,linear_constant=str(kappa),local_chart_radius=str(delta),strict_determinant_slope=25,actual_slope_lower_bound=str(margin),local_growth_constant=str(F(25,343*2*c['N0'])),half_slope_radius=str(half_delta),half_slope_growth_constant=str(kappa/F(1372*c['N0'])),normalization_bound=str(2*c['N0']),normalization_degree_bounds=list(map(str,Nbounds)),combined_remainder_degree_bounds=[[str(v) for v in row] for row in combined_bounds],active_spectrum_counts=spectra,projection_lipschitz_bound=12,maxvolume_chart_box_radius=str(epsilon),maxvolume_inverse_one_norm_bound=str(inverse_bound),maxvolume_local_coordinate_bound=str(2*inverse_bound*epsilon),canonical_chart_centers=len(centers),canonical_center_codes=centers,seconds=time.time()-start,scope='Exact finite constants for the accompanying explicit local exclusion lemma at one empty endpoint, including its symmetry images. No global exclusion or classification claim.')
 (HERE/'tetra_local_verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='canonical_center_codes'}),flush=True)
if __name__=='__main__':main()
