"""Exact local bounds for the three five-direction empty-family endpoints.

The proof is the same positive-polynomial-combination argument as in
tetra_explicit_neighborhood.tex. All numerical discovery weights are
rechecked over Q; no numerical eigenvalue calculation is used here.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json,time
from rational_chart import frame_chart,J,ZERO
HERE=Path(__file__).resolve().parent
NAMES=('empty_five_22111_same_pair','empty_five_21211_separate_pairs','empty_five_21112_pair_singleton')

def pd(M):
    A=[[F(x) for x in row] for row in M]
    for k in range(len(A)):
        if A[k][k]<=0:return False
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):A[i][j]-=A[i][k]*A[k][j]/A[k][k]
    return True

def sqrt_upper(v):
    k=isqrt(v.numerator//v.denominator)
    return k if k*k>=v else k+1

def sigma_floor(gram,scale=64):
    lo=0;hi=(sqrt_upper(sum(gram[i][i] for i in range(3)))+1)*scale
    while hi-lo>1:
        mid=(lo+hi)//2;s=F(mid,scale)
        if pd([[gram[i][j]-s*s*(i==j) for j in range(3)] for i in range(3)]):lo=mid
        else:hi=mid
    assert lo>0
    return F(lo,scale)

def gap_floor(S,P,scale=65536):
    # Smaller root x of x(S-x)=P. On [0,S/2], t(S-t) is increasing.
    assert S>0 and P>0 and S*S>=4*P
    lo=0;hi=int(S*scale/2)+1
    while hi-lo>1:
        mid=(lo+hi)//2;t=F(mid,scale)
        if t<=S/2 and t*(S-t)<=P:lo=mid
        else:hi=mid
    assert lo>0
    return F(lo,scale)

def verify(name,expected_marked=()):
    started=time.time();data=json.loads((HERE/(name+'_local.json')).read_text());candidate=json.loads((HERE/(name+'_radius_candidate.json')).read_text())
    M=[[F(x) for x in row] for row in data['M']];d2=list(map(F,data['diagonal_squares']));c=frame_chart(M,d2,data['pivot'],data.get('coordinate_scales'))
    assert all(x>0 for x in d2)
    assert all(M[i][j]==M[j][i] for i in range(7) for j in range(7))
    assert all(sum(M[i][k]*d2[k]*M[k][j] for k in range(7))==M[i][j] for i in range(7) for j in range(7))
    assert sum(d2[i]*M[i][i] for i in range(7))==3
    assert c['active']==[tuple(S) for S in data['active']]
    G=c['gradient'];seen=set();W=[];bounds=[]
    for r in candidate['positive_coordinate_representations']:
        j=r['coordinate'];sg=r['sign'];assert (j,sg) not in seen;seen.add((j,sg));ids=r['indices'];weights=list(map(F,r['weights']));assert min(weights)>=0 and sum(weights)>0
        assert all(sum(w*G[i][k] for i,w in zip(ids,weights))==(sg if k==j else 0) for k in range(12))
        assert sum(weights)==F(r['weight_sum']);W.append(sum(weights));p={}
        for i,w in zip(ids,weights):
            for mon,co in c['polynomials'][i].items():p[mon]=p.get(mon,F(0))+w*co
        assert p.get(ZERO,F(0))==0;bounds.append([sum(abs(co) for mon,co in p.items() if sum(mon)==d) for d in range(2,7)])
    assert seen==set(product(range(12),(-1,1)))
    q0=[p.get(ZERO,F(0)) for p in c['qs']];N0=c['N0'];gaps=[];marked=[]
    for S in J:
        ar=[sum(q for I,q in zip(J,q0) if len(set(I)&set(S))==r)/N0 for r in range(4)]
        L1=sum(a*x for a,x in zip([-3,4,11,18],ar));L2=sum(a*x for a,x in zip([3,-11,24,108],ar));L3=sum(a*x for a,x in zip([-1,6,-36,216],ar))
        assert not(L1>0 and L2>0 and L3>0)
        if L3>0:marked.append(S)
        if S in c['active']:
            assert L1>0 and L2>0 and L3==0;gaps.append(gap_floor(L1/7,L2/49))
    assert marked==list(expected_marked)
    gap=min(gaps);R=c['R'];gram=[[sum(d2[i]*R[i][j]*R[i][k] for i in range(7)) for k in range(3)] for j in range(3)]
    sigma=sigma_floor(gram);assert pd([[gram[i][j]-sigma*sigma*(i==j) for j in range(3)] for i in range(3)])
    perturb_sq=sum(d2[i]*F(scale)**2 for (i,j),scale in zip(c['coords'],c['scales']));D=sqrt_upper(perturb_sq);assert D*D>=perturb_sq
    Npoly={}
    for p in c['qs']:
        for mon,co in p.items():Npoly[mon]=Npoly.get(mon,F(0))+co
    NB=[sum(abs(v) for mon,v in Npoly.items() if sum(mon)==d) for d in range(1,7)]
    def slope(r):return min((1-sum(K*r**(d-1) for d,K in enumerate(row,2)))/w for row,w in zip(bounds,W))
    choices=[]
    for b in range(1,26):
        radius=F(1,2**b)
        if D*radius>=sigma:continue
        projection=D*radius*(1/(sigma-D*radius)+1/sigma)
        nbound=N0+sum(K*radius**d for d,K in enumerate(NB,1))
        if slope(radius)>0 and projection<gap and nbound<=2*N0:choices.append((radius,projection,nbound))
    assert choices;radius,projection,nbound=max(choices);margin=slope(radius)
    report=dict(status='PASS',endpoint=name,active_count=len(G),exact_gradient_equations=288,linear_constant=str(1/max(W)),combined_degree_bounds=[[str(v) for v in row] for row in bounds],weight_sums=list(map(str,W)),N0=str(N0),normalization_degree_bounds=list(map(str,NB)),normalization_bound=str(2*N0),actual_normalization_bound=str(nbound),sigma_lower_bound=str(sigma),perturbation_D=D,projection_difference_bound=str(projection),minimum_center_shifted_gap=str(gap),remaining_shifted_gap=str(gap-projection),local_chart_radius=str(radius),determinant_slope_lower_bound=str(margin),growth_constant=str(margin/(343*2*N0)),R0=[[str(v) for v in row] for row in R],pivot=data['pivot'],diagonal_squares=list(map(str,d2)),seconds=time.time()-started,scope='Exact constants for an explicit local exclusion at this endpoint and its symmetries. Does not establish a global exclusion.')
    (HERE/(name+'_radius_verification.json')).write_text(json.dumps(report,indent=2));return report

if __name__=='__main__':
    reports=[verify(name) for name in NAMES]
    print(json.dumps([{k:r[k] for k in ('status','endpoint','local_chart_radius','determinant_slope_lower_bound','sigma_lower_bound','minimum_center_shifted_gap','projection_difference_bound')} for r in reports],indent=2),flush=True)
