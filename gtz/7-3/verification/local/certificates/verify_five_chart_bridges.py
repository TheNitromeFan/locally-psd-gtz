"""Exact maximum-volume chart bridges and canonical centers for three endpoints."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import isqrt
import json,time
from rational_chart import frame_chart,inverse,J,ZERO
from verify_five_radii import NAMES,verify
HERE=Path(__file__).resolve().parent

def sqrt_upper(v,scale=4096):
    v=F(v);m=isqrt((v.numerator*scale*scale)//v.denominator)
    if F(m*m,scale*scale)<v:m+=1
    out=F(m,scale);assert out*out>=v;return out

def compare(a,b):
    sa,qa=a;sb,qb=b
    if sa!=sb:return (sa>sb)-(sa<sb)
    if not sa:return 0
    return sa*((qa>qb)-(qa<qb))

def canonical_orbit(C):
    centers=set()
    for rp in permutations(range(4)):
        for cp in permutations(range(3)):
            B=[[C[rp[i]][cp[j]] for j in range(3)] for i in range(4)]
            if B[0][0][1]<max(v[1] for row in B for v in row):continue
            for signs in product((-1,1),repeat=6):
                rr=signs[:4];cc=(1,)+signs[4:]
                X=tuple(tuple((v[0]*rr[i]*cc[j],v[1]) for j,v in enumerate(row)) for i,row in enumerate(B))
                if any(v[0]<0 for v in X[0]) or any(row[0][0]<0 for row in X):continue
                if compare(X[0][1],X[0][2])<0 or compare(X[1][0],X[2][0])<0 or compare(X[2][0],X[3][0])<0:continue
                centers.add(X)
    return centers

def serialize(C):return [[[s,str(q)] for s,q in row] for row in C]

def run(name):
    start=time.time();local=verify(name);data=json.loads((HERE/(name+'_local.json')).read_text());d2=list(map(F,data['diagonal_squares']));L=data['pivot']
    c=frame_chart(data['M'],d2,L);assert all(scale==1 for scale in c['scales']);R=c['R'];q0=[q.get(ZERO,F(0)) for q in c['qs']];qmax=max(q0);pivots=[I for I,q in zip(J,q0) if q==qmax];assert qmax>0
    roots=[sqrt_upper(v) for v in d2];iroots=[sqrt_upper(1/v) for v in d2];delta=F(local['local_chart_radius']);centers=set();bridges=[];seed_squared_values=set()
    for PIV in pivots:
        inv=inverse([R[i] for i in PIV]);A=[[sum(R[i][k]*inv[k][j] for k in range(3)) for j in range(3)] for i in range(7)]
        assert [A[i] for i in PIV]==[[F(i==j) for j in range(3)] for i in range(3)]
        gamma=max(sum(roots[PIV[j]]*abs(R[PIV[j]][k]) for j in range(3)) for k in range(3))
        beta=sum(iroots[i] for i in L if i not in PIV)
        alpha=max((iroots[i] if i not in PIV else 0)+sum(abs(R[i][j])*iroots[l] for j,l in enumerate(L) if l not in PIV) for i in range(7) if i not in L)
        assert alpha>0 and gamma>0
        choices=[]
        for b in range(1,31):
            eps=F(1,2**b)
            if beta*gamma*eps<1 and alpha*gamma*eps/(1-beta*gamma*eps)<=delta:choices.append(eps)
        assert choices;eps=max(choices)
        C=[]
        for i in range(7):
            if i in PIV:continue
            row=[]
            for j,p in enumerate(PIV):
                v=A[i][j];square=v*v*d2[i]/d2[p];assert 0<=square<=1
                row.append(((v>0)-(v<0),square))
            C.append(row)
        images=canonical_orbit(C);assert images;centers.update(images);seed_squared_values.update(square for row in C for sign,square in row)
        bridges.append(dict(pivot=list(PIV),alpha=str(alpha),beta=str(beta),gamma=str(gamma),radius=str(eps),local_coordinate_bound=str(alpha*gamma*eps/(1-beta*gamma*eps)),center=serialize(C)))
    eps=min(F(b['radius']) for b in bridges)
    # A single common radius works for every listed pivot and all chart symmetries.
    assert all(F(b['alpha'])*F(b['gamma'])*eps/(1-F(b['beta'])*F(b['gamma'])*eps)<=delta for b in bridges)
    ordered=sorted(centers)
    squared_values=sorted({square for C in centers for row in C for sign,square in row});assert set(squared_values)==seed_squared_values
    gap=min([q/2 for q in squared_values if q]+[(b-a)/2 for a,b in zip(squared_values,squared_values[1:])]);assert 2*eps<gap
    report=dict(status='PASS',endpoint=name,local_chart_radius=str(delta),maximum_volume_box_radius=str(eps),maxvolume_pivot_count=len(pivots),canonical_center_count=len(ordered),center_chamber_gap_lower_bound=str(gap),sqrt_upper_bounds=list(map(str,roots)),inverse_sqrt_upper_bounds=list(map(str,iroots)),bridges=bridges,canonical_centers=[serialize(C) for C in ordered],seconds=time.time()-start,scope='Exact pivot enumeration, rational Neumann bounds and signed/permutation center construction. The accompanying analytic lemma proves whole-box exclusion. No global coverage assertion.')
    (HERE/(name+'_chart_bridge.json')).write_text(json.dumps(report,indent=2));return report

if __name__=='__main__':
    reports=[run(n) for n in NAMES]
    print(json.dumps([{k:r[k] for k in ('status','endpoint','local_chart_radius','maximum_volume_box_radius','maxvolume_pivot_count','canonical_center_count','seconds')} for r in reports],indent=2),flush=True)
