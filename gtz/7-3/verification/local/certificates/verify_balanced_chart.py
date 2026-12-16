"""Exact proof constants in balanced charts, with direct maximum-volume bridge."""
from pathlib import Path
from fractions import Fraction as F
import sys,json,time
from rational_chart import frame_chart,inverse,J,ZERO
import verify_five_radii as local
from verify_five_chart_bridges import sqrt_upper,canonical_orbit,serialize
HERE=Path(__file__).resolve().parent;OUT=HERE/'balanced'
NAMES=('empty_five_21112_pair_singleton','empty_five_22111_same_pair','empty_five_21211_separate_pairs')

def verify(name):
    start=time.time();old=json.loads((HERE/(name+'_local.json')).read_text());d=json.loads((OUT/(name+'_local.json')).read_text());rs=list(map(F,d['balance_scales']));d2old=list(map(F,old['diagonal_squares']));d2=list(map(F,d['diagonal_squares']));M=[[F(x) for x in row] for row in d['M']]
    assert all(r>0 and (r*1024).denominator==1 for r in rs)
    assert all(d2[i]==d2old[i]*rs[i]**2>=1 and d2old[i]*(rs[i]-F(1,1024))**2<1 for i in range(7))
    assert all(M[i][j]*rs[i]*rs[j]==F(old['M'][i][j]) for i in range(7) for j in range(7))
    assert all(F(v)==1 for v in d.get('coordinate_scales',[1]*12))
    local.HERE=OUT;verified=local.verify(name);pivot=d['pivot'];c=frame_chart(M,d2,pivot);q0=[p.get(ZERO,F(0)) for p in c['qs']];assert q0[J.index(tuple(pivot))]==max(q0)
    R=c['R'];gamma=sqrt_upper(max(d2[j]/d2[i] for j in pivot for i in range(7) if i not in pivot))
    W=list(map(F,verified['weight_sums']));bounds=[[F(v) for v in row] for row in verified['combined_degree_bounds']];NB=list(map(F,verified['normalization_degree_bounds']));N0=F(verified['N0']);sigma=F(verified['sigma_lower_bound']);D=F(verified['perturbation_D']);gap=F(verified['minimum_center_shifted_gap'])
    def slope(r):return min((1-sum(K*r**(deg-1) for deg,K in enumerate(row,2)))/w for row,w in zip(bounds,W))
    choices=[]
    for b in range(1,26):
        eps=F(1,2**b);r=gamma*eps
        if D*r>=sigma:continue
        proj=D*r*(1/(sigma-D*r)+1/sigma);norm=N0+sum(K*r**deg for deg,K in enumerate(NB,1));margin=slope(r)
        if margin>0 and proj<gap and norm<=2*N0:choices.append((eps,r,proj,norm,margin))
    assert choices;eps,r,proj,norm,margin=max(choices)
    C=[]
    for i in range(7):
        if i in pivot:continue
        C.append([((R[i][j]>0)-(R[i][j]<0),R[i][j]**2*d2[i]/d2[pivot[j]]) for j in range(3)])
    assert all(0<=q<=1 for row in C for s,q in row)
    centers=canonical_orbit(C);allcenters=set();maxp=[I for I,q in zip(J,q0) if q==max(q0)]
    assert set(maxp)=={tuple(I) for I in d['all_maxvolume_pivots']}
    for PIV in maxp:
        inv=inverse([R[i] for i in PIV]);A=[[sum(R[i][k]*inv[k][j] for k in range(3)) for j in range(3)] for i in range(7)]
        CP=[[((A[i][j]>0)-(A[i][j]<0),A[i][j]**2*d2[i]/d2[PIV[j]]) for j in range(3)] for i in range(7) if i not in PIV]
        allcenters.update(canonical_orbit(CP))
    assert centers==allcenters # The chosen pivot covers all endpoint images, reconstructed afresh.
    previous=json.loads((HERE/(name+'_chart_bridge.json')).read_text());oldcenters={tuple(tuple((s,F(q)) for s,q in row) for row in C) for C in previous['canonical_centers']};assert centers==oldcenters
    squares=sorted({q for C in centers for row in C for s,q in row});chamber_gap=min([q/2 for q in squares if q]+[(b-a)/2 for a,b in zip(squares,squares[1:])]);assert 2*eps<chamber_gap
    report=dict(status='PASS',endpoint=name,balanced_pivot=pivot,all_maxvolume_pivots=[list(I) for I in maxp],balance_scales=list(map(str,rs)),balanced_diagonal_squares=list(map(str,d2)),direct_chart_conversion_gamma=str(gamma),maximum_volume_box_radius=str(eps),verified_local_radius=str(r),determinant_slope_lower_bound=str(margin),projection_difference_bound=str(proj),minimum_center_shifted_gap=str(gap),normalization_bound=str(2*N0),growth_constant=str(margin/(686*N0)),previous_box_radius=previous['maximum_volume_box_radius'],improvement_factor=str(eps/F(previous['maximum_volume_box_radius'])),center_chamber_gap_lower_bound=str(chamber_gap),canonical_center_count=len(centers),canonical_centers=[serialize(C) for C in sorted(centers)],seconds=time.time()-start,scope='Exact balanced-chart local certificate and direct maximum-volume coordinate bound; does not establish global GTZ exclusion.')
    (OUT/(name+'_balanced_verification.json')).write_text(json.dumps(report,indent=2));return report
if __name__=='__main__':
    records=[verify(name) for name in (NAMES if '--all' in sys.argv else NAMES[:1])]
    print(json.dumps([{k:r[k] for k in ('status','endpoint','maximum_volume_box_radius','verified_local_radius','improvement_factor','canonical_center_count','seconds')} for r in records],indent=2),flush=True)
