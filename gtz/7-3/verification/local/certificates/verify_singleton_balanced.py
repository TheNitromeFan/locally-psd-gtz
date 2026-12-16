"""Exact neighborhoods for the three known singleton overlap-zero endpoints.

No claims about unknown equality points or the overlap-one branch are made.
Only standard-library arithmetic is used; assertions must remain enabled.
"""
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import json, time
from rational_chart import frame_chart, inverse, J, ZERO
from verify_five_chart_bridges import sqrt_upper, compare, serialize
import verify_five_radii as local

HERE = Path(__file__).resolve().parent
OUT = HERE / 'singleton_balanced'
SOURCE = OUT / 'original'
NAMES = ('singleton_canonical', 'singleton_second', 'singleton_fourdir3211')


def signed_orbit(C):
    """Marked rows 0,1,2 can permute; the fourth row stays unmarked."""
    centers = set()
    for rp0 in permutations(range(3)):
        rp = rp0 + (3,)
        for cp in permutations(range(3)):
            B = [[C[rp[i]][cp[j]] for j in range(3)] for i in range(4)]
            for signs in product((-1, 1), repeat=6):
                rr, cc = signs[:4], (1,) + signs[4:]
                centers.add(tuple(tuple((v[0]*rr[i]*cc[j], v[1]) for j, v in enumerate(row))
                                  for i, row in enumerate(B)))
    return centers


def is_canonical(C):
    # Choose the largest absolute MARKED entry as X00; do not compare row 3.
    return (C[0][0][1] == max(v[1] for row in C[:3] for v in row)
            and all(s >= 0 for s, q in C[0])
            and all(row[0][0] >= 0 for row in C)
            and compare(C[0][1], C[0][2]) >= 0
            and compare(C[1][0], C[2][0]) >= 0)


def verify(name):
    start = time.time()
    original = json.loads((SOURCE / (name + '_local.json')).read_text())
    data = json.loads((OUT / (name + '_local.json')).read_text())
    rs = list(map(F, data['balance_scales']))
    d2old, d2 = list(map(F, original['diagonal_squares'])), list(map(F, data['diagonal_squares']))
    M = [[F(v) for v in row] for row in data['M']]
    assert all(r > 0 and (r*1024).denominator == 1 for r in rs)
    assert all(d2[i] == d2old[i]*rs[i]**2 >= 1
               and d2old[i]*(rs[i]-F(1,1024))**2 < 1 for i in range(7))
    assert all(M[i][j]*rs[i]*rs[j] == F(original['M'][i][j]) for i in range(7) for j in range(7))
    assert all(F(v)==1 for v in data.get('coordinate_scales',[1]*12))
    local.HERE = OUT
    verified = local.verify(name, expected_marked=((0,1,2),))
    pivot = data['pivot']; c = frame_chart(M, d2, pivot); R = c['R']
    q0 = [p.get(ZERO,F(0)) for p in c['qs']]
    maxq = max(q0); pivots = [I for I,q in zip(J,q0) if q == maxq]
    assert tuple(pivot) in pivots and all(not set(I) & {0,1,2} for I in pivots)
    assert set(pivots) == {tuple(I) for I in data['all_maxvolume_pivots']}
    overlap_ratios = [max(q for I,q in zip(J,q0) if len(set(I)&{0,1,2}) == k) / maxq for k in range(4)]
    assert overlap_ratios == [1,F(5,6) if name == NAMES[2] else F(3,5),0,0]
    gamma = sqrt_upper(max(d2[j]/d2[i] for j in pivot for i in range(7) if i not in pivot))
    weights = list(map(F, verified['weight_sums']))
    bounds = [[F(v) for v in row] for row in verified['combined_degree_bounds']]
    NB = list(map(F, verified['normalization_degree_bounds']))
    N0, sigma = F(verified['N0']), F(verified['sigma_lower_bound'])
    D, gap = F(verified['perturbation_D']), F(verified['minimum_center_shifted_gap'])
    choices = []
    for b in range(1,26):
        eps = F(1,2**b); r = gamma*eps
        if D*r >= sigma:
            continue
        proj = D*r*(1/(sigma-D*r)+1/sigma)
        norm = N0 + sum(K*r**deg for deg,K in enumerate(NB,1))
        slope = min((1-sum(K*r**(deg-1) for deg,K in enumerate(row,2)))/w
                    for row,w in zip(bounds,weights))
        if slope > 0 and proj < gap and norm <= 2*N0:
            choices.append((eps,r,proj,norm,slope))
    assert choices
    eps,r,proj,norm,slope = max(choices)
    centers = set(); pivot_orbits = []
    for PIV in pivots:
        inv = inverse([R[i] for i in PIV])
        A = [[sum(R[i][k]*inv[k][j] for k in range(3)) for j in range(3)] for i in range(7)]
        rows = [0,1,2] + [i for i in range(3,7) if i not in PIV]
        assert len(rows) == 4
        C = [[((A[i][j]>0)-(A[i][j]<0), A[i][j]**2*d2[i]/d2[PIV[j]]) for j in range(3)] for i in rows]
        assert all(0 <= q <= 1 for row in C for s,q in row)
        images = signed_orbit(C); centers.update(images); pivot_orbits.append(images)
    # Every pivot image is a chart symmetry of the verified chosen pivot.
    assert all(images == centers for images in pivot_orbits)
    canonical = {C for C in centers if is_canonical(C)}
    assert canonical
    assert set().union(*(signed_orbit(C) for C in canonical)) == centers
    squares = sorted({q for C in centers for row in C for s,q in row})
    chamber_gap = min([q/2 for q in squares if q] + [(b-a)/2 for a,b in zip(squares,squares[1:])])
    assert 2*eps < chamber_gap
    report = dict(status='PASS', endpoint=name, marked_triple=[0,1,2], maximum_volume_overlap=0,
                  balanced_pivot=pivot, all_maxvolume_pivots=[list(I) for I in pivots],
                  maximum_q_by_overlap_ratio=list(map(str,overlap_ratios)),
                  direct_chart_conversion_gamma=str(gamma), maximum_volume_box_radius=str(eps),
                  verified_local_radius=str(r), determinant_slope_lower_bound=str(slope),
                  projection_difference_bound=str(proj), minimum_center_shifted_gap=str(gap),
                  actual_normalization_bound=str(norm), normalization_bound=str(2*N0),
                  growth_constant=str(slope/(686*N0)), center_chamber_gap_lower_bound=str(chamber_gap),
                  canonical_center_count=len(canonical), all_signed_center_count=len(centers),
                  canonical_centers=[serialize(C) for C in sorted(canonical)],
                  all_signed_centers=[serialize(C) for C in sorted(centers)], seconds=time.time()-start,
                  scope='Local exclusion only at the three known singleton overlap-zero endpoints and legal chart symmetries. No endpoint classification, global coverage, or overlap-one exclusion.')
    (OUT / (name + '_balanced_verification.json')).write_text(json.dumps(report,indent=2))
    return report


if __name__ == '__main__':
    records = [verify(name) for name in NAMES]
    print(json.dumps([{k:r[k] for k in ('status','endpoint','maximum_volume_box_radius',
          'verified_local_radius','canonical_center_count','all_signed_center_count','seconds')}
          for r in records],indent=2),flush=True)
