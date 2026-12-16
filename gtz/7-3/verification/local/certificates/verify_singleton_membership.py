"""Exact finite interface audit for singleton overlap-zero neighborhood boxes."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
from singleton_endpoint_membership import CENTERS, CANONICAL_CENTERS, certify_box, interval_near_radical


def enclosure(center):
    lo, hi = [], []; scale = 2**32
    for sign, q in center['entries']:
        m = isqrt((q.numerator*scale**2)//q.denominator)
        a = F(m,scale); b = a if a*a == q else F(m+1,scale)
        assert a*a <= q <= b*b and b-a < center['radius']
        if sign < 0:
            a,b = -b,-a
        assert interval_near_radical(a,b,sign,q,center['radius'])
        lo.append(a); hi.append(b)
    return lo,hi


def main():
    counts = {}; accepted = rejected = 0
    for center in CENTERS:
        lo,hi = enclosure(center)
        assert certify_box(lo,hi) is not None; accepted += 1
        name = center['endpoint']; counts[name] = counts.get(name,0)+1
        lo[0],hi[0] = F(-1),F(1)
        assert certify_box(lo,hi) is None; rejected += 1
    canonical_counts = {}
    for center in CANONICAL_CENTERS:
        assert certify_box(*enclosure(center), canonical_only=True) is not None
        name = center['endpoint']; canonical_counts[name] = canonical_counts.get(name,0)+1
    assert counts == {'singleton_canonical':192,'singleton_second':192,'singleton_fourdir3211':192}
    assert canonical_counts == {'singleton_canonical':2,'singleton_second':1,'singleton_fourdir3211':1}
    report = dict(status='PASS', signed_center_counts=counts, canonical_center_counts=canonical_counts,
                  certified_center_boxes=accepted, rejected_wide_boxes=rejected,
                  maximum_volume_box_radius='1/64', marked_triple=[0,1,2], maximum_volume_overlap=0,
                  scope='Finite exact interface audit only; local theorem separate; no global coverage or overlap-one claim.')
    (Path(__file__).resolve().parent/'singleton_balanced'/'membership_verification.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2),flush=True)


if __name__ == '__main__':
    main()
