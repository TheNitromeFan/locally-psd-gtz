"""Finite exact interface audit for the enlarged 45-center box predicate."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
from balanced_empty_membership import CENTERS, certify_box, interval_near_radical
from empty_endpoint_membership import certify_box as certify_old_box

HERE = Path(__file__).resolve().parent


def main():
    counts = {}; radii = {}; accepted = rejected = enlarged = 0; scale = 2**32
    for center in CENTERS:
        lo, hi = [], []
        for sign, square in center['entries']:
            if sign == 0:
                a = b = F(0)
            else:
                m = isqrt((square.numerator * scale**2) // square.denominator)
                a = F(m, scale); b = a if a*a == square else F(m+1, scale)
                assert a*a <= square <= b*b and b-a < center['radius'] / 4
                if sign < 0:
                    a, b = -b, -a
            assert interval_near_radical(a, b, sign, square, center['radius'])
            lo.append(a); hi.append(b)
        assert certify_box(lo, hi) is not None; accepted += 1
        name = center['endpoint']; counts[name] = counts.get(name, 0) + 1
        radii[name] = str(center['radius'])
        if name != 'empty_four_2221':
            j = next(j for j, (_, q) in enumerate(center['entries']) if 0 < q < 1)
            newlo, newhi = lo[:], hi[:]
            newlo[j] += center['radius'] / 2; newhi[j] += center['radius'] / 2
            assert certify_box(newlo, newhi) is not None
            assert certify_old_box(newlo, newhi) is None
            enlarged += 1
        lo[0], hi[0] = F(-1), F(1)
        assert certify_box(lo, hi) is None; rejected += 1
    assert counts == {'empty_four_2221': 20, 'empty_five_22111_same_pair': 12,
                      'empty_five_21211_separate_pairs': 12, 'empty_five_21112_pair_singleton': 1}
    # Closed rational boundaries, strict failures, and wrong-sign squaring traps.
    assert interval_near_radical(F(3, 4), F(5, 4), 1, 1, F(1, 4))
    assert interval_near_radical(F(-5, 4), F(-3, 4), -1, 1, F(1, 4))
    assert not interval_near_radical(F(3, 4)-F(1, scale), 1, 1, 1, F(1, 4))
    assert not interval_near_radical(1, F(5, 4)+F(1, scale), 1, 1, F(1, 4))
    assert not interval_near_radical(-2, -1, 1, F(3, 5), F(1, 256))
    assert not interval_near_radical(1, 2, -1, F(3, 5), F(1, 256))
    report = dict(status='PASS', endpoint_center_counts=counts, maximum_volume_box_radii=radii,
                  certified_center_boxes=accepted, rejected_wide_boxes=rejected,
                  newly_certified_boxes_rejected_by_previous_predicate=enlarged,
                  scope='Finite exact interface checks; analytic local proofs checked separately; no global coverage.')
    (HERE / 'balanced' / 'membership_verification.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
