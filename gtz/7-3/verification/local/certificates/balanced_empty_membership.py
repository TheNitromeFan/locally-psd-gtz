"""Exact whole-box exclusion using the enlarged balanced endpoint charts.

The old empty_endpoint_membership module and its inputs remain unchanged.
Entries of the four-by-three maximum-volume X box are in row-major order.
A returned record certifies every point in the box; None gives no conclusion.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from tetra_membership import CENTERS as TETRA_CENTERS, EPSILON as TETRA_EPSILON

HERE = Path(__file__).resolve().parent
NAMES = ('empty_five_22111_same_pair', 'empty_five_21211_separate_pairs',
         'empty_five_21112_pair_singleton')
CENTERS = []
for index, center in enumerate(TETRA_CENTERS):
    entries = tuple(((v > 0) - (v < 0), F(3, 5) if abs(v) == 2 else F(abs(v)))
                    for row in center for v in row)
    CENTERS.append(dict(endpoint='empty_four_2221', index=index,
                        radius=TETRA_EPSILON, entries=entries))
for name in NAMES:
    data = json.loads((HERE / 'balanced' / (name + '_balanced_verification.json')).read_text())
    assert data['status'] == 'PASS'
    for index, center in enumerate(data['canonical_centers']):
        entries = tuple((int(sign), F(square)) for row in center for sign, square in row)
        CENTERS.append(dict(endpoint=name, index=index,
                            radius=F(data['maximum_volume_box_radius']), entries=entries))


def interval_near_radical(lo, hi, sign, squared, radius):
    """Test [lo,hi] subset [sign*sqrt(squared)-radius, ...+radius]."""
    lo, hi, squared, radius = map(F, (lo, hi, squared, radius))
    if lo > hi or radius < 0 or squared < 0 or sign not in (-1, 0, 1):
        raise ValueError('invalid interval or radical')
    if sign == 0:
        if squared != 0:
            raise ValueError('zero sign with nonzero square')
        return lo >= -radius and hi <= radius
    if sign < 0:
        lo, hi = -hi, -lo
    a, b = lo + radius, hi - radius
    return a >= 0 and a*a >= squared and (b <= 0 or b*b <= squared)


def certify_box(lower, upper):
    lo, hi = list(map(F, lower)), list(map(F, upper))
    if len(lo) != 12 or len(hi) != 12 or any(a > b for a, b in zip(lo, hi)):
        raise ValueError('invalid twelve-dimensional box')
    for center in CENTERS:
        if all(interval_near_radical(a, b, sign, square, center['radius'])
               for a, b, (sign, square) in zip(lo, hi, center['entries'])):
            return dict(endpoint=center['endpoint'], center=center['index'],
                        radius=str(center['radius']))
    return None
