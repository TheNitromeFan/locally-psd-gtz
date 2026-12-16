"""Whole-box exclusion in the known singleton overlap-zero neighborhoods.

Row-major X coordinates are frame rows 0,1,2,6; rows 3,4,5 are identity.
By default all 576 legal signed chart centers are used. canonical_only=True
restricts the search to the four centers in the separately documented chamber.
Neither mode claims a classification of equality points or global coverage.
"""
from fractions import Fraction as F
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent / 'singleton_balanced'
NAMES = ('singleton_canonical', 'singleton_second', 'singleton_fourdir3211')
CENTERS = []; CANONICAL_CENTERS = []
for name in NAMES:
    data = json.loads((HERE / (name + '_balanced_verification.json')).read_text())
    assert data['status'] == 'PASS' and data['marked_triple'] == [0,1,2]
    for field, destination in (('all_signed_centers', CENTERS), ('canonical_centers', CANONICAL_CENTERS)):
        for index, center in enumerate(data[field]):
            destination.append(dict(endpoint=name, index=index,
                radius=F(data['maximum_volume_box_radius']),
                entries=tuple((int(s),F(q)) for row in center for s,q in row)))


def interval_near_radical(lo, hi, sign, squared, radius):
    lo, hi, squared, radius = map(F, (lo,hi,squared,radius))
    if lo > hi or radius < 0 or squared < 0 or sign not in (-1,0,1):
        raise ValueError('invalid interval or radical')
    if sign == 0:
        if squared != 0:
            raise ValueError('zero sign with nonzero square')
        return lo >= -radius and hi <= radius
    if sign < 0:
        lo, hi = -hi, -lo
    a, b = lo+radius, hi-radius
    return a >= 0 and a*a >= squared and (b <= 0 or b*b <= squared)


def certify_box(lower, upper, canonical_only=False):
    lo, hi = list(map(F,lower)), list(map(F,upper))
    if len(lo) != 12 or len(hi) != 12 or any(a > b for a,b in zip(lo,hi)):
        raise ValueError('invalid twelve-dimensional box')
    for center in CANONICAL_CENTERS if canonical_only else CENTERS:
        if all(interval_near_radical(a,b,s,q,center['radius'])
               for a,b,(s,q) in zip(lo,hi,center['entries'])):
            return dict(endpoint=center['endpoint'], center=center['index'],
                        radius=str(center['radius']), canonical_only=canonical_only)
    return None
