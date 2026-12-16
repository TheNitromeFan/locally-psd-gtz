"""Exact rational-box membership in certified tetrahedral neighborhoods.

X has rows corresponding to actual frame rows 0,1,2,6; actual rows 3,4,5
are I_3. The root chart's signed/permutation canonical chamber is assumed
only to reduce the list to 20 centers. Every returned certification is
valid independently of whether the input satisfies that chamber.
"""
from fractions import Fraction as F
from verify_tetra_radius import canonical_centers

EPSILON=F(1,256)
CENTERS=canonical_centers()

def interval_near_center(lo,hi,code,epsilon=EPSILON):
    """Test [lo,hi] subset [c-epsilon,c+epsilon] exactly, c=code or ±sqrt(3/5)."""
    lo=F(lo);hi=F(hi);epsilon=F(epsilon)
    if lo>hi or epsilon<0:raise ValueError('invalid interval or radius')
    if code in (-1,0,1):return lo>=code-epsilon and hi<=code+epsilon
    if code not in (-2,2):raise ValueError('invalid center code')
    if code==-2:lo,hi=-hi,-lo
    a=lo+epsilon;b=hi-epsilon
    # a >= sqrt(3/5) and b <= sqrt(3/5), with signs checked before squaring.
    return a>=0 and 5*a*a>=3 and (b<=0 or 5*b*b<=3)

def certify_box(lower,upper):
    """Return a center index if the entire rational box is locally excluded.

    None means this local test gives no conclusion, never that a
    counterexample exists. Equality at the center is included safely.
    """
    lo=list(lower);hi=list(upper)
    if len(lo)!=12 or len(hi)!=12:raise ValueError('expected twelve coordinates')
    if any(F(a)>F(b) for a,b in zip(lo,hi)):raise ValueError('invalid interval')
    for index,C in enumerate(CENTERS):
        codes=[c for row in C for c in row]
        if all(interval_near_center(a,b,c) for a,b,c in zip(lo,hi,codes)):return index
    return None
