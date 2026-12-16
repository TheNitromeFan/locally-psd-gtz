"""Exact rational whole-box exclusion in all four certified endpoint neighborhoods."""
from pathlib import Path
from fractions import Fraction as F
import json
from tetra_membership import CENTERS as TETRA_CENTERS,EPSILON as TETRA_EPSILON
from verify_five_radii import NAMES
HERE=Path(__file__).resolve().parent
CENTERS=[]
for i,C in enumerate(TETRA_CENTERS):
    row=[]
    for x in (c for rr in C for c in rr):row.append(((x>0)-(x<0),F(3,5) if abs(x)==2 else F(abs(x))))
    CENTERS.append(dict(endpoint='empty_four_2221',index=i,radius=TETRA_EPSILON,entries=tuple(row)))
for name in NAMES:
    d=json.loads((HERE/(name+'_chart_bridge.json')).read_text());assert d['status']=='PASS'
    for i,C in enumerate(d['canonical_centers']):
        CENTERS.append(dict(endpoint=name,index=i,radius=F(d['maximum_volume_box_radius']),entries=tuple((int(s),F(q)) for row in C for s,q in row)))

def interval_near_radical(lo,hi,sign,squared,radius):
    lo=F(lo);hi=F(hi);squared=F(squared);radius=F(radius)
    if lo>hi or radius<0 or squared<0 or sign not in (-1,0,1):raise ValueError('invalid interval or radical')
    if sign==0:
        if squared!=0:raise ValueError('zero sign with nonzero square')
        return lo>=-radius and hi<=radius
    if sign<0:lo,hi=-hi,-lo
    a=lo+radius;b=hi-radius
    return a>=0 and a*a>=squared and (b<=0 or b*b<=squared)

def certify_box(lower,upper):
    lo=list(map(F,lower));hi=list(map(F,upper))
    if len(lo)!=12 or len(hi)!=12 or any(a>b for a,b in zip(lo,hi)):raise ValueError('invalid twelve-dimensional box')
    for c in CENTERS:
        if all(interval_near_radical(a,b,s,q,c['radius']) for a,b,(s,q) in zip(lo,hi,c['entries'])):
            return dict(endpoint=c['endpoint'],center=c['index'],radius=str(c['radius']))
    return None
