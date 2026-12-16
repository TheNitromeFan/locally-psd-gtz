"""Exact finite predicate checks for all 45 canonical endpoint boxes."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
from empty_endpoint_membership import CENTERS,certify_box,interval_near_radical
HERE=Path(__file__).resolve().parent
def main():
    counts={};valid=0;invalid=0;scale=2**32
    for c in CENTERS:
        lo=[];hi=[]
        for sign,q in c['entries']:
            if sign==0:a=b=F(0)
            else:
                m=isqrt((q.numerator*scale*scale)//q.denominator);a=F(m,scale);b=a if a*a==q else F(m+1,scale)
                assert a*a<=q<=b*b and b-a<c['radius']
                if sign<0:a,b=-b,-a
            assert interval_near_radical(a,b,sign,q,c['radius']);lo.append(a);hi.append(b)
        assert certify_box(lo,hi) is not None;valid+=1;counts[c['endpoint']]=counts.get(c['endpoint'],0)+1
        lo[0]=F(-1);hi[0]=F(1);assert certify_box(lo,hi) is None;invalid+=1
    assert counts=={'empty_four_2221':20,'empty_five_22111_same_pair':12,'empty_five_21211_separate_pairs':12,'empty_five_21112_pair_singleton':1}
    assert not interval_near_radical(-2,-1,1,F(3,5),F(1,256))
    assert not interval_near_radical(1,2,-1,F(3,5),F(1,256))
    out=dict(status='PASS',endpoint_center_counts=counts,certified_test_boxes=valid,rejected_wide_boxes=invalid,scope='Exact finite checks of whole-box predicates; analytic neighborhood proofs and their constant checks are separate; no global coverage')
    (HERE/'empty_endpoint_membership_verification.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
if __name__=='__main__':main()
