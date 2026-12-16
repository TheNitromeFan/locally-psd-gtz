"""Standard-library exact checks for the canonical-chart neighborhood bridge."""
from fractions import Fraction as F
from itertools import combinations,permutations
from math import isqrt
from pathlib import Path
import json
from tetra_membership import EPSILON,CENTERS,interval_near_center,certify_box

HERE=Path(__file__).resolve().parent
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[0],-x[1])
def mul(x,y):return (x[0]*y[0]+F(3,5)*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def q(x):return (F(x),F(0))
def smul(a,x):return (a*x[0],a*x[1])
def plusall(xs):
    out=q(0)
    for x in xs:out=add(out,x)
    return out
def mm(A,B):return [[plusall(mul(A[i][k],B[k][j]) for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def det3(A):
    out=q(0)
    for pi in permutations(range(3)):
        v=q((-1)**sum(pi[i]>pi[j] for i in range(3) for j in range(i+1,3)))
        for i in range(3):v=mul(v,A[i][pi[i]])
        out=add(out,v)
    return out

def main():
    s=(F(0),F(1));inv_s=(F(0),F(5,3));v=[q(1),q(1),s]
    A=[list(map(neg,v)),[q(1),q(0),q(0)],[q(0),q(1),q(0)]]
    Ai=[[q(0),q(1),q(0)],[q(0),q(0),q(1)],[neg(inv_s),neg(inv_s),neg(inv_s)]]
    assert mm(A,Ai)==[[q(i==j) for j in range(3)] for i in range(3)]
    # The row c*e3 uses c=1/sqrt(15)=s/3.
    V=[A[0],A[0],A[1],A[1],A[2],A[2],[q(0),q(0),smul(F(1,3),s)]]
    R=mm(V,Ai);R0=[[q(i//2==j) for j in range(3)] for i in range(6)]+[[q(F(-1,3))]*3]
    assert R==R0
    Y=[v,v,[q(1),q(0),q(0)],[q(1),q(0),q(0)],[q(0),q(1),q(0)],[q(0),q(0),q(1)],[q(0),q(1),q(0)]]
    counts={}
    for I in combinations(range(7),3):
        p=det3([Y[i] for i in I]);p2=mul(p,p);assert p2[1]==0 and 0<=p2[0]<=1;counts[str(p2[0])]=counts.get(str(p2[0]),0)+1
    assert counts=={'0':15,'3/5':8,'1':12}
    assert F(3,4)**2<F(3,5)<F(4,5)**2
    assert F(13,10)**2>F(5,3) and EPSILON==F(1,256)
    assert F(23,10)/(1-2*F(23,10)*EPSILON)==F(2944,1257)
    assert 2*F(2944,1257)<F(25,4) and 2*F(2944,1257)*EPSILON==F(23,1257)<F(1,54)
    assert 2*EPSILON<F(1,5) # Sign/order chamber gap is >1-s>1/5.
    bits=32;scale=2**bits;a=isqrt((3*scale*scale)//5);sl=F(a,scale);su=F(a+1,scale)
    assert sl*sl<F(3,5)<su*su and su-sl<EPSILON
    certified=0;rejected=0
    for C in CENTERS:
        codes=[x for row in C for x in row];lo=[];hi=[]
        for code in codes:
            if code==2:l,u=sl,su
            elif code==-2:l,u=-su,-sl
            else:l=u=F(code)
            lo.append(l);hi.append(u)
        assert certify_box(lo,hi) is not None;certified+=1
        z=next(i for i,c in enumerate(codes) if c==0);badlo=lo.copy();badhi=hi.copy();badlo[z]=2*EPSILON;badhi[z]=3*EPSILON
        assert certify_box(badlo,badhi) is None;rejected+=1
    for c in (-1,0,1):assert interval_near_center(F(c)-EPSILON,F(c)+EPSILON,c)
    assert not interval_near_center(-1,0,2) and not interval_near_center(0,1,-2)
    report=dict(status='PASS',chart='Y rows0,1,2,6=X; rows3,4,5=I',radius=str(EPSILON),local_radius='1/54',inverse_one_norm_bound='2944/1257',local_coordinate_lipschitz='5888/1257',local_coordinate_bound='23/1257',exact_maxminor_counts=counts,canonical_centers=len(CENTERS),certified_test_boxes=certified,rejected_test_boxes=rejected,scope='Exact finite algebra and box-predicate checks for the analytic bridge. No exhaustive global coverage.')
    (HERE/'tetra_membership_verification.json').write_text(json.dumps(report,indent=2));print(json.dumps(report),flush=True)
if __name__=='__main__':main()
