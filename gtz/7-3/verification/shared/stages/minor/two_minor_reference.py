"""Independent Fraction reference for two-minor feedback on continuous boxes."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations,permutations

ORDER=(0,3,1,2)
PV=(2,3,4);XR=(0,1,5,6);J=list(combinations(range(7),3))
MINORS=[]
for r,s in combinations(range(4),2):
    for c,d in combinations(range(3),2):
        remaining=next(k for k in range(3) if k not in (c,d))
        triple=tuple(sorted((XR[r],XR[s],PV[remaining])))
        MINORS.append(((3*r+c,3*r+d,3*s+c,3*s+d),J.index(triple)))
assert len(MINORS)==18 and len({j for cells,j in MINORS})==18

def interval_product(a,b):
    vals=[x*y for x in a for y in b]
    return min(vals),max(vals)

def floor_fraction(x):return x.numerator//x.denominator
def ceil_fraction(x):return -((-x.numerator)//x.denominator)

def root_enclosure(qlo,qhi,S):
    assert type(S) is int and S>0 and type(qlo) is int and type(qhi) is int
    assert 0<=qlo<=qhi<=S**6
    unit=S*S;lower=isqrt(qlo//unit);upper=isqrt(qhi//unit)
    upper+=int(upper*upper*unit<qhi)
    assert lower*lower*unit<=qlo<(lower+1)**2*unit
    assert upper*upper*unit>=qhi and (upper==0 or (upper-1)**2*unit<qhi)
    return lower,upper

def quotient_enclosure(numerator,denominator):
    assert numerator[0]<=numerator[1] and denominator[0]<=denominator[1]
    if denominator[0]<=0<=denominator[1]:return None
    vals=[F(a,b) for a in numerator for b in denominator]
    return floor_fraction(min(vals)),ceil_fraction(max(vals))

def minor_contract(lo4,hi4,qlo,qhi,S,trace=False):
    assert len(lo4)==len(hi4)==4
    assert all(type(a) is int and type(b) is int and -S<=a<=b<=S for a,b in zip(lo4,hi4))
    lo=list(lo4);hi=list(hi4);L,U=root_enclosure(qlo,qhi,S);changes=0;events=[]
    for index in ORDER:
        ad=interval_product((lo[0],hi[0]),(lo[3],hi[3]))
        bc=interval_product((lo[1],hi[1]),(lo[2],hi[2]))
        raw=(ad[0]-bc[1],ad[1]-bc[0])
        allowed=(L,U) if raw[0]>=0 else (-U,-L) if raw[1]<=0 else (-U,U)
        delta=(max(raw[0],allowed[0]),min(raw[1],allowed[1]))
        event=dict(index=index,ad=ad,bc=bc,raw_delta=raw,allowed_delta=allowed,delta=delta)
        if delta[0]>delta[1]:
            lo[index],hi[index]=1,0;changes+=1;event['empty']='delta';events.append(event);break
        if index in (0,3):
            target=(bc[0]+delta[0],bc[1]+delta[1]);other=3-index
        else:
            target=(ad[0]-delta[1],ad[1]-delta[0]);other=3-index
        denominator=(lo[other],hi[other]);quot=quotient_enclosure(target,denominator)
        event.update(target=target,denominator=denominator,quotient=quot)
        if quot is not None:
            newlo=max(lo[index],quot[0]);newhi=min(hi[index],quot[1])
            if newlo>newhi:
                lo[index],hi[index]=1,0;changes+=1;event['empty']='division';events.append(event);break
            if (newlo,newhi)!=(lo[index],hi[index]):changes+=1;lo[index],hi[index]=newlo,newhi
        events.append(event)
    return (lo,hi,changes,events) if trace else (lo,hi,changes)

def all_two_minors(lo12,hi12,qlo,qhi,S):
    lo=list(lo12);hi=list(hi12);changes=0
    for cells,j in MINORS:
        a,b,c=minor_contract([lo[i] for i in cells],[hi[i] for i in cells],qlo[j],qhi[j],S)
        changes+=c
        for i,l,h in zip(cells,a,b):lo[i]=l;hi[i]=h
        if any(l>h for l,h in zip(lo,hi)):break
    return lo,hi,changes

def full_squared_minor_intervals(lo,hi,S):
    Y=[[((S,S) if PV.index(r)==c else(0,0)) if r in PV else(lo[3*XR.index(r)+c],hi[3*XR.index(r)+c]) for c in range(3)] for r in range(7)]
    ql=[];qh=[]
    for tri in J:
        lower=upper=0
        for p in permutations(range(3)):
            l,h=interval_product(interval_product(Y[tri[0]][p[0]],Y[tri[1]][p[1]]),Y[tri[2]][p[2]])
            if sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2:l,h=-h,-l
            lower+=l;upper+=h
        ql.append(0 if lower<=0<=upper else min(lower*lower,upper*upper))
        qh.append(min(max(lower*lower,upper*upper),S**6))
    return ql,qh
