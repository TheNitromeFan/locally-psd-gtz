#!/usr/bin/env python3
"""Exact algebra behind the new necessary inequalities. Standard library only.
The linear-algebra and weighted-selection proofs are in the companion note;
this verifies their polynomial manipulations and corner positivity exactly.
"""
from fractions import Fraction as F
from itertools import product
from math import comb

def add(*polys):
    d={}
    for p in polys:
        for a,c in p.items():d[a]=d.get(a,F(0))+c
    return {a:c for a,c in d.items() if c}
def scale(c,p):return {a:F(c)*v for a,v in p.items() if c*v}
def mul(p,q):
    d={}
    for a,c in p.items():
        for b,e in q.items():
            z=tuple(x+y for x,y in zip(a,b));d[z]=d.get(z,F(0))+c*e
    return {a:c for a,c in d.items() if c}
ONE={(0,0,0):F(1)};D={(1,0,0):F(1)};FF={(0,1,0):F(1)};B={(0,0,1):F(1)}
t=F(1,7)
for m in range(7):
    lhs=add(mul(mul(D,add(D,scale(-t,ONE))),add(FF,scale((6-m)*t-1,ONE))),scale(2*t,mul(D,add(ONE,scale(-1,D)))),scale(-1,mul(add(D,scale(t,ONE)),add(mul(D,FF),scale(-1,B)))))
    rhs=add(scale(m+15,D),scale(-7*(m+3),mul(D,D)),scale(-14,mul(D,FF)),scale(7,mul(add(scale(7,D),ONE),B)))
    assert scale(49,lhs)==rhs
    weak=add(scale(15,D),scale(-21,mul(D,D)),scale(-7,mul(D,FF)),scale(7,B))
    difference=mul(D,add(scale(7*m,D),scale(7,FF),scale(-49,B),scale(-m,ONE)))
    assert add(weak,scale(-1,rhs))==difference
# Large negative-neighbor graph identities.
a=add(mul(D,add(ONE,scale(-1,D))),scale(-1,mul(add(D,scale(-t,ONE)),add(scale(F(11,7),ONE),scale(-1,D)))))
assert a==scale(F(1,49),add(scale(11,ONE),scale(-35,D)))
a=add(mul(D,add(ONE,scale(-1,D))),scale(-1,mul(add(D,scale(-t,ONE)),add(scale(F(15,7),ONE),scale(-1,D)))))
assert a==scale(F(3,49),add(scale(5,ONE),scale(-21,D)))
# Exact spectral-box facet and its q-coefficients.
coef=(-37,43,-49,55);values=[]
for a,b,c in product((F(0),t),(t,F(1)),(6*t,F(1))):
    e=(F(1),a+b+c,a*b+a*c+b*c,a*b*c)
    values.append(sum(F(x)*y for x,y in zip(coef,e)))
assert min(values)>=0 and max(values)>0
assert tuple(sum(coef[j]*comb(r,j) for j in range(r+1)) for r in range(4))==(-37,6,0,0)
assert tuple(35*r-49*comb(r,2)-25 for r in range(3))==(-25,10,-4)
# The two additional middle-eigenvalue upper facets used in branch 44.
for coef,upper_top,expected in [
    ((-129,273,-441,637),3*t,(-129,144,-24,4)),
    ((-216,252,-294,343),6*t,(-216,36,-6,1)),
]:
    values=[]
    for a,b,c in product((F(0),t),(t,6*t),(upper_top,F(1))):
        e=(F(1),a+b+c,a*b+a*c+b*c,a*b*c)
        values.append(sum(F(x)*y for x,y in zip(coef,e)))
    assert min(values)>=0 and max(values)>0
    assert tuple(sum(coef[j]*comb(r,j) for j in range(r+1)) for r in range(4))==expected
# New common-vertex threshold for two marked triples meeting once.
D0=F(43,91);x0=F(17,35);y0=F(5,7)
assert F(5,7)-(1-D0)/(7*D0-1)==x0
assert 35*(x0+y0)-98*x0*y0==8
assert 35-98*x0<0 and 35-98*y0<0
D1=F(11,35)
assert F(4,7)-(1-D1)/(7*D1-1)==0
assert add(scale(F(4,7),add(scale(7,D),scale(-1,ONE))),scale(-1,add(ONE,scale(-1,D))))==scale(F(1,7),add(scale(35,D),scale(-11,ONE)))
# Readable positivity decomposition of the exact strict tetrahedral target.
gg=(12,-2,235,-1512);dd=(-6,1,8,15);mm=(432,-72,110,-51);psi=(0,0,2,-19)
assert tuple(54*dd[i]+mm[i]+757*psi[i]+(59 if i==2 else 0)+(16 if i==3 else 0) for i in range(4))==tuple(9*x for x in gg)
coef=(-19,21,-23,25)
values=[]
for a,b,c in product((F(0),t),(F(7,9),F(1)),(6*t,F(1))):
    values.append(coef[0]+coef[1]*(a+b+c)+coef[2]*(a*b+a*c+b*c)+coef[3]*a*b*c)
assert min(values)>=0 and max(values)>0
assert tuple(sum(coef[j]*comb(r,j) for j in range(r+1)) for r in range(4))==(-19,2,0,0)
print('PASS: seven weighted-pivot identities; two negative-neighbor bounds; spectral-box facets and overlap transforms; common-vertex threshold; strict tetrahedral target decomposition.')
