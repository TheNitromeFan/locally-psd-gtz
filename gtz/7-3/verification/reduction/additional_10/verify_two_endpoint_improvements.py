#!/usr/bin/env python3
"""Exact arithmetic audit of two_endpoint_improvements.md; standard library only."""
from fractions import Fraction as Q
from itertools import product
import math

# Sparse polynomials in the variables dminus,dplus,C,P,M,c. Laurent terms
# in c are allowed for the auxiliary a=7/c-4.
NV=6
ZERO=(0,)*NV
def con(v):
    v=Q(v)
    return {ZERO:v} if v else {}
def var(i):
    e=list(ZERO); e[i]=1
    return {tuple(e):Q(1)}
def add(*ps):
    out={}
    for p in ps:
        for e,v in p.items(): out[e]=out.get(e,Q(0))+v
    return {e:v for e,v in out.items() if v}
def scale(p,v): return {e:w*Q(v) for e,w in p.items() if w*Q(v)}
def mul(*ps):
    out=con(1)
    for p in ps:
        nxt={}
        for e,v in out.items():
            for f,w in p.items():
                ef=tuple(a+b for a,b in zip(e,f))
                nxt[ef]=nxt.get(ef,Q(0))+v*w
        out={e:v for e,v in nxt.items() if v}
    return out
dm,dp,C,P,M,c=[var(i) for i in range(NV)]
cinv={tuple(-1 if i==5 else 0 for i in range(NV)):Q(1)}
Pinv={tuple(-1 if i==3 else 0 for i in range(NV)):Q(1)}
Minv={tuple(-1 if i==4 else 0 for i in range(NV)):Q(1)}
a=add(scale(cinv,7),con(-4))
b=add(con(21),scale(c,-6))

# H at the positive endpoint pivoting the negative-extreme row, and vice versa.
Hm=add(mul(add(scale(dm,7),scale(c,-1)),C),
       mul(add(mul(scale(dm,7),a),scale(b,-1)),P),
       mul(add(scale(dm,21),scale(c,-1)),M))
Hp=add(mul(add(scale(dp,7),scale(c,-1)),C),
       scale(mul(add(mul(scale(dp,7),a),scale(b,-1)),M),-1),
       scale(mul(add(scale(dp,21),scale(c,-1)),P),-1))

# Check each H against the original pivot margin, not just their difference.
alpham=scale(mul(add(P,M),Pinv),Q(1,7))
sm=add(con(1),scale(mul(C,Pinv),Q(-1,7)))
marginm=add(mul(add(scale(dm,7),scale(c,-1)),
                add(con(1),scale(mul(c,sm),-1))),
            mul(c,add(scale(dm,21),scale(c,-1)),alpham),scale(c,-2))
assert add(marginm,scale(mul(c,Pinv,Hm),Q(-1,7)))=={}
alphap=scale(mul(add(P,M),Minv),Q(1,7))
sp=add(con(1),scale(mul(C,Minv),Q(1,7)))
marginp=add(mul(add(scale(dp,7),scale(c,-1)),
                add(con(1),scale(mul(c,sp),-1))),
            mul(c,add(scale(dp,21),scale(c,-1)),alphap),scale(c,-2))
assert add(marginp,scale(mul(c,Minv,Hp),Q(1,7)))=={}
expected=add(
    mul(scale(add(dm,scale(dp,-1)),7),C),
    mul(add(scale(add(mul(a,dm),scale(dp,3)),7),scale(add(b,c),-1)),P),
    mul(add(scale(add(scale(dm,3),mul(a,dp)),7),scale(add(b,c),-1)),M))
assert add(Hm,scale(Hp,-1),scale(expected,-1))=={}

# Numerator identity for m(c)-3c/(7+3c).
# (21-5c)(7+3c)-21(7-c)=c(49-15c).
lhs=add(mul(add(con(21),scale(c,-5)),add(con(7),scale(c,3))),
        scale(add(con(7),scale(c,-1)),-21))
rhs=mul(c,add(con(49),scale(c,-15)))
assert add(lhs,scale(rhs,-1))=={}

# Exact discrete variance constant, all 128 vertices of the seven-cube.
mx=Q(0)
for bits in product((0,1),repeat=7):
    mean=Q(sum(bits),7)
    variance=sum((Q(v)-mean)**2 for v in bits)
    mx=max(mx,variance)
assert mx==Q(12,7)

# Centered coefficient-vector norm identity in z.
for z in [Q(-56,19),Q(-2),Q(0),Q(7,3),Q(31,7)]:
    vec=[3+z,3-z]+[Q(0)]*5
    assert sum((v-Q(6,7))**2 for v in vec)==Q(90,7)+2*z*z

# Strong rational variance threshold and homogeneous coefficients.
v=Q(1,159)
gap=Q(4,49)-Q(90,7)*v-Q(56,3)*v*v
assert gap==Q(118,3716307)>0
assert Q(9,7)+v==Q(1438,1113)
assert Q(1372,49)==28
assert Q(945,7)==135
assert Q(7,6)*(Q(3,7)-Q(8,21))**2==Q(1,378)

# Endpoint support constants from intersections of the corresponding lines.
xx=Q(4,19)
assert -14*xx==5*xx-4==Q(-56,19)>-3
xx=Q(5,6)
assert 14*(1-xx)==4*xx-1==Q(7,3)<3

# Exact root brackets: new b solves11b^2-10b+1=0.
f=lambda v:11*v*v-10*v+1
assert f(Q(114,1000))>0>f(Q(115,1000))
old=lambda v:228*v**3+v*v-12*v+1
assert old(Q(108,1000))>0>old(Q(109,1000))

# In Q[b]/(11b^2-10b+1), delta(c)=1-6b with c=7b.
# Cross-multiplied identity is 49-490b+539b^2 =49(11b^2-10b+1).
assert (Q(49),Q(-490),Q(539))==tuple(49*v for v in (1,-10,11))

print('PASS: endpoint identities, variance constant, exact thresholds and conversions')
print('new min-leverage sufficient threshold = 8/21')
print('new necessary variance = sum(d_i-3/7)^2 > 1/159')
print('new universal lower bound = (5-sqrt(14))/11 =', (5-math.sqrt(14))/11)
