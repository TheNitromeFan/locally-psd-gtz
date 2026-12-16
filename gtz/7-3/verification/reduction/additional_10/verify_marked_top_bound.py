#!/usr/bin/env python3
"""Exact arithmetic audit of the marked top-eigenvalue bound and facets."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb

J=list(combinations(range(7),3));S=set((0,1,2));C=set(range(7))-S
L=(-1,6,-36,216)
expected=(-108,60,-17,4)
for I in J:
    coefficient=-sum(L[len(set(I)&set(T))] for T in combinations(sorted(C),3))
    assert coefficient==expected[len(set(I)&S)]
t=F(1,7);g=F(13,21)
def e(a,b,c):return (F(1),a+b+c,a*b+a*c+b*c,a*b*c)
def evaluate(row,a,b,c):return sum(x*y for x,y in zip(row,e(a,b,c)))
h=(-108,168,-245,343)
assert evaluate(h,t,t,0)==-65
assert evaluate(h,t,t,1)-evaluate(h,t,t,0)==105
# The derivative is bilinear in beta and gamma, so its minimum on their
# rectangle occurs at a corner; all four values are strictly positive.
derivatives=[168-245*(b+c)+343*b*c for b,c in product((0,t),(0,g))]
assert min(derivatives)==F(35,3)
facets=[(-2197,3549,-5733,9261),(-13,21,343,-5831)]
overlap=[(-2197,1352,-832,512),(-13,8,372,-4752)]
assert tuple(7*a+10*b+20*c for a,b,c in zip(
    (-1,6,-36,216),(-3,11,-24,-108),(-108,60,-17,4)))==overlap[0]
for row,want in zip(facets,overlap):
    assert tuple(sum(row[j]*comb(r,j) for j in range(r+1)) for r in range(4))==want
    vals=[evaluate(row,a,b,c) for a,b,c in product((0,t),(0,t),(g,1))]
    assert min(vals)==0 and max(vals)>0
    print('PASS marked spectral facet',want,'corner values',list(map(str,vals)))
print('PASS complement determinant identity and derivative bound 35/3')
