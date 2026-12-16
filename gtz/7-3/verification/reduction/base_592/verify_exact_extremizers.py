#!/usr/bin/env python3
"""Exact sharpness examples for real GTZ(7,3), using standard-library arithmetic.

The five-direction example is represented over Q(sqrt(2),sqrt(15)).
All thirty-five shifted triple determinants are nonpositive, and nineteen
triples have positive-semidefinite shifted blocks, hence minimum eigenvalue1/7.
The universal simplex-blowup construction is checked by its rank-one formula.
"""
from fractions import Fraction as F
from itertools import combinations,permutations
from math import prod
from pathlib import Path
import json


ZERO=(F(0),)*4
ONE=(F(1),F(0),F(0),F(0))


def q(a=0,b=0,c=0,d=0,den=1):return tuple(F(x,den) for x in(a,b,c,d))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(x,s):return tuple(a*s for a in x)
def multiply(x,y):
    out=[F(0)]*4
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            shared=i&j;out[i^j]+=a*b*(2 if shared&1 else 1)*(15 if shared&2 else 1)
    return tuple(out)
def summation(xs):
    out=ZERO
    for x in xs:out=add(out,x)
    return out
def determinant(A):
    n=len(A);out=ZERO
    for p in permutations(range(n)):
        x=scale(ONE,(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
        for i,j in enumerate(p):x=multiply(x,A[i][j])
        out=add(out,x)
    return out
def rational(x):
    if any(x[1:]):raise ArithmeticError('Expected rational invariant')
    return x[0]
def principal(A,S):return [[A[i][j] for j in S] for i in S]


def five_direction_projection():
    r=lambda a:q(a,den=259)
    s2=lambda a:q(0,a,den=259)
    s15=lambda a:q(0,0,a,den=259)
    s30=lambda a:q(0,0,0,a,den=259)
    return [
        [r(87),r(87),s15(-17),s2(-15),s30(6),s2(15),s30(-6)],
        [r(87),r(87),s15(-17),s2(-15),s30(6),s2(15),s30(-6)],
        [s15(-17),s15(-17),r(157),s30(-6),s2(36),s30(6),s2(-36)],
        [s2(-15),s2(-15),s30(-6),r(157),s15(-11),r(102),s15(11)],
        [s30(6),s30(6),s2(36),s15(-11),r(66),s15(11),r(-66)],
        [s2(15),s2(15),s30(6),r(102),s15(11),r(157),s15(-11)],
        [s30(-6),s30(-6),s2(-36),s15(11),r(-66),s15(-11),r(66)],
    ]


def verify_five_direction():
    P=five_direction_projection();t=F(1,7)
    for i in range(7):
        for j in range(7):
            if P[i][j]!=P[j][i] or summation(multiply(P[i][k],P[k][j]) for k in range(7))!=P[i][j]:
                raise ArithmeticError('Symmetric projection failed')
    if sum(rational(P[i][i]) for i in range(7))!=3:raise ArithmeticError('Rank/trace failed')
    shifted=[];good=[];singular=[];char=[]
    for S in combinations(range(7),3):
        A=principal(P,S);B=[[add(x,q(-t if i==j else 0)) for j,x in enumerate(row)] for i,row in enumerate(A)]
        det=rational(determinant(B));shifted.append(det)
        if det>0:raise ArithmeticError('A shifted determinant is positive')
        if all(rational(determinant(principal(B,R)))>=0 for r in(1,2,3) for R in combinations(range(3),r)):good.append(S)
        e1=sum(rational(A[i][i]) for i in range(3));e2=sum(rational(determinant(principal(A,R))) for R in combinations(range(3),2));e3=rational(determinant(A))
        if not e3:singular.append(S)
        char.append([S,str(e1),str(e2),str(e3),str(det)])
    if len(good)!=19 or sum(x<0 for x in shifted)!=16:raise ArithmeticError('Triple spectrum count failed')
    groups=[];unused=set(range(7))
    while unused:
        i=min(unused);g=[j for j in sorted(unused) if rational(determinant(principal(P,(i,j))))==0]
        groups.append(g);unused.difference_update(g)
    if sorted(map(len,groups))!=[1,1,1,2,2]:raise ArithmeticError('Projective direction count failed')
    cols=(0,2,3);gramdet=rational(determinant(principal(P,cols)))
    if gramdet<=0:raise ArithmeticError('Raw frame is not full rank')
    print('PASS five-direction projector: exact maximum least triple eigenvalue=1/7')
    print('PASS all35 shifted determinants nonpositive:19zero,16negative; good triples19')
    print('PASS raw frame W=P[:,(0,2,3)] has Gram determinant',gramdet)
    return {'status':'PASS','field_basis':['1','sqrt2','sqrt15','sqrt30'],'projection':[[[str(c) for c in x] for x in row] for row in P],'raw_frame_columns':list(cols),'raw_frame_gram_determinant':str(gramdet),'good_triples':[list(S) for S in good],'singular_triples':[list(S) for S in singular],'characteristic_data':char}


def verify_simplex(n,k,multiplicities):
    m=multiplicities
    if len(m)!=k+1 or min(m)<=0 or sum(m)!=n:raise ArithmeticError('Multiplicity composition')
    a2=[F(n-mi,n*k) for mi in m]
    if sum(a2)!=1:raise ArithmeticError('Collapsed projection normal')
    counts=0
    for chosen in combinations(range(k+1),k):
        diagonal=[F(1,m[i])-F(1,n) for i in chosen]
        b2=[a2[i]/m[i] for i in chosen]
        if min(diagonal)<=0 or sum(b/d for b,d in zip(b2,diagonal))!=1:raise ArithmeticError('Rank-one PSD equality')
        counts+=prod(m[i] for i in chosen)
    return {'n':n,'k':k,'multiplicities':m,'good_bases':counts,'leverage_by_group':[str((1-a)/mi) for a,mi in zip(a2,m)],'sharp_value':str(F(1,n))}


def verify_axis_example(n):
    """m=n-4 rows(a,0,0), followed by(b,+/-1/sqrt2,0),(b,0,+/-1/sqrt2)."""
    if n<5:raise ArithmeticError('Axis family needs n>=5')
    m=n-4;t=F(1,n);a2=F(n-1,n*(n-3));b2=F(n-2,2*n*(n-3))
    if m*a2+4*b2!=1:raise ArithmeticError('Axis isometry')
    # Three outer rows have one eigenvalue1 and a two-dimensional block.
    if t*t-(3*b2+F(1,2))*t+b2:raise ArithmeticError('Three outer rows eigenvalue')
    outer_other=3*b2+F(1,2)-t
    # One axial row and one row from each outer axis have eigenvalue1/2.
    if t*t-(a2+2*b2+F(1,2))*t+a2/2:raise ArithmeticError('One axial row eigenvalue')
    mixed_other=a2+2*b2+F(1,2)-t
    if min(outer_other,mixed_other,F(1,2))<t:raise ArithmeticError('Least eigenvalue ordering')
    return {'n':n,'multiplicities':[m,1,1,1,1],'a_squared':str(a2),'b_squared':str(b2),'three_outer_spectrum':[str(t),str(outer_other),'1'],'mixed_spectrum':[str(t),'1/2',str(mixed_other)],'good_bases':4*(n-3),'sharp_value':str(t)}


def verify():
    report=verify_five_direction();report['simplex_blowups']=[verify_simplex(7,3,m) for m in((4,1,1,1),(3,2,1,1),(2,2,2,1))]
    print('PASS three simplex blowup types:',[(x['multiplicities'],x['good_bases']) for x in report['simplex_blowups']])
    report['eight_rank3_simplex']=[verify_simplex(8,3,m) for m in((5,1,1,1),(4,2,1,1),(3,3,1,1),(3,2,2,1),(2,2,2,2))]
    report['eight_rank4_simplex']=[verify_simplex(8,4,m) for m in((4,1,1,1,1),(3,2,1,1,1),(2,2,2,1,1))]
    report['five_direction_axis_family']=[verify_axis_example(n) for n in(5,6,7,8)]
    print('PASS exact1/8 sharpness for all simplex blowup types in ranks3and4')
    print('PASS five-direction axis family in row counts5,6,7,8')
    return report


if __name__=='__main__':
    report=verify();Path(__file__).with_name('exact_extremizers.json').write_text(json.dumps(report,indent=2))
