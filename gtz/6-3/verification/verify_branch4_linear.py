#!/usr/bin/env python3
"""Exact linear certificate for canonical GTZ633 branch4.

Put q_I=p_I^2 and N=sum(q_I). For triples S and pairs T let
  D_S = sum_I (-1,5,-25,125)[|I intersect S|] q_I,
  B_T = 6(d_i+d_j)-36 b_ij-N,
  C_T = 30(d_i+d_j)-36 b_ij-25N,
where d_i=sum_{I contains i}q_I and b_ij=sum_{I contains i,j}q_I.

Canonical branch4 has D123,D124>0 and all other D_S<0. Interlacing
and the separately proved diagonal bounds imply B14,B24,C45,C46>0.
The exact identity is
 -5(D456+D356)-4(D346+D345+D256+D156)+5(D123+D124)
 +10(C45+C46+B14+B24)+216(q125+q126+q134+q234)=0.
Every displayed summand is nonnegative in that branch, and the determinant
summands are strictly positive. This is a contradiction. No Plucker ideal
identity or numerical tolerance is used in this finite coefficient check.

The canonical cover and interlacing hypotheses are proved separately.
This is a branch exclusion, not a standalone unrestricted GTZ proof.
"""
from itertools import combinations


def verify():
    triples=list(combinations(range(1,7),3))
    def coeff(S,values):return [values[len(set(S)&set(I))] for I in triples]
    polynomial=[0]*20
    for S,w in [((4,5,6),-5),((3,5,6),-5),((3,4,6),-4),((3,4,5),-4),
                ((2,5,6),-4),((1,5,6),-4),((1,2,3),5),((1,2,4),5)]:
        polynomial=[a+w*b for a,b in zip(polynomial,coeff(S,(-1,5,-25,125)))]
    for T in ((4,5),(4,6)):
        polynomial=[a+10*b for a,b in zip(polynomial,coeff(T,(-25,5,-1)))]
    for T in ((1,4),(2,4)):
        polynomial=[a+10*b for a,b in zip(polynomial,coeff(T,(-1,5,-25)))]
    for I in ((1,2,5),(1,2,6),(1,3,4),(2,3,4)):polynomial[triples.index(I)]+=216
    if polynomial!=[0]*20:raise ArithmeticError('nonzero exact coefficient')
    print('PASS canonical branch4: explicit12-term positive linear identity')
    return {'status':'PASS','representative':4,'degree':2,'positive_premise_terms':12}

if __name__=='__main__':verify()
