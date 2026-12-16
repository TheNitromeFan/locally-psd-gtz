#!/usr/bin/env python3
"""An exact rational frame witnessing nonvanishing of the conic quartic.

For W=(e1,e2,e3,e1+e2,e1+e3,e2+e3)^T, det(W^T W)=20 and D(W)=1.
After U=W(W^T W)^(-1/2), every 3x3 minor is divided by sqrt(20).
Consequently D(U)=D(W)/20^2=1/400. Thus D is not identically zero
on the real Stiefel manifold, and its nonvanishing locus is dense.

More directly, for any full-rank V, the polynomial D(V+epsilon W)
has leading coefficient D(W)=1 and degree twelve in epsilon. It has
only finitely many real roots. Normalization multiplies its value by
the positive factor det((V+epsilon W)^T(V+epsilon W))^(-2).
This supplies the exact generic perturbation used in the proof.
"""
from fractions import Fraction
from itertools import combinations,permutations


def determinant(A):
    n=len(A)
    result=0
    for pi in permutations(range(n)):
        value=(-1)**sum(pi[i]>pi[j] for i in range(n) for j in range(i+1,n))
        for i,j in enumerate(pi):value*=A[i][j]
        result+=value
    return result


def verify():
    W=((1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1))
    gram=[[sum(row[i]*row[j] for row in W) for j in range(3)] for i in range(3)]
    gramdet=determinant(gram)
    def p(I):return determinant([W[i-1] for i in I])
    quartic=p((1,2,4))*p((1,3,5))*p((2,3,6))*p((4,5,6))-p((1,2,3))*p((1,4,5))*p((2,4,6))*p((3,5,6))
    veronese=[[x*x,y*y,z*z,x*y,x*z,y*z] for x,y,z in W]
    if gramdet!=20 or quartic!=1 or determinant(veronese)!=1:
        raise ArithmeticError('Nonvanishing frame check failed')
    normalized=Fraction(quartic,gramdet**2)
    if normalized!=Fraction(1,400):raise ArithmeticError('Normalization scaling failed')
    simple_shifted=[]
    for I in combinations(range(6),3):
        H=[[6*sum(W[r][i]*W[r][j] for r in I)-gram[i][j] for j in range(3)] for i in range(3)]
        simple_shifted.append(determinant(H))
    if set(simple_shifted)!={-176,-116,-80,4,16,304}:
        raise ArithmeticError('Simple simultaneous shifted determinant witness failed')
    print('PASS simple direction: all 20 shifted determinant numerators are nonzero')
    print('PASS rational genericity witness: det(W^T W)=20, D(W)=1, D(U)=1/400')
    # A second direction avoids all ordinary and shifted triple determinants
    # simultaneously, as well as the conic quartic.
    V=((-2,2,1),(-2,-2,-2),(-2,-1,1),(-1,-1,1),(-1,0,-2),(-1,-2,1))
    triples=list(combinations(range(6),3))
    G=[[sum(row[i]*row[j] for row in V) for j in range(3)] for i in range(3)]
    minors={I:determinant([V[i] for i in I]) for I in triples}
    shifted={I:determinant([[6*sum(V[r][i]*V[r][j] for r in I)-G[i][j] for j in range(3)] for i in range(3)]) for I in triples}
    D=minors[(0,1,3)]*minors[(0,2,4)]*minors[(1,2,5)]*minors[(3,4,5)]-minors[(0,1,2)]*minors[(0,3,4)]*minors[(1,3,5)]*minors[(2,4,5)]
    if not all(minors.values()) or not all(shifted.values()) or D!=1656 or determinant(G)!=2160:
        raise ArithmeticError('Simultaneous genericity witness failed')
    print('PASS simultaneous direction: all 20 ordinary minors, all 20 shifted determinants, and D are nonzero')
    print('PASS simultaneous direction has det(V^T V)=2160 and D(V)=1656')
    return {'status':'PASS','gram_determinant':gramdet,'raw_D':quartic,'normalized_D':str(normalized),'simultaneous_frame':V,'simultaneous_gram_determinant':determinant(G),'simultaneous_D':D,'minors':list(minors.values()),'shifted_determinants':list(shifted.values())}


if __name__=='__main__':verify()
