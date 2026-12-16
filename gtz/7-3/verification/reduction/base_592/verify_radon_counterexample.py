#!/usr/bin/env python3
"""Exact counterexample to selecting only the five unmixed Radon triples.

This is NOT a counterexample to GTZ. It shows that the 3+4 sign partition
of the unique outer-product dependence need not contain a good triple
entirely within either part. Every computation uses integer arithmetic.
"""
from itertools import combinations
from math import gcd
from functools import reduce
from pathlib import Path
import json


def det(A):
    A=[list(row) for row in A];n=len(A);previous=1;sign=1
    for k in range(n-1):
        if not A[k][k]:
            p=next((j for j in range(k+1,n) if A[j][k]),None)
            if p is None:return 0
            A[k],A[p]=A[p],A[k];sign=-sign
        pivot=A[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                value=A[i][j]*pivot-A[i][k]*A[k][j]
                if value%previous:raise ArithmeticError('Bareiss divisibility')
                A[i][j]=value//previous
        for i in range(k+1,n):A[i][k]=0
        previous=pivot
    return sign*A[-1][-1]


def gram(B):return [[sum(row[i]*row[j] for row in B) for j in range(3)] for i in range(3)]
def principals(M):return [(S,det([[M[i][j] for j in S] for i in S])) for r in range(1,4) for S in combinations(range(3),r)]


def verify():
    B=[[-3,1,-2],[0,2,3],[1,1,-3],[0,3,-1],[-1,1,-1],[-1,3,-1],[-1,2,-2]]
    V=[[x*x,y*y,z*z,x*y,x*z,y*z] for x,y,z in B]
    c=[(-1)**i*det(V[:i]+V[i+1:]) for i in range(7)]
    divisor=reduce(gcd,c);c=[x//divisor for x in c]
    if c[0]<0:c=[-x for x in c]
    if c!=[528,-32,-55,-724,-6908,847,1364]:raise ArithmeticError('Exact dependence')
    if any(sum(c[i]*V[i][j] for i in range(7)) for j in range(6)):raise ArithmeticError('Dependence equation')
    J=list(combinations(range(7),3))
    if not all(det([B[i] for i in S]) for S in J):raise ArithmeticError('Full-spark condition')
    A=tuple(i for i,x in enumerate(c) if x>0);C=tuple(i for i,x in enumerate(c) if x<0)
    if A!=(0,5,6) or C!=(1,2,3,4):raise ArithmeticError('Radon sign partition')
    natural=[A]+list(combinations(C,3));G=gram(B)
    if det(G)!=7476:raise ArithmeticError('Frame rank')
    good=[];bad=[]
    witness_vectors={(0,5,6):(7,0,-8),(1,2,3):(1,0,0),(1,2,4):(8,-1,0),(1,3,4):(1,0,0),(2,3,4):(8,-1,0)}
    for S in J:
        H=gram([B[i] for i in S]);M=[[7*H[i][j]-G[i][j] for j in range(3)] for i in range(3)]
        if min(x for R,x in principals(M))>=0:good.append(S)
        if S in natural:
            v=witness_vectors[S];value=sum(v[i]*M[i][j]*v[j] for i in range(3) for j in range(3))
            if value>=0:raise ArithmeticError('Unmixed triple did not fail')
            bad.append({'triple':[i+1 for i in S],'vector':v,'quadratic_value':value,'shifted_matrix':M})
    if good!=[(0,1,2),(0,1,3),(0,1,5),(0,2,3),(0,2,5)]:raise ArithmeticError('Good mixed triples')
    print('PASS full-spark integer frame and unique outer-product dependence',c)
    print('PASS all five unmixed Radon triples fail; negative quadratic forms:',[x['quadratic_value'] for x in bad])
    print('PASS exactly five mixed triples are good:',[tuple(i+1 for i in S) for S in good])
    return {'status':'PASS','frame':B,'gram':G,'gram_determinant':det(G),'dependence':c,'radon_parts':[[i+1 for i in A],[i+1 for i in C]],'failed_unmixed_triples':bad,'good_triples':[[i+1 for i in S] for S in good]}


if __name__=='__main__':Path(__file__).with_name('radon_counterexample.json').write_text(json.dumps(verify(),indent=2))
