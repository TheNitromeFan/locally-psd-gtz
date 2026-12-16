#!/usr/bin/env python3
"""Exact limitation of the two-endpoint weighted-pivot transfer strategy.

This is not a GTZ counterexample. Both outer-product dependence endpoints
produce weighted six-row isometries for which every direct rank-two pivot
fails its sufficient test. The same is true after weighted complement duality.
All computations use rational arithmetic, with no numerical tolerances.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd
from functools import reduce
from pathlib import Path
import json


def determinant(A):
    A=[[F(v) for v in row] for row in A];out=F(1);n=len(A)
    for k in range(n):
        pivot=next((j for j in range(k,n) if A[j][k]),None)
        if pivot is None:return F(0)
        if pivot!=k:A[k],A[pivot]=A[pivot],A[k];out=-out
        value=A[k][k];out*=value
        for j in range(k,n):A[k][j]/=value
        for i in range(k+1,n):
            value=A[i][k]
            for j in range(k,n):A[i][j]-=value*A[k][j]
    return out


def inverse(A):
    n=len(A);M=[[F(v) for v in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for k in range(n):
        p=next((i for i in range(k,n) if M[i][k]),None)
        if p is None:raise ArithmeticError('Singular matrix')
        M[k],M[p]=M[p],M[k];v=M[k][k];M[k]=[x/v for x in M[k]]
        for i in range(n):
            if i==k:continue
            v=M[i][k];M[i]=[a-v*b for a,b in zip(M[i],M[k])]
    return [row[n:] for row in M]


def gram(B,w=None):
    if w is None:w=[F(1)]*len(B)
    return [[sum(a*row[i]*row[j] for a,row in zip(w,B)) for j in range(3)] for i in range(3)]
def quadratic(v,M):return sum(v[i]*M[i][j]*v[j] for i in range(3) for j in range(3))
def bilinear(v,M,w):return sum(v[i]*M[i][j]*w[j] for i in range(3) for j in range(3))


def pivot_margins(weights,diagonal):
    s=sum(weights);out=[]
    for w,d in zip(weights,diagonal):
        out.append(None if d<=w else 1-(s-w+2*w*(1-d)/(d-w)))
    if any(x is not None and x>=0 for x in out):raise ArithmeticError('A weighted pivot actually succeeds')
    return out


def verify_optimal_pair_majorant_failure(weights,diagonal,entry_squares):
    """Certifies failure even after optimizing all two-row diagonal majorants."""
    s=sum(weights);records=[]
    for i,(w,d) in enumerate(zip(weights,diagonal)):
        if d<=w:records.append({'row':i,'reason':'pivot diagonal nonpositive'});continue
        b2=[entry_squares[i][j]/d for j in range(6) if j!=i];T=1-d;a=max(b2)
        if sum(b2)!=T:raise ArithmeticError('Projection parallel energy')
        if a<=T/2:
            if s-w+2*w*T/(d-w)<=1:raise ArithmeticError('Balanced improved pivot succeeds')
            records.append({'row':i,'reason':'balanced, ordinary factor two is optimal'})
        else:
            # Need L < 2sqrt(a(T-a)); both sides are compared exactly.
            L=(1-s+w)*(d-w)/w-T
            if L>=0 and L*L>=4*a*(T-a):raise ArithmeticError('Unbalanced improved pivot succeeds')
            records.append({'row':i,'reason':'strict rational comparison with optimized radical','L':str(L),'four_a_rest':str(4*a*(T-a))})
    return records


def verify():
    B=[[1,1,-3],[3,-1,-3],[-1,2,3],[1,-3,-2],[3,1,1],[0,-3,-1],[-3,-2,1]]
    J=list(combinations(range(7),3))
    if not all(determinant([B[i] for i in S]) for S in J):raise ArithmeticError('Full spark')
    V=[[x*x,y*y,z*z,x*y,x*z,y*z] for x,y,z in B]
    c=[(-1)**i*determinant(V[:i]+V[i+1:]) for i in range(7)]
    if not all(c):raise ArithmeticError('Generic unique dependence')
    if not all(x.denominator==1 for x in c):raise ArithmeticError('Integral cofactors')
    c=[int(x) for x in c];g=reduce(gcd,c);c=[x//g for x in c]
    if any(sum(c[i]*V[i][j] for i in range(7)) for j in range(6)):raise ArithmeticError('Dependence')
    G=gram(B);Gi=inverse(G);d=[quadratic(row,Gi) for row in B]
    if not all(F(1,7)<x<F(5,7) for x in d):raise ArithmeticError('Interior leverage strip')
    endpoints=[]
    for extreme in(min(c),max(c)):
        alpha=[F(1,7)*(1-F(x,extreme)) for x in c];keep=[i for i,w in enumerate(alpha) if w]
        if len(keep)!=6 or any(w<0 for w in alpha):raise ArithmeticError('Positive endpoint support')
        w=[alpha[i] for i in keep];C=[B[i] for i in keep]
        if gram(C,w)!=[[v/7 for v in row] for row in G]:raise ArithmeticError('Weighted isotropy')
        ds=[7*alpha[i]*d[i] for i in keep];direct=pivot_margins(w,ds)
        direct_squares=[[49*wi*wj*bilinear(bi,Gi,bj)**2 for wj,bj in zip(w,C)] for wi,bi in zip(w,C)]
        direct_optimized=verify_optimal_pair_majorant_failure(w,ds,direct_squares)
        if not all(0<x<1 for x in w):raise ArithmeticError('Complement dual weights')
        # The dual frame's orthogonal complement is spanned by
        # diag(sqrt(1-w_i)) C, giving a rational leverage formula.
        K=gram(C,[1-x for x in w]);Ki=inverse(K)
        dd=[1-(1-a)*quadratic(row,Ki) for a,row in zip(w,C)];dual=pivot_margins(w,dd)
        dual_squares=[[(dd[i]**2 if i==j else (1-w[i])*(1-w[j])*bilinear(C[i],Ki,C[j])**2) for j in range(6)] for i in range(6)]
        dual_optimized=verify_optimal_pair_majorant_failure(w,dd,dual_squares)
        endpoints.append({'deleted_row':next(i+1 for i,x in enumerate(alpha) if not x),'weights':[str(x) for x in w],'sum_weights':str(sum(w)),'direct_leverage':[str(x) for x in ds],'dual_leverage':[str(x) for x in dd],'direct_margins':[None if x is None else str(x) for x in direct],'dual_margins':[None if x is None else str(x) for x in dual],'direct_optimal_majorant_failures':direct_optimized,'dual_optimal_majorant_failures':dual_optimized})
    good=[]
    for S in J:
        A=gram([B[i] for i in S]);M=[[7*A[i][j]-G[i][j] for j in range(3)] for i in range(3)]
        if all(determinant([[M[i][j] for j in T] for i in T])>=0 for r in(1,2,3) for T in combinations(range(3),r)):good.append([i+1 for i in S])
    if not good:raise ArithmeticError('This should not be a GTZ counterexample')
    print('PASS exact full-spark frame, unique dependence, and interior leverage strip')
    print('PASS both endpoints fail every direct and weighted-dual pivot test')
    print('PASS the optimized pair-diagonal majorant does not repair any of these pivots')
    print('PASS original frame has',len(good),'good triples')
    return {'status':'PASS','frame':B,'dependence':c,'leverage':[str(x) for x in d],'endpoints':endpoints,'good_triples':good}


if __name__=='__main__':Path(__file__).with_name('two_endpoint_obstruction.json').write_text(json.dumps(verify(),indent=2))
