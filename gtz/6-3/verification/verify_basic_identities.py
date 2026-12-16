#!/usr/bin/env python3
"""Exact checks for GTZ(6,3) attainment and the shifted spectral tests.

This does NOT prove the universal GTZ lower bound. It proves the sharpness
construction and the finite coefficient identities used in the proof.
Python standard library only. No input files and no numerical tolerance.
"""
from fractions import Fraction as F
from itertools import combinations, permutations


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


class Q5:
    """a + b sqrt(5), exact rational coefficients."""
    def __init__(self, a=0, b=0): self.a, self.b = F(a), F(b)
    @staticmethod
    def lift(x): return x if isinstance(x,Q5) else Q5(x)
    def __add__(self, y):
        y=self.lift(y); return Q5(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return Q5(-self.a,-self.b)
    def __sub__(self,y):return self+-self.lift(y)
    def __rsub__(self,y):return self.lift(y)+-self
    def __mul__(self,y):
        y=self.lift(y); return Q5(self.a*y.a+5*self.b*y.b,self.a*y.b+self.b*y.a)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=self.lift(y); d=y.a*y.a-5*y.b*y.b
        return self*Q5(y.a/d,-y.b/d)
    def __eq__(self,y):
        y=self.lift(y);return self.a==y.a and self.b==y.b
    def __repr__(self):return f'({self.a})+({self.b})sqrt5'


def transpose(A):return list(map(list,zip(*A)))
def mm(A,B):return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]
def identity(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def submatrix(A,S):return [[A[i][j] for j in S] for i in S]
def det(A):
    n=len(A);total=0
    for p in permutations(range(n)):
        inversions=sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        term=(-1)**inversions
        for i,j in enumerate(p):term*=A[i][j]
        total+=term
    return total

def inverse(A):
    n=len(A); M=[[F(x) for x in r]+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        p=next(j for j in range(i,n) if M[j][i])
        M[i],M[p]=M[p],M[i];d=M[i][i];M[i]=[x/d for x in M[i]]
        for j in range(n):
            if j!=i:
                c=M[j][i];M[j]=[a-c*b for a,b in zip(M[j],M[i])]
    return [r[n:] for r in M]

def char_coefficients3(A):
    return (sum(A[i][i] for i in range(3)),
            sum(det(submatrix(A,S)) for S in combinations(range(3),2)),det(A))

def check_attainment():
    P=[]
    for i in range(6):
        row=[]
        for j in range(6):
            if i<3 and j<3:row.append(Q5(F(5,18)))
            elif i>=3 and j>=3:row.append(Q5(F(i==j)-F(5,18)))
            else:row.append(Q5(0,F(-1,18)))
        P.append(row)
    require(mm(P,P)==P,'attainment projection identity')
    require(sum(P[i][i] for i in range(6))==3,'attainment trace')
    spectra={0:[F(1,6),F(1),F(1)],1:[F(1,6),F(5,9),F(1)],
             2:[F(0),F(4,9),F(5,6)],3:[F(0),F(0),F(5,6)]}
    counts={r:0 for r in spectra}
    for S in combinations(range(6),3):
        r=sum(i<3 for i in S);ev=spectra[r];counts[r]+=1
        expected=(sum(ev),sum(ev[i]*ev[j] for i,j in combinations(range(3),2)),ev[0]*ev[1]*ev[2])
        require(char_coefficients3(submatrix(P,S))==expected,'attainment triple characteristic polynomial')
    require(counts=={0:1,1:9,2:9,3:1},'attainment orbit counts')
    require(max(min(v) for v in spectra.values())==F(1,6),'attainment objective')
    print('PASS sharpness example: rank3 projection, all20 triple spectra, objective1/6')



def verify():
    from math import comb
    check_attainment()
    t=F(1,6)
    rows=((-1,1,3,5),(1,-3,5,25),(-1,5,-25,125))
    for r,scale in enumerate((2,12,216),1):
        derived=tuple(scale*sum((-t)**(r-j)*comb(3-j,r-j)*comb(k,j)
                                for j in range(r+1) if j<=k) for k in range(4))
        require(derived==rows[r-1],'shifted elementary-symmetric formula')
    require(tuple(rows[1][r]+rows[1][3-r] for r in range(4))==(26,2,2,26),
            'complementary L2 identity')
    X=[[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,0,1],[0,1,1]]
    def p(I):return det([X[i-1] for i in I])
    D=p((1,2,4))*p((1,3,5))*p((2,3,6))*p((4,5,6))-p((1,2,3))*p((1,4,5))*p((2,4,6))*p((3,5,6))
    require(D!=0,'D is not identically zero on the real Grassmannian')
    print('PASS shifted L1,L2,L3 formulas and complementary L2 identity')
    print('PASS explicit real frame with D nonzero, before orthonormalizing columns')
    return {'status':'PASS','attainment':'1/6','nonzero_D_frame_value':D}


if __name__=='__main__':print(verify())
