#!/usr/bin/env python3
"""Exact field checks supporting the Petersen-cone product comparison.

Only Python stdlib is needed.  Field elements are pairs (a,b), meaning a+b*sqrt(5).
The finite rational inequalities verified here are the hypotheses of the
entropy-Hessian proof documented in product_inequality_proof.txt.
"""

if not __debug__:
    raise SystemExit("Run this verifier without -O or -OO.")

from fractions import Fraction as Q
from dataclasses import dataclass
from itertools import combinations
from collections import Counter

@dataclass(frozen=True)
class F:
    a: Q = Q(0)
    b: Q = Q(0)
    def __post_init__(self):
        object.__setattr__(self,'a',Q(self.a));object.__setattr__(self,'b',Q(self.b))
    def __add__(self,v):
        v=cast(v);return F(self.a+v.a,self.b+v.b)
    __radd__=__add__
    def __neg__(self):return F(-self.a,-self.b)
    def __sub__(self,v):return self+-cast(v)
    def __rsub__(self,v):return cast(v)+-self
    def __mul__(self,v):
        v=cast(v);return F(self.a*v.a+5*self.b*v.b,self.a*v.b+self.b*v.a)
    __rmul__=__mul__
    def __truediv__(self,v):
        v=cast(v);n=v.a*v.a-5*v.b*v.b
        return self*F(v.a/n,-v.b/n)
    def __rtruediv__(self,v):return cast(v)/self
    def __pow__(self,n):
        if n<0:return (1/self)**(-n)
        r=F(1)
        while n:
            if n&1:r=r*self
            self=self*self;n//=2
        return r
    def sign(self):
        a,b=self.a,self.b
        if not b:return (a>0)-(a<0)
        if not a:return (b>0)-(b<0)
        if (a>0)==(b>0):return 1 if a>0 else -1
        cmp=(a*a>5*b*b)-(a*a<5*b*b)
        return cmp if a>0 else -cmp
    def __lt__(self,v):return (self-cast(v)).sign()<0
    def __le__(self,v):return (self-cast(v)).sign()<=0
    def __gt__(self,v):return (self-cast(v)).sign()>0
    def __ge__(self,v):return (self-cast(v)).sign()>=0
    def __str__(self):return f'({self.a}) + ({self.b}) sqrt(5)'
    def approx(self):return float(self.a)+float(self.b)*5**.5

def cast(v):return v if isinstance(v,F) else F(v)

# A class-vector is (diagonal, Petersen-neighbor, Petersen-nonneighbor).
# R^2=2 I-R+J, RJ=3J, J^2=10J.
def to_basis(v):return [v[0]-v[2],v[1]-v[2],v[2]]
def from_basis(v):return [v[0]+v[2],v[1]+v[2],v[2]]
def mul(v,w):
    a,b,c=to_basis(v);d,e,f=to_basis(w)
    return from_basis([a*d+2*b*e,a*e+b*d-b*e,a*f+c*d+b*e+3*(b*f+c*e)+10*c*f])
def scale(v,c):return [i*c for i in v]
def sub(v,w):return [i-j for i,j in zip(v,w)]
def eigen(v):return [v[0]+3*v[1]+6*v[2],v[0]+v[1]-2*v[2],v[0]-2*v[1]+v[2]]
def from_eigen(v):
    # Solve row sum and the R=1,-2 eigenvalues.
    r,s,t=v;c=(3*r-5*s+2*t)/30;b=c+(s-t)/3;a=s-b+2*c
    return [a,b,c]

def check(label,expr):
    assert expr,label
    print('PASS',label)

def verify_geometry(t,phi):
    triples=list(combinations(range(1,7),3))
    L=[(1,2,3),(1,2,4),(1,3,6),(1,4,5),(1,5,6),(2,3,5),(2,4,6),(2,5,6),(3,4,5),(3,4,6)]
    H=[tuple(i for i in range(1,7) if i not in j) for j in L]
    Lset,Hset=set(L),set(H)
    R=[[int(i!=j and len(set(L[i])&set(L[j]))==2) for j in range(10)] for i in range(10)]
    check('Petersen degrees',all(sum(row)==3 for row in R))
    check('Petersen R^2=2I-R+J',all(sum(R[i][k]*R[k][j] for k in range(10))==2*int(i==j)-R[i][j]+1 for i in range(10) for j in range(10)))
    check('complement-matched block entries',all(
        len(set(H[i])&set(L[j]))==(0 if i==j else (1 if R[i][j] else 2)) and
        len(set(L[i])&set(L[j]))==(3 if i==j else (2 if R[i][j] else 1))
        for i in range(10) for j in range(10)))
    tau=F(-9,4)
    gp=[tau**j for j in range(4)]
    check('GT=11200I',all(sum((gp[len(set(i)&set(k))]*t[len(set(k)&set(j))] for k in triples),F())==F(11200*int(i==j)) for i in triples for j in triples))
    check('all inverse-map coefficients positive',all(v>0 for v in t))
    V=[[0,1,phi],[0,-1,phi],[1,phi,0],[-1,phi,0],[phi,0,1],[phi,0,-1]]
    V=[[cast(v) for v in row] for row in V]
    def determinant(rows):
        a,b,c=rows
        return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    pl={j:determinant([V[i-1] for i in j]) for j in triples}
    def oriented(j):
        parity=sum(j[i]>j[k] for i in range(3) for k in range(i+1,3))%2
        return pl[tuple(sorted(j))]*(-1 if parity else 1)
    check('all witness minors nonzero',all(v.sign()!=0 for v in pl.values()))
    check('two witness square levels with ratio phi^2',all(pl[j]**2==pl[L[0]]**2 for j in L) and all(pl[j]**2==phi**2*pl[L[0]]**2 for j in H))
    left,ll,lh=Counter(),Counter(),Counter()
    count=0
    for i in range(1,7):
        for a,b,c,d in combinations([j for j in range(1,7) if j!=i],4):
            pairs=[((i,a,b),(i,c,d)),((i,a,c),(i,b,d)),((i,a,d),(i,b,c))]
            terms=[oriented(u)*oriented(v)*(1 if k!=1 else -1) for k,(u,v) in enumerate(pairs)]
            assert sum(terms,F())==F()
            signs=[v.sign() for v in terms]
            dom=[k for k in range(3) if signs[k]!=signs[(k+1)%3] and signs[k]!=signs[(k+2)%3]]
            assert len(dom)==1
            kinds=[]
            for k,(u,v) in enumerate(pairs):
                uv=[tuple(sorted(u)),tuple(sorted(v))]
                kind=''.join(sorted('H' if j in Hset else 'L' for j in uv))
                if k==dom[0]:
                    assert kind=='HH';left.update(uv)
                else:
                    assert kind in ('LL','HL')
                    (ll if kind=='LL' else lh).update(uv);kinds.append(kind)
            assert sorted(kinds)==['HL','LL']
            count+=1
    check('30 sign-resolved HH=LL+LH relations',count==30)
    check('H incidence 6 on left',set(left)==Hset and all(v==6 for v in left.values()))
    check('L incidence 6 in LL',set(ll)==Lset and all(v==6 for v in ll.values()))
    check('each coordinate incidence 3 in LH',set(lh)==set(triples) and all(v==3 for v in lh.values()))

def main():
    phi=F(Q(1,2),Q(1,2));c=1/phi**2
    t=[F(5816,2601),F(436,195),F(96,43),F(36,17)]
    verify_geometry(t,phi)
    a=t[0]+3*t[1]+6*t[2];d=t[3]+3*t[2]+6*t[1]
    E=scale([t[0],t[1],t[2]],1/a)
    D=scale([t[3],t[2],t[1]],1/d)
    B=from_eigen([u/v for u,v in zip(eigen(D),eigen(E))])
    BF=mul(B,D);M=sub(scale(E,1/c),scale(BF,c))
    check('a/d=phi^2',a/d==phi**2)
    check('E and F are stochastic',eigen(E)[0]==F(1) and eigen(D)[0]==F(1))
    check('BE=F',mul(B,E)==D)
    check('E has positive eigenvalues',all(v>0 for v in eigen(E)))
    check('B has unit row and column sums',eigen(B)[0]==F(1))
    for label,V,lo,hi in [('E',E,Q(1,100),Q(4,5)),('F',D,Q(1,100),Q(3,20)),('BF',BF,Q(1,100),Q(3,20))]:
        for j,v in enumerate(V):check(f'{label}[{j}] in ({lo},{hi})',lo<v<hi)
    check('-1/700<Bdiag<0',-Q(1,700)<B[0]<0)
    check('7/1000<Badj<1/100',Q(7,1000)<B[1]<Q(1,100))
    check('4/25<Bnonadj<1/6',Q(4,25)<B[2]<Q(1,6))
    check('Mdiag>19/10',M[0]>Q(19,10))
    check('Madj>1/10',M[1]>Q(1,10))
    check('-1/1000<Mnonadj<0',-Q(1,1000)<M[2]<0)
    check('Fisher pair weight margin',3*Q(4,25)**2-2*Q(1,700)*Q(1,6)*15==Q(1219,17500))
    check('monotonicity margin',Q(19,10)+3*Q(1,10)-80*6*Q(1,1000)==Q(43,25))
    for label,V in [('E',E),('F',D),('B',B),('BF',BF),('M',M)]:
        print(label)
        for v in V:print(' ',v)
    print('All exact Q(sqrt(5)) checks passed.')

if __name__=='__main__':main()
