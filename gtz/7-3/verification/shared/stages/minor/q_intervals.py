"""Exact interval minors specialized to the fixed identity-row chart.

Identity rows remove determinant terms; these are the same bounds as the
full six-permutation evaluator, including the same outward squared bounds.
"""
from itertools import combinations,permutations
PV=(2,3,4);XR=(0,1,5,6);J=list(combinations(range(7),3))
PERMS=[(p,(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))) for p in permutations(range(3))]
KINDS=[]
for I in J:
    free=tuple(XR.index(r) for r in I if r in XR)
    missing=tuple(c for c in range(3) if PV[c] not in I)
    KINDS.append((free,missing))
def mul(a,b):
    v=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]);return min(v),max(v)
def qbounds(lo,hi,S):
    X=[[(lo[3*r+c],hi[3*r+c]) for c in range(3)] for r in range(4)];ql=[];qh=[];limit=S**6
    for free,columns in KINDS:
        if not free:lower=upper=S**3
        elif len(free)==1:
            lower,upper=X[free[0]][columns[0]];lower*=S*S;upper*=S*S
        elif len(free)==2:
            a,b=free;c,d=columns
            x=mul(X[a][c],X[b][d]);y=mul(X[a][d],X[b][c]);lower=(x[0]-y[1])*S;upper=(x[1]-y[0])*S
        else:
            lower=upper=0
            for p,sign in PERMS:
                a,b=mul(mul(X[free[0]][p[0]],X[free[1]][p[1]]),X[free[2]][p[2]])
                if sign<0:a,b=-b,-a
                lower+=a;upper+=b
        a=lower*lower;b=upper*upper
        ql.append(0 if lower<=0<=upper else min(a,b));qh.append(min(max(a,b),limit))
    return ql,qh
