#!/usr/bin/env python3
"""Verify the conic determinant identity in 18 independent real variables.

Only integer polynomial arithmetic and the Python standard library are used.
For X rows (x_i,y_i,z_i), and p_ijk=det X[{i,j,k},:], verifies
 det[(x_i²,y_i²,z_i²,x_i y_i,x_i z_i,y_i z_i)]
 =p124*p135*p236*p456-p123*p145*p246*p356.
Also verifies that Hodge complementation changes the sign of this quartic.
"""
from itertools import permutations
from collections import defaultdict

def sign(perm):
    return -1 if sum(perm[i]>perm[j] for i in range(len(perm)) for j in range(i+1,len(perm)))%2 else 1

def multiply(a,b):
    out=defaultdict(int)
    for m,c in a.items():
        for n,d in b.items():out[tuple(sorted(m+n))]+=c*d
    return {m:c for m,c in out.items() if c}

def minor(rows):
    out={}
    for perm in permutations(range(3)):
        m=tuple(3*(row-1)+j for row,j in zip(rows,perm))
        out[tuple(sorted(m))]=sign(perm)
    return out

def four_minors(factors):
    out={():1}
    for factor in factors:out=multiply(out,minor(factor))
    return out

def verify():
    quadratic_columns=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
    lhs=defaultdict(int)
    for perm in permutations(range(6)):
        m=[]
        for row,column in enumerate(perm):m.extend(3*row+j for j in quadratic_columns[column])
        lhs[tuple(sorted(m))]+=sign(perm)
    plus=((1,2,4),(1,3,5),(2,3,6),(4,5,6))
    minus=((1,2,3),(1,4,5),(2,4,6),(3,5,6))
    rhs=defaultdict(int,four_minors(plus))
    for m,c in four_minors(minus).items():rhs[m]-=c
    lhs={m:c for m,c in lhs.items() if c};rhs={m:c for m,c in rhs.items() if c}
    if lhs!=rhs:raise ValueError('Conic determinant identity failed')
    polynomial={tuple(sorted(plus)):1,tuple(sorted(minus)):-1}
    transformed=defaultdict(int)
    for factors,c in polynomial.items():
        image=[]
        for I in factors:
            J=tuple(i for i in range(1,7) if i not in I)
            c*=sign(I+J);image.append(J)
        transformed[tuple(sorted(image))]+=c
    if dict(transformed)!={m:-c for m,c in polynomial.items()}:raise ValueError('Hodge sign failed')
    print('PASS full18-variable conic identity:',len(lhs),'nonzero degree12 monomials')
    print('PASS Hodge complementation D(*p)=-D(p)')
    return {'status':'PASS','monomials':len(lhs),'degree_in_frame_entries':12,'degree_in_Plucker_coordinates':4}

if __name__=='__main__':print(verify())
