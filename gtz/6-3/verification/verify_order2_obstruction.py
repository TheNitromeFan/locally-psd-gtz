#!/usr/bin/env python3
"""Exact obstruction to a degree-four SOS refutation of the determinant branch.

Only Python's standard library is used. The system considered is the Plucker
ideal of Gr(3,6), N=sum p_I^2=1, and h_S>0 for all twenty triples, where
h_S=-216 det(U_S^T U_S-I/6)=sum_I (-5)^|I intersection S| p_I^2.

The program constructs a signed-S6-invariant degree-four pseudoexpectation
that annihilates the Plucker ideal, has E(N^2)=1, is nonnegative on every
quadratic square, and is strictly positive on h_S times every nonzero linear
square. It also is positive on all pair products h_S*h_T. This proves that
a standard degree-four SOS/preordering certificate cannot refute even this
restricted determinant-only branch, even after adjoining the necessary
diagonal bounds 5/18<=P_ii<=13/18, triple-trace bounds
5/6<=trace(P[S])<=13/6, and pair bounds45a-72b>=25 and27a-72b>=7
where a=P_ii+P_jj andb=det(P[{i,j}]). The validity of those additional restrictions for
a GTZ counterexample is proved separately. It is NOT a counterexample to GTZ and
NOT a proof of GTZ. Higher-order relaxations may distinguish the system.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
import json

J=list(combinations(range(6),3))
INDEX={v:i for i,v in enumerate(J)}
DEN=2420
# Oriented monomials, with sorted indices in every triple.
SEEDS=[
    ((0,0,0,0),7),
    ((0,0,1,1),6),
    ((0,0,7,7),6),
    ((0,0,19,19),6),
    ((0,1,5,7),3),
    ((0,1,18,19),2),
    ((0,7,14,18),1),
]

def require(condition,message):
    if not condition: raise ArithmeticError(message)

def parity(monomial):
    answer=0
    for v in monomial:
        for i in J[v]: answer^=1<<i
    return answer

def build_moments():
    table={}
    for sigma in permutations(range(6)):
        images=[];signs=[]
        for triple in J:
            image=[sigma[i] for i in triple]
            signs.append((-1)**sum(image[i]>image[j] for i in range(3) for j in range(i+1,3)))
            images.append(INDEX[tuple(sorted(image))])
        for monomial,value in SEEDS:
            target=tuple(sorted(images[i] for i in monomial));sign=1
            for i in monomial:sign*=signs[i]
            expected=sign*value
            require(target not in table or table[target]==expected,'inconsistent oriented orbit')
            table[target]=expected
    for m in combinations_with_replacement(range(20),4):
        if parity(m)==0:require(m in table,'incomplete parity-zero orbit table')
        else:require(m not in table,'unexpected odd-parity moment')
    return table

def psd_rank(M):
    A=[[Fraction(v) for v in row] for row in M];n=len(A);rank=0
    require(all(A[i][j]==A[j][i] for i in range(n) for j in range(n)),'not symmetric')
    for k in range(n):
        d=A[k][k]
        require(d>=0,'negative exact LDL pivot')
        if d==0:
            require(all(A[k][j]==0 for j in range(k+1,n)),'zero pivot with nonzero row')
            continue
        rank+=1
        for i in range(k+1,n):
            for j in range(i,n):
                A[i][j]-=A[i][k]*A[j][k]/d
                A[j][i]=A[i][j]
    return rank

def plucker_quadrics():
    result=set()
    for a in combinations(range(6),2):
        for b in combinations(range(6),4):
            q=defaultdict(int)
            for ell,v in enumerate(b):
                if v in a:continue
                first=INDEX[tuple(sorted(a+(v,)))];second=INDEX[b[:ell]+b[ell+1:]]
                q[tuple(sorted((first,second)))]+=(-1)**(ell+sum(i>v for i in a))
            q={m:c for m,c in q.items() if c}
            if not q:continue
            if q[min(q)]<0:q={m:-c for m,c in q.items()}
            result.add(tuple(sorted(q.items())))
    return [dict(q) for q in sorted(result)]

def rank_rows(rows):
    basis={}
    for row in rows:
        row={i:Fraction(v) for i,v in row.items() if v}
        while row:
            p=min(row)
            if p not in basis:
                scale=row[p];basis[p]={i:v/scale for i,v in row.items()};break
            scale=row[p]
            for i,v in basis[p].items():row[i]=row.get(i,Fraction(0))-scale*v
            row={i:v for i,v in row.items() if v}
    return len(basis)

def verify():
    moments=build_moments()
    def E(m):return moments.get(tuple(sorted(m)),0)
    quadratic_monomials=list(combinations_with_replacement(range(20),2))
    q_index={m:i for i,m in enumerate(quadratic_monomials)}
    quads=plucker_quadrics()
    for q in quads:
        for m in quadratic_monomials:
            require(sum(c*E(qm+m) for qm,c in q.items())==0,'Plucker ideal moment violation')
    ideal_rank=rank_rows([{q_index[m]:c for m,c in q.items()} for q in quads])
    require(ideal_rank==35,'wrong quadratic ideal rank')
    groups=defaultdict(list)
    for m in quadratic_monomials:groups[parity(m)].append(m)
    total_rank=0
    for basis in groups.values():
        matrix=[[E(a+b) for b in basis] for a in basis]
        total_rank+=psd_rank(matrix)
    require(total_rank==210-ideal_rank,'moment kernel differs from quadratic Plucker ideal')
    require(sum(E((i,i,j,j)) for i in range(20) for j in range(20))==DEN,'normalization fails')
    coefficient_vectors=[]
    for S in J:
        coeff=[(-5)**len(set(I)&set(S)) for I in J]
        coefficient_vectors.append(coeff)
        for i in range(20):
            value=sum(c*E((i,i,j,j)) for j,c in enumerate(coeff))
            require(value==336+coeff[i] and value>0,'localizer positivity fails')
        for i,j in combinations(range(20),2):
            require(sum(c*E((i,j,v,v)) for v,c in enumerate(coeff))==0,'localizer not diagonal')
    determinant_vectors=list(coefficient_vectors)
    for i in range(6):
        coefficient_vectors.append([13 if i not in I else -5 for I in J])
        coefficient_vectors.append([-5 if i not in I else 13 for I in J])
    for S in J:
        coefficient_vectors.append([6*len(set(I)&set(S))-5 for I in J])
        coefficient_vectors.append([13-6*len(set(I)&set(S)) for I in J])
    bound_vector_end=len(coefficient_vectors)
    for pair in combinations(range(6),2):
        for values in [(-25,20,-7),(-7,20,-25)]:
            coefficient_vectors.append([values[len(set(I)&set(pair))] for I in J])
    for coeff in coefficient_vectors[20:bound_vector_end]:
        require(sum(coeff)==80,'bound coefficient sum')
        for i in range(20):
            value=sum(c*E((i,i,j,j)) for j,c in enumerate(coeff))
            require(value==480+coeff[i] and value>0,'additional-bound positivity')
    for coeff in coefficient_vectors[bound_vector_end:]:
        require(sum(coeff)==112,'pair bound coefficient sum')
        for i in range(20):
            value=sum(c*E((i,i,j,j)) for j,c in enumerate(coeff))
            require(value==672+coeff[i] and value>0,'pair-bound positivity')
    pair_values=[]
    for a in coefficient_vectors:
        for b in coefficient_vectors:
            value=6*sum(a)*sum(b)+sum(x*y for x,y in zip(a,b))
            require(value>0,'constraint-product moment fails');pair_values.append(value)
    report={'status':'PASS','normalization_denominator':DEN,'quartic_orbits':7,
        'nonzero_quartic_moments':len(moments),'quadratic_plucker_rank':ideal_rank,
        'moment_rank':total_rank,'quadratic_square_blocks':len(groups),
        'localizer_numerators':[337,331,361,211],
        'constraints_including_diagonal_trace_and_pair_bounds':len(coefficient_vectors),
        'constraint_product_minimum_numerator':min(pair_values),
        'conclusion':'Exact degree-four SOS obstruction for all determinant-negative branch; not a GTZ counterexample.'}
    print(json.dumps(report,indent=2))
    return report

if __name__=='__main__':verify()
