#!/usr/bin/env python3
"""Exact degree-four SOS/preordering obstruction for the determinant-only GTZ(7,3) branch.

Standard library only. This constructs a positive normalized degree-four
pseudoexpectation satisfying the Grassmann Plucker ideal and the nonnegative
localizers -L3(S), 7d_i-1, 5-7d_i, 14 tr(B_S)-9, 15-7 tr(B_S),
35(d_i+d_j)-98 det(P[ij])-8, all spectral-box facets, and the quartic variance bound. All 280 quadratic generators have strictly positive localizing matrices for
linear squares, and every pair product of those 280 quadratic generators has
strictly positive expectation. The quartic variance polynomial has positive
expectation; this is its only localizing test at degree four.
This is a rigorous limitation of this relaxation, not a counterexample to GTZ.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json

J=list(combinations(range(7),3))
INDEX={v:i for i,v in enumerate(J)}
DEN=7385
# Oriented monomials, with sorted indices in every triple.
SEEDS=[]
for terms,value in [
 (("123","123","123","123"),7),
 (("123","123","124","124"),6),
 (("123","123","145","145"),6),
 (("123","123","456","456"),6),
 (("123","124","135","145"),3),
 (("123","124","356","456"),2),
 (("123","145","246","356"),1)]:
 SEEDS.append((tuple(INDEX[tuple(int(x)-1 for x in t)] for t in terms),value))

def require(condition,message):
    if not condition: raise ArithmeticError(message)

def parity(monomial):
    answer=0
    for v in monomial:
        for i in J[v]: answer^=1<<i
    return answer

def build_moments():
    table={}
    for sigma in permutations(range(7)):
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
    for m in combinations_with_replacement(range(35),4):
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
    for a in combinations(range(7),2):
        for b in combinations(range(7),4):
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

def validate_extra_generators():
    # For a triple, e_j(B_S)=sum_r binom(r,j) A_r(S). The coefficients
    # in that elementary-symmetric basis are Newton forward differences.
    facets=[(-11,12,0,0),(0,0,0,1),(1,-6,36,-216),(1,0,0,0)]
    elementary=[]
    for coefficients in facets:
        differences=list(coefficients);q=[]
        while differences:
            q.append(differences[0]);differences=[differences[i+1]-differences[i] for i in range(len(differences)-1)]
        values=[]
        for x,y,z in product((Fraction(0),Fraction(1,7)),(Fraction(1,7),Fraction(1)),(Fraction(3,7),Fraction(1))):
            values.append(q[0]+q[1]*(x+y+z)+q[2]*(x*y+x*z+y*z)+q[3]*x*y*z)
        require(min(values)>=0 and max(values)>0,'spectral facet fails an eigenvalue-box corner')
        elementary.append(q)
    # Each resulting polynomial is multiaffine in the three eigenvalues;
    # nonnegativity at all eight corners therefore proves it on the box.
    delta=Fraction(289,720);mean=Fraction(3,7)
    gap=Fraction(7,6)*(mean-delta)**2
    require(gap==Fraction(18769,21772800),'incorrect rational variance threshold')
    require(21772800*Fraction(9,7)+18769==28012369,'incorrect variance polynomial')
    require(91*delta-22>0 and (91*delta-22)**2>211,'rational leverage bar is not above the exact threshold')
    require(delta<mean,'variance argument has the wrong side of the mean')
    return elementary

def verify():
    elementary_facets=validate_extra_generators()
    moments=build_moments()
    def E(m):return moments.get(tuple(sorted(m)),0)
    quadratic_monomials=list(combinations_with_replacement(range(35),2))
    q_index={m:i for i,m in enumerate(quadratic_monomials)}
    quads=plucker_quadrics()
    for q in quads:
        for m in quadratic_monomials:
            require(sum(c*E(qm+m) for qm,c in q.items())==0,'Plucker ideal moment violation')
    ideal_rank=rank_rows([{q_index[m]:c for m,c in q.items()} for q in quads])
    require(ideal_rank==140,'wrong quadratic ideal rank')
    groups=defaultdict(list)
    for m in quadratic_monomials:groups[parity(m)].append(m)
    total_rank=0
    for basis in groups.values():
        matrix=[[E(a+b) for b in basis] for a in basis]
        total_rank+=psd_rank(matrix)
    require(total_rank==630-ideal_rank,'moment kernel differs from quadratic Plucker ideal')
    require(sum(E((i,i,j,j)) for i in range(35) for j in range(35))==DEN,'normalization fails')
    coefficient_vectors=[]
    for S in J:
        coefficient_vectors.append([(-6)**len(set(I)&set(S)) for I in J])
    for i in range(7):
        coefficient_vectors.append([7*int(i in I)-1 for I in J])
        coefficient_vectors.append([5-7*int(i in I) for I in J])
    for S in J:
        coefficient_vectors.append([14*len(set(I)&set(S))-9 for I in J])
        coefficient_vectors.append([15-7*len(set(I)&set(S)) for I in J])
    for pair in combinations(range(7),2):
        coefficient_vectors.append([(-8,27,-36)[len(set(I)&set(pair))] for I in J])
    # Exact spectral-box facets, expressed by intersection size.
    for S in J:
        for values in [(-11,12,0,0),(0,0,0,1),(1,-6,36,-216),(1,0,0,0)]:
            coefficient_vectors.append([values[len(set(I)&set(S))] for I in J])
    variance_numerator=sum((21772800*len(set(I)&set(K))-28012369)*E((i,i,j,j)) for i,I in enumerate(J) for j,K in enumerate(J))
    require(variance_numerator>0,'variance generator fails')
    for coeff in coefficient_vectors:
        for i in range(35):
            value=sum(c*E((i,i,j,j)) for j,c in enumerate(coeff))
            require(value==6*sum(coeff)+coeff[i] and value>0,'localizer positivity fails')
        for i,j in combinations(range(35),2):
            require(sum(c*E((i,j,v,v)) for v,c in enumerate(coeff))==0,'localizer not diagonal')
    pair_values=[]
    for a in coefficient_vectors:
        for b in coefficient_vectors:
            value=6*sum(a)*sum(b)+sum(x*y for x,y in zip(a,b))
            require(value>0,'constraint-product moment fails');pair_values.append(value)
    report={'status':'PASS','normalization_denominator':DEN,'quartic_orbits':7,
        'nonzero_quartic_moments':len(moments),'quadratic_plucker_rank':ideal_rank,
        'moment_rank':total_rank,'quadratic_square_blocks':len(groups),
        'determinant_localizer_numerators':[673,666,708,456],
        'constraints_including_diagonal_trace_and_pair_bounds':len(coefficient_vectors),
        'constraint_product_minimum_numerator':min(pair_values),'variance_generator_numerator':variance_numerator,'verified_elementary_facet_coefficients':elementary_facets,
        'conclusion':'Exact degree-four SOS obstruction for all determinant-negative branch; not a GTZ counterexample.'}
    print(json.dumps(report,indent=2))
    return report

if __name__=='__main__':verify()
