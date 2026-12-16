"""Standard-library exact audit of all-seven deletion-witness q obstructions.

This verifies rational points in a specified linear relaxation. It does
not assert decomposability of q as squared real Pluecker coordinates.
"""
from pathlib import Path
from itertools import combinations,product
from fractions import Fraction as F
from math import gcd,comb
import json,sys,time

J=list(combinations(range(7),3))
def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))
def spectral_facets(marked):
    vertices=[]
    for a,b,c in product((F(0),F(1,7)),(F(0),F(1,7)) if marked else (F(1,7),F(1)),(F(3,7),F(1))):
        v=tuple(int(343*z) for z in (1,a+b+c,a*b+a*c+b*c,a*b*c))
        if v not in vertices:vertices.append(v)
    result=set()
    for selected in combinations(vertices,3):
        row=tuple((-1)**i*det3([[v[j] for j in range(4) if j!=i] for v in selected]) for i in range(4))
        g=gcd(*row)
        if not g:continue
        row=tuple(v//g for v in row);values=[sum(a*b for a,b in zip(row,v)) for v in vertices]
        if min(values)>=0 and max(values)>0:pass
        elif max(values)<=0 and min(values)<0:row=tuple(-v for v in row)
        else:continue
        result.add(row)
    return sorted(result)
def branch_rows(branch,minimum):
    marked={(0,1,2)} if branch else set();rows=[]
    def overlap(S,co):rows.append(tuple(co[len(set(S)&set(I))] for I in J))
    for S in J:
        overlap(S,(1,-6,36,-216) if S in marked else (-1,6,-36,216))
        if S in marked:overlap(S,(3,-11,24,108))
    for i in range(7):
        rows.append(tuple(1-7*int(i in I) for I in J));rows.append(tuple(7*int(i in I)-5 for I in J))
    for S in J:
        overlap(S,(9,-5,-19,-33));overlap(S,(-15,-8,-1,6))
    for S in combinations(range(7),2):overlap(S,(8,-27,36))
    for S in marked:
        overlap(S,(-9,-2,5,12))
        for T in combinations(S,2):
            overlap(T,(1,-6,36));overlap(T,(-8,-1,6))
        for T in combinations(sorted(set(range(7))-set(S)),3):overlap(T,(1,0,-1,-2))
    facets={x:spectral_facets(x) for x in (False,True)}
    for S in J:
        for f in facets[S in marked]:overlap(S,tuple(-sum(f[j]*comb(r,j) for j in range(r+1)) for r in range(4)))
    for S in J:
        if S not in marked:overlap(S,(129,-144,24,-4))
        if marked and not set(S)&{0,1,2}:
            overlap(S,(37,-6,0,0));overlap(S,(216,-36,6,-1))
    for S in marked:overlap(S,(13,-8,-372,4752))
    # Independently derived marked-exchange inequalities from the 2D
    # negative eigenspace of 7 B_A-I, in each chart J={a,b,c}.
    if branch:
        A={0,1,2}
        for a,b in combinations(sorted(A),2):
            for c in range(3,7):
                positive=[tuple(sorted((v,c,l))) for l in set(range(7))-A-{c} for v in (a,b)]
                pivot=tuple(sorted((a,b,c)))
                rows.append(tuple(6*int(I==pivot)-positive.count(I) for I in J))
        # Whitening I+vv^T strengthens the trace test to four inequalities.
        for c in range(3,7):
            positive=[tuple(sorted((i,c,l))) for i in A for l in set(range(7))-A-{c}]
            negative=[tuple(sorted((a,b,c))) for a,b in combinations(sorted(A),2)]
            rows.append(tuple(6*negative.count(I)-positive.count(I) for I in J))
        # The three other diagonal entries of the marked exchange PSD matrix.
        for c in sorted(A):
            positive=[tuple(sorted((i,c,l))) for i in A-{c} for l in range(3,7)]
            rows.append(tuple(6*int(I==(0,1,2))-positive.count(I) for I in J))
    if minimum>=0:rows.append(tuple(21*int(minimum in I)-8 for I in J))
    return rows
def elementary(values,r):
    answer=0
    for subset in combinations(values,r):
        term=1
        for a in subset:term*=a
        answer+=term
    return answer
def verify(path):
    began=time.time();data=json.loads(Path(path).read_text());branch=int(data['branch']);minimum=int(data['minimum_row_zero_based'])
    assert branch in (0,1) and -1<=minimum<=6
    q=list(map(F,data['q']));assert len(q)==35 and min(q)>0 and sum(q)==1
    d=[sum(v for I,v in zip(J,q) if i in I) for i in range(7)]
    if minimum>=0:assert d[minimum]==min(d),'Declared minimum row'
    C=branch_rows(branch,minimum);values=[sum(a*b for a,b in zip(row,q)) for row in C]
    assert max(values)<0,'All reconstructed branch and analytic linear generators strictly hold'
    witnesses=data['selected_witnesses'];assert len(witnesses)==7 and {w['deleted'] for w in witnesses}==set(range(7))
    witness_values=[]
    for witness in witnesses:
        j=int(witness['deleted']);S=tuple(witness['selected'])
        assert len(S)==3 and S==tuple(sorted(set(S))) and all(0<=i<7 for i in S) and j not in S
        if branch:assert S!=(0,1,2),'Marked triple cannot be a deletion witness'
        weights=[5 if i in S else 0 if i==j else -1 for i in range(7)]
        for r in (1,2,3):
            coefficients=[elementary([weights[i] for i in I],r) for I in J]
            value=sum(a*b for a,b in zip(coefficients,q));assert value>0,'Deletion witness elementary-symmetric test'
            witness_values.append(value)
    return {'status':'PASS','branch':branch,'minimum_row_zero_based':minimum,'q_coordinates':35,
            'strict_linear_branch_rows':len(C),'deletion_witnesses':7,'strict_deletion_tests':21,
            'minimum_q':str(min(q)),'maximum_branch_value':str(max(values)),
            'minimum_deletion_value':str(min(witness_values)),'leverages':[str(v) for v in d],
            'seconds':time.time()-began,
            'scope':'Exact feasible rational q in the stated linear relaxation with all seven deletion-witness disjunctions. Not a Pluecker-decomposable frame or GTZ counterexample.'}

if __name__=='__main__':
    for path in sys.argv[1:]:print(json.dumps(verify(path),indent=2))
