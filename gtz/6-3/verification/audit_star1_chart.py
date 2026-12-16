#!/usr/bin/env python3
"""Independent exact chart audit of the canonical branch1 degree-six certificate.

No Plucker normal form, ideal generator, or primary checker is imported.
The oriented stabilizer sum is expanded. Each p_I is then replaced by the
actual determinant of rows I of [I_3; X], where X has nine independent entries.
All resulting integer coefficients must vanish. Homogeneity and density of
this chart extend the identity to every real decomposable Plucker vector.

Only the standard library and exact_star1_canonical_preordering_certificate.json
are read. All arithmetic is exact integer/rational arithmetic.
"""
from fractions import Fraction
from itertools import combinations,permutations
from math import lcm
from pathlib import Path
from functools import lru_cache
import json,sys,time


def require(test,msg):
    if not test:raise ArithmeticError(msg)


def accumulate(poly,key,value):
    if value:
        poly[key]=poly.get(key,0)+value
        if not poly[key]:del poly[key]


def p_multiply(a,b):
    out={}
    for m,c in a.items():
        for n,d in b.items():accumulate(out,tuple(sorted(m+n)),c*d)
    return out


def verify(path=None):
    start=time.time();root=Path(__file__).resolve().parent
    path=Path(path) if path else root/'exact_star1_canonical_preordering_certificate.json'
    data=json.loads(path.read_text());J=list(combinations(range(6),3));ix={t:i for i,t in enumerate(J)}
    group=[]
    for first in permutations((0,1,2)):
        for last in permutations((3,4,5)):group.append(first+last)
    require(data['representative']==1 and data.get('canonical') is True and set(map(tuple,data['group']))==set(group) and len(data['group'])==36,'canonical branch1 group')
    require(data['triples']==[list(I) for I in J],'triples')
    allowed=set()
    for S in J:
        co=(1,-3,5,25) if S==(0,1,2) else(-1,5,-25,125)
        allowed.add(tuple(-co[len(set(S)&set(I))] for I in J))
        if S==(0,1,2):allowed.add(tuple((-1,5,-25,125)[len(set(S)&set(I))] for I in J))
    for i in range(6):
        allowed.add(tuple(18*(i in I)-5 for I in J));allowed.add(tuple(13-18*(i in I) for I in J))
    for S in J:allowed.add(tuple(6*len(set(S)&set(I))-5 for I in J))
    for S in combinations(range(6),2):
        allowed.add(tuple((-25,20,-7)[len(set(S)&set(I))] for I in J));allowed.add(tuple((-7,20,-25)[len(set(S)&set(I))] for I in J))
    atoms=data['atoms'];weights=[Fraction(a['weight']) for a in atoms]
    require(len(atoms)==90 and min(weights)>0,'positive90 weights')
    denominator=lcm(*(w.denominator for w in weights));seed={}
    for atom,w in zip(atoms,weights):
        G=atom['generators'];basis=[tuple(m) for m in atom['monomial_basis']];coeff=atom['polynomial_coefficients']
        require(len(basis)==len(coeff) and len(set(basis))==len(basis),'factor convention')
        require(all(tuple(h) in allowed for h in G),'valid generators')
        require(all(len(m)==3-len(G) and tuple(sorted(m))==m and all(0<=i<20 for i in m) for m in basis),'factor degrees')
        require(all(type(c) is int for c in coeff),'integer factors')
        terms=[(m,c) for m,c in zip(basis,coeff) if c];require(terms,'nonzero factor')
        square={}
        # Independent triangular expansion rather than the primary ordered-pair loop.
        for i,(m,c) in enumerate(terms):
            for j in range(i,len(terms)):
                n,d=terms[j];accumulate(square,tuple(sorted(m+n)),c*d*(1 if i==j else 2))
        for h in G:square=p_multiply(square,{(i,i):v for i,v in enumerate(h) if v})
        scale=int(w*denominator)
        for m,c in square.items():accumulate(seed,m,scale*c)
    require(weights[0]==1 and len(atoms[0]['generators'])==3 and atoms[0]['monomial_basis']==[[]] and atoms[0]['polynomial_coefficients']==[1],'strict triple product')
    full={}
    for pi in group:
        mapping=[]
        for I in J:
            t=[pi[i] for i in I];inversions=sum(t[i]>t[j] for i in range(3) for j in range(i+1,3))
            mapping.append((ix[tuple(sorted(t))],(-1)**inversions))
        for m,c in seed.items():
            mapped=[mapping[i] for i in m];sign=1
            for _,s in mapped:sign*=s
            accumulate(full,tuple(sorted(i for i,_ in mapped)),sign*c)
    print('PASS full oriented polynomial expansion:',len(full),'terms',flush=True)
    # Encode nine exponent vectors in base8. Every p_I is multilinear in X,
    # so a product of six p_I has each exponent<=6: addition never carries.
    unit=[1<<(3*i) for i in range(9)];minor=[]
    for I in J:
        determinant={}
        for pi in permutations(range(3)):
            coefficient=(-1)**sum(pi[i]>pi[j] for i in range(3) for j in range(i+1,3));mon=0
            for row,column in zip(I,pi):
                if row<3:
                    if row!=column:coefficient=0;break
                else:mon+=unit[3*(row-3)+column]
            accumulate(determinant,mon,coefficient)
        minor.append(determinant)
    require(minor[0]=={0:1},'identity chart')
    @lru_cache(None)
    def substitute(m):
        if not m:return {0:1}
        a=substitute(m[:-1]);b=minor[m[-1]];out={}
        for k,c in a.items():
            for l,d in b.items():accumulate(out,k+l,c*d)
        return out
    result={};operations=0
    for m,c in full.items():
        for exponent,a in substitute(m).items():
            require(all(((exponent>>(3*i))&7)<=6 for i in range(9)),'base8 exponent bound')
            accumulate(result,exponent,c*a);operations+=1
    require(not result,'nonzero coefficient in generic matrix chart')
    print('PASS generic3x3 chart substitution: all nine-variable coefficients vanish',flush=True)
    print('PASS positive factors and distinguished strictly positive triple product')
    print('INDEPENDENT CHART AUDIT PASSED in',round(time.time()-start,3),'seconds')
    return {'status':'PASS','representative':1,'expanded_plucker_terms':len(full),'chart_contributions':operations}

if __name__=='__main__':verify(*sys.argv[1:])
