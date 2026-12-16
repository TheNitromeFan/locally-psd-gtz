#!/usr/bin/env python3
"""Verify an exact degree-six preordering zero identity for a GTZ633 branch.

Only the Python standard library and the supplied JSON are used. All Plucker
straightenings are derived directly; the complete oriented stabilizer sum is
expanded and reduced to zero. Each positive atom is a product of zero to
three valid quadratic generators times a polynomial square. Atom0 is a
coefficient-one product of three strictly positive generators, so strict
branch infeasibility follows without a genericity assumption.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,permutations
from math import gcd,lcm
from pathlib import Path
import json,sys,time,heapq


def require(test,message):
    if not test:raise ArithmeticError(message)


def standard(m,triples):
    return all(all(a<=b for a,b in zip(triples[m[i]],triples[m[i+1]])) for i in range(len(m)-1))


def quadrics(triples):
    index={t:i for i,t in enumerate(triples)};seen={}
    for I in combinations(range(6),2):
        for J in combinations(range(6),4):
            p=defaultdict(int)
            for pos,j in enumerate(J):
                if j in I:continue
                a=index[tuple(sorted(I+(j,)))];b=index[tuple(x for x in J if x!=j)]
                p[tuple(sorted((a,b)))]+=(-1)**(pos+sum(x>j for x in I))
            p={m:c for m,c in p.items() if c}
            if not p:continue
            g=0
            for c in p.values():g=gcd(g,abs(c))
            if p[min(p)]<0:g=-g
            p={m:c//g for m,c in p.items()};seen[tuple(sorted(p.items()))]=p
    require(len(seen)==45,'distinct indexed Plucker quadrics')
    return [dict(row) for row in sorted(seen)]


def straightening_rules(triples):
    rows=[{m:F(c) for m,c in p.items()} for p in quadrics(triples)]
    bad=[m for m in combinations_with_replacement(range(20),2) if not standard(m,triples)]
    require(len(bad)==35,'nonstandard quadratic monomial count')
    for k,m in enumerate(bad):
        pivot=next((i for i in range(k,len(rows)) if rows[i].get(m)),None)
        require(pivot is not None,'quadratic straightening pivot')
        rows[k],rows[pivot]=rows[pivot],rows[k];a=rows[k][m]
        rows[k]={n:c/a for n,c in rows[k].items()}
        for i,row in enumerate(rows):
            if i==k or not row.get(m):continue
            c=row[m];new=dict(row)
            for n,v in rows[k].items():
                new[n]=new.get(n,F(0))-c*v
                if new[n]==0:del new[n]
            rows[i]=new
    require(all(not row for row in rows[len(bad):]),'all quadratic relations exhausted')
    rules={}
    for m,row in zip(bad,rows):
        require(row[m]==1,'normalized straightening')
        rhs={n:-c for n,c in row.items() if n!=m}
        require(all(standard(n,triples) and n<m for n in rhs),'strict monomial descent')
        require(all(c.denominator==1 for c in rhs.values()),'integer straightening coefficients')
        rules[m]={n:int(c) for n,c in rhs.items()}
    return rules


def add(poly,m,c):
    if c:
        poly[m]=poly.get(m,0)+c
        if not poly[m]:del poly[m]


def reduce_polynomial(poly,rules):
    # A fixed-degree sorted variable tuple order is compatible with multiplication.
    # All rules lower that order, so newly created monomials are strictly smaller.
    work=dict(poly);heap=[tuple(-i for i in m) for m in work];heapq.heapify(heap)
    queued=set(work);normal={};steps=0
    while heap:
        m=tuple(-i for i in heapq.heappop(heap));queued.remove(m)
        c=work.pop(m,0)
        if not c:continue
        pair=next(((i,j) for i in range(6) for j in range(i+1,6) if (m[i],m[j]) in rules),None)
        if pair is None:add(normal,m,c);continue
        i,j=pair;rest=tuple(m[k] for k in range(6) if k not in pair)
        for n,a in rules[(m[i],m[j])].items():
            target=tuple(sorted(rest+n));require(target<m,'lifted strict descent')
            add(work,target,c*a)
            if target not in queued:
                heapq.heappush(heap,tuple(-k for k in target));queued.add(target)
        steps+=1
    require(not normal,'nonzero standard-tableau remainder')
    return steps


def verify(path=None):
    start=time.time();here=Path(__file__).resolve().parent
    path=Path(path) if path else here/'exact_star1_canonical_preordering_certificate.json'
    data=json.loads(path.read_text());triples=list(combinations(range(6),3));idx={t:i for i,t in enumerate(triples)}
    rep=data['representative'];digits=data['digits'];pairs=[S for S in triples if 0 in S]
    require(len(digits)==10 and rep==sum(v*3**i for i,v in enumerate(digits)) and all(v in(0,1,2) for v in digits),'branch convention')
    marked=set()
    for S,digit in zip(pairs,digits):
        if digit:marked.add(S if digit==1 else tuple(i for i in range(6) if i not in S))
    expected_group={pi for pi in permutations(range(6)) if {tuple(sorted(pi[i] for i in S)) for S in marked}==marked}
    group=[tuple(pi) for pi in data['group']]
    require(len(group)==len(expected_group) and set(group)==expected_group,'full branch stabilizer')
    require(data['triples']==[list(S) for S in triples],'triple indexing')
    allowed=set()
    for S in triples:
        coeff=(1,-3,5,25) if S in marked else(-1,5,-25,125)
        allowed.add(tuple(-coeff[len(set(S)&set(I))] for I in triples))
        if data.get('canonical',False) and S in marked:
            # The generic canonical cover additionally has L3(S)>0 on marked S.
            allowed.add(tuple((-1,5,-25,125)[len(set(S)&set(I))] for I in triples))
    for i in range(6):
        allowed.add(tuple(18*int(i in I)-5 for I in triples));allowed.add(tuple(13-18*int(i in I) for I in triples))
    for S in triples:allowed.add(tuple(6*len(set(S)&set(I))-5 for I in triples))
    for S in combinations(range(6),2):
        allowed.add(tuple((-25,20,-7)[len(set(S)&set(I))] for I in triples))
        allowed.add(tuple((-7,20,-25)[len(set(S)&set(I))] for I in triples))
    atoms=data['atoms'];weights=[F(a['weight']) for a in atoms]
    require(atoms and min(weights)>0,'positive rational atom weights')
    D=lcm(*(w.denominator for w in weights));seed={};first_factor=None;counts=[0]*4
    for n,(atom,w) in enumerate(zip(atoms,weights)):
        generators=atom['generators'];degree=3-len(generators)
        require(0<=degree<=3 and all(tuple(row) in allowed for row in generators),'valid generator product')
        counts[len(generators)]+=1
        basis=[tuple(m) for m in atom['monomial_basis']];coeff=atom['polynomial_coefficients']
        require(len(basis)==len(coeff) and len(set(basis))==len(basis),'square factor shape')
        require(all(len(m)==degree and tuple(sorted(m))==m and all(type(i) is int and 0<=i<20 for i in m) for m in basis),'square monomial convention')
        require(all(type(c) is int for c in coeff),'integer square factors')
        factor={m:c for m,c in zip(basis,coeff) if c};require(factor,'nonzero square factor')
        if n==0:first_factor=factor
        term={}
        for m,c in factor.items():
            for k,e in factor.items():add(term,tuple(sorted(m+k)),c*e)
        for row in generators:
            expanded={}
            for m,c in term.items():
                for i,a in enumerate(row):add(expanded,tuple(sorted(m+(i,i))),c*a)
            term=expanded
        numerator=int(w*D)
        for m,c in term.items():add(seed,m,numerator*c)
    require(data['distinguished_atom']==0 and weights[0]==1 and first_factor=={():1} and len(atoms[0]['generators'])==3,'strict positive triple-product term')
    full={}
    for perm in group:
        image=[]
        for I in triples:
            v=[perm[i] for i in I];sign=(-1)**sum(v[i]>v[j] for i in range(3) for j in range(i+1,3))
            image.append((idx[tuple(sorted(v))],sign))
        for m,c in seed.items():
            factors=[image[i] for i in m];sign=1
            for _,sgn in factors:sign*=sgn
            add(full,tuple(sorted(i for i,_ in factors)),c*sign)
    print('PASS all rational signs and generators; full',len(group),'element expansion has',len(full),'monomials')
    rules=straightening_rules(triples);steps=reduce_polynomial(full,rules)
    print('PASS full degree-six polynomial has zero remainder after',steps,'verified Plucker straightenings')
    print('PASS coefficient-one distinguished product of three strictly positive generators')
    print('EXACT DEGREE-SIX PREORDERING CERTIFICATE PASSED for branch',rep,'in',round(time.time()-start,3),'seconds')
    return {'status':'PASS','representative':rep,'atoms':len(atoms),'generator_count_distribution':counts,'degree':6,'straightenings':steps,'expanded_monomials':len(full)}

if __name__=='__main__':verify(*sys.argv[1:])
