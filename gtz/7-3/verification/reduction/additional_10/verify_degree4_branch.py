#!/usr/bin/env python3
"""Standalone exact degree-four GTZ(7,3) branch-certificate verifier.

Uses only the Python standard library and one certificate JSON. Validates
every generator from its mathematical definition, including the new
complement spectral lemmas and high-degree negative-neighbor bound; checks Gram positivity
by exact fraction-free elimination; expands the full oriented stabilizer
sum; derives ordinary Plucker straightening rules and reduces to zero.
"""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,permutations,product
from math import comb,gcd
from pathlib import Path
import json,sys,heapq,time


def require(test,message):
    if not test:raise ArithmeticError(message)
def add(p,m,c):
    if c:
        p[m]=p.get(m,0)+c
        if not p[m]:del p[m]
def primitive(row):
    g=gcd(*row);require(g>0,'nonzero generator');return [v//g for v in row]
def standard(m,J):return all(all(a<=b for a,b in zip(J[m[i]],J[m[i+1]])) for i in range(len(m)-1))


def verify_generator(row,label,marked,J):
    kind,S=label;S=tuple(S)
    require(S==tuple(sorted(set(S))) and all(type(i) is int and 0<=i<7 for i in S),'valid sorted subset label')
    require(len(row)==35 and all(type(v) is int for v in row),'integer generator coefficients')
    r=[len(set(S)&set(I)) for I in J]
    if isinstance(kind,list) and kind[0]=='four_marked_C_spectral':
        require(len(S)==3 and all(T in marked for T in combinations(sorted(set(range(7))-set(S)),3)),'complement of four marked faces')
        q=kind[1];require(len(q)==4 and all(type(x) is int for x in q),'tetrahedral facet coefficients')
        box=((F(0),F(1,7)),(F(7,9),F(1)),(F(6,7),F(1)))
        values=[q[0]+q[1]*(a+b+c)+q[2]*(a*b+a*c+b*c)+q[3]*a*b*c for a,b,c in product(*box)]
        require(min(values)>=0 and max(values)>0,'tetrahedral spectral box corner checks')
        expected=[sum(q[j]*comb(k,j) for j in range(k+1)) for k in r]
    elif isinstance(kind,list):
        require(kind[0]=='spectral_facet' and len(S)==3,'spectral facet label');q=kind[1]
        require(len(q)==4 and all(type(x) is int for x in q),'facet coefficients')
        t=F(1,7);box=((F(0),t),(F(0),t) if S in marked else(t,F(1)),(3*t,F(1)))
        values=[q[0]+q[1]*(a+b+c)+q[2]*(a*b+a*c+b*c)+q[3]*a*b*c for a,b,c in product(*box)]
        require(min(values)>=0 and max(values)>0,'valid spectral box inequality')
        expected=[sum(q[j]*comb(k,j) for j in range(4) if j<=k) for k in r]
    elif kind=='minus_L3_marked':
        require(S in marked,'marked positive determinant');expected=[(-1,6,-36,216)[k] for k in r]
    elif kind=='L3_unmarked':
        require(len(S)==3 and S not in marked,'unmarked negative determinant');expected=[(1,-6,36,-216)[k] for k in r]
    elif kind=='L2_marked':
        require(S in marked,'marked second elementary coefficient');expected=[(-3,11,-24,-108)[k] for k in r]
    elif kind=='diagonal_lower':
        require(len(S)==1,'diagonal');expected=[7*k-1 for k in r]
    elif kind=='diagonal_upper':
        require(len(S)==1,'diagonal');expected=[5-7*k for k in r]
    elif kind=='trace_lower_9over14':
        require(len(S)==3,'triple trace');expected=[14*k-9 for k in r]
    elif kind=='trace_upper_15over7':
        require(len(S)==3,'triple trace');expected=[15-7*k for k in r]
    elif kind=='universal_pair':
        require(len(S)==2,'pair');expected=[(-8,27,-36)[k] for k in r]
    elif kind=='marked_trace_upper':
        require(S in marked,'marked triple trace');expected=[9-7*k for k in r]
    elif kind=='marked_pair_low':
        require(len(S)==2 and any(set(S)<=set(T) for T in marked),'pair in marked triple');expected=[(-1,6,-36)[k] for k in r]
    elif kind=='marked_pair_trace_upper':
        require(len(S)==2 and any(set(S)<=set(T) for T in marked),'pair in marked triple');expected=[8-7*k for k in r]
    elif kind=='disjoint_trace_lower':
        require(len(S)==3 and any(not(set(S)&set(T)) for T in marked),'triple disjoint from marked');expected=[k-1 for k in r]
    elif kind in ('disjoint_mark_high_spectral','middle_upper','middle_upper_high'):
        require(len(S)==3 and S not in marked,'unmarked triple for new spectral box')
        t=F(1,7);complement=set(range(7))-set(S)
        disjoint_mark=any(not(set(S)&set(T)) for T in marked)
        upper_middle=any(T not in marked for T in combinations(sorted(complement),3))
        if kind=='disjoint_mark_high_spectral':
            require(disjoint_mark,'disjoint marked triple gives top eigenvalue >6/7')
            q=(-37,43,-49,55);box=((F(0),t),(t,F(1)),(6*t,F(1)))
        elif kind=='middle_upper':
            require(upper_middle,'unmarked triple in complement gives middle eigenvalue <6/7')
            q=(-129,273,-441,637);box=((F(0),t),(t,6*t),(3*t,F(1)))
        else:
            require(disjoint_mark and upper_middle,'both complementary spectral bounds')
            q=(-216,252,-294,343);box=((F(0),t),(t,6*t),(6*t,F(1)))
        values=[q[0]+q[1]*(a+b+c)+q[2]*(a*b+a*c+b*c)+q[3]*a*b*c for a,b,c in product(*box)]
        require(min(values)>=0 and max(values)>0,'exact new spectral-box corner checks')
        expected=[sum(q[j]*comb(k,j) for j in range(4) if j<=k) for k in r]
    elif kind=='two_mark_complement_pair':
        require(len(S)==2 and any(len(set(T)&set(V))==1 and set(S)==set(range(7))-(set(T)|set(V)) for T,V in combinations(marked,2)),'pair complementary to two marks meeting in one row')
        expected=[(-25,10,-4)[k] for k in r]
    elif kind in ('degree5negative','degree6negative'):
        require(len(S)==1,'single high-degree marked-pair vertex')
        i=S[0];neighbors=set().union(*(set(T)-{i} for T in marked if i in T))
        threshold=5 if kind=='degree5negative' else 6
        require(len(neighbors)>=threshold,'sufficient forced negative-pair neighbors')
        expected=[11-35*k for k in r] if threshold==5 else[5-21*k for k in r]
    elif kind=='overlap_common_upper':
        require(len(S)==1 and any(set(T)&set(V)==set(S) for T,V in combinations(marked,2)),'two marked triples intersect exactly at the labeled row')
        expected=[11-35*k for k in r]
    elif kind.startswith('four_marked_'):
        tetrahedra=[set(A) for A in combinations(range(7),4) if all(T in marked for T in combinations(A,3))]
        if kind in ('four_marked_e2_upper','four_marked_det_upper'):
            require(len(S)==4 and set(S) in tetrahedra,'four marked faces of labeled set')
            expected=[15-49*comb(k,2) for k in r] if kind=='four_marked_e2_upper' else[1-49*comb(k,3) for k in r]
        elif kind in ('four_marked_complement_trace','four_marked_complement_L2'):
            require(len(S)==3 and set(range(7))-set(S) in tetrahedra,'complement of four marked faces')
            expected=[7*k-12 for k in r] if kind=='four_marked_complement_trace' else[(-12,-26,9,93)[k] for k in r]
        elif kind in ('four_marked_complement_pair','four_marked_complement_pair_trace'):
            require(len(S)==2 and any(not(set(S)&A) for A in tetrahedra),'pair in complement of four marked faces')
            expected=[(-49,14,-4)[k] for k in r] if kind=='four_marked_complement_pair' else[k-1 for k in r]
        elif kind=='four_marked_complement_diagonal':
            require(len(S)==1 and any(not(set(S)&A) for A in tetrahedra),'row in complement of four marked faces')
            expected=[7*k-2 for k in r]
        else:raise ArithmeticError(('Unknown tetrahedral generator',kind))
    else:raise ArithmeticError(('Unknown generator',kind))
    require(row==primitive(expected),'generator coefficients')


def positive_definite(Q):
    n=len(Q);require(n>0 and all(len(row)==n for row in Q),'Gram shape')
    require(all(type(Q[i][j]) is int and Q[i][j]==Q[j][i] for i in range(n) for j in range(n)),'symmetric integer Gram')
    A=[row[:] for row in Q];previous=1
    for k in range(n):
        pivot=A[k][k];require(pivot>0,'positive Sylvester minor')
        for i in range(k+1,n):
            for j in range(k+1,n):
                z=pivot*A[i][j]-A[i][k]*A[k][j];require(z%previous==0,'exact Gram elimination');A[i][j]=z//previous
        previous=pivot


def straightening(J):
    index={I:i for i,I in enumerate(J)};relations=set()
    for A in combinations(range(7),2):
        for B in combinations(range(7),4):
            p={}
            for l,v in enumerate(B):
                if v in A:continue
                m=tuple(sorted((index[tuple(sorted(A+(v,)))],index[B[:l]+B[l+1:]])));add(p,m,(-1)**(l+sum(a>v for a in A)))
            if p:
                g=gcd(*p.values());g=g if p[min(p)]>0 else-g;relations.add(tuple((m,c//g) for m,c in sorted(p.items())))
    require(len(relations)==210,'ordinary Plucker quadratic count')
    rows=[{m:F(c) for m,c in row} for row in sorted(relations)]
    bad=[m for m in combinations_with_replacement(range(35),2) if not standard(m,J)];require(len(bad)==140,'nonstandard quadratic count')
    for k,m in enumerate(bad):
        pivot=next((i for i in range(k,len(rows)) if rows[i].get(m)),None);require(pivot is not None,'straightening pivot');rows[k],rows[pivot]=rows[pivot],rows[k];c=rows[k][m];rows[k]={n:v/c for n,v in rows[k].items()}
        for i,row in enumerate(rows):
            if i==k or not row.get(m):continue
            c=row[m];new=dict(row)
            for n,v in rows[k].items():add(new,n,-c*v)
            rows[i]=new
    require(all(not row for row in rows[len(bad):]),'all quadratic relations exhausted')
    rules={}
    for m,row in zip(bad,rows):
        rhs={n:-v for n,v in row.items() if n!=m};require(all(v.denominator==1 and standard(n,J) and n<m for n,v in rhs.items()),'integer descending straightening');rules[m]={n:int(v) for n,v in rhs.items()}
    return rules


def reduce_to_zero(poly,rules):
    work=dict(poly);heap=[tuple(-i for i in m) for m in work];heapq.heapify(heap);queued=set(work);normal={};steps=0
    while heap:
        m=tuple(-i for i in heapq.heappop(heap));queued.remove(m);c=work.pop(m,0)
        if not c:continue
        pair=next(((i,j) for i in range(4) for j in range(i+1,4) if(m[i],m[j]) in rules),None)
        if pair is None:add(normal,m,c);continue
        i,j=pair;rest=tuple(m[k] for k in range(4) if k not in pair)
        for n,a in rules[(m[i],m[j])].items():
            target=tuple(sorted(rest+n));require(target<m,'lifted monomial descent');add(work,target,c*a)
            if target not in queued:heapq.heappush(heap,tuple(-i for i in target));queued.add(target)
        steps+=1
    require(not normal,'nonzero ordinary Plucker remainder');return steps


def verify(path):
    start=time.time();data=json.loads(Path(path).read_text());J=list(combinations(range(7),3));idx={I:i for i,I in enumerate(J)};marked=set(map(tuple,data['marked']))
    require(data['triples']==[list(I) for I in J],'triples');require(data['representative']==sum(1<<idx[S] for S in marked),'branch representative')
    require(all(set(S)&set(T) for S,T in combinations(marked,2)),'intersecting marked family')
    group=[tuple(pi) for pi in data['group']];expected={pi for pi in permutations(range(7)) if{tuple(sorted(pi[i] for i in S)) for S in marked}==marked}
    require(len(group)==len(expected) and set(group)==expected,'complete branch stabilizer')
    require(type(data['denominator']) is int and data['denominator']>0 and type(data['gamma_numerator']) is int and data['gamma_numerator']>=0,'nonnegative normalized term')
    strict_target=data.get('strict_target')
    require(data['gamma_numerator']>0 or strict_target is not None,'strictly positive certificate target')
    H=data['generator_rows'];require(len(H)==len(data['generator_labels']),'generator labeling')
    for row,label in zip(H,data['generator_labels']):verify_generator(row,label,marked,J)
    seed={};gamma=data['gamma_numerator']
    for i in range(35):
        for j in range(35):add(seed,tuple(sorted((i,i,j,j))),gamma)
    if strict_target is not None:
        require(strict_target['kind']=='N_minor_square','permitted generic strictness target')
        minor=strict_target['minor_index'];coefficient=strict_target['coefficient_numerator']
        require(type(minor) is int and 0<=minor<35 and type(coefficient) is int and coefficient>0,'positive N*p_I^2 target')
        for i in range(35):add(seed,tuple(sorted((i,i,minor,minor))),coefficient)
    bases=data['gram_bases'];grams=data['gram_numerators'];require(len(bases)==len(grams),'Gram count')
    for basis,Q in zip(bases,grams):
        basis=[tuple(m) for m in basis];require(len(set(basis))==len(basis) and all(len(m)==2 and tuple(sorted(m))==m and all(type(i) is int and 0<=i<35 for i in m) for m in basis),'quadratic Gram basis');require(len(Q)==len(basis),'Gram/basis shape');positive_definite(Q)
        for i,m in enumerate(basis):
            for j,n in enumerate(basis):add(seed,tuple(sorted(m+n)),Q[i][j])
    square_atoms=data.get('square_atoms',[])
    for atom in square_atoms:
        basis=[tuple(m) for m in atom['basis']];coefficients=atom['coefficients'];w=atom['weight_numerator']
        require(type(w) is int and w>0 and len(basis)==len(coefficients) and len(set(basis))==len(basis),'positive rational square atom')
        require(basis and all(len(m)==2 and tuple(sorted(m))==m and all(type(i) is int and 0<=i<35 for i in m) for m in basis),'square atom monomial convention')
        require(all(type(c) is int for c in coefficients) and any(coefficients),'nonzero integer square factor')
        for m,c in zip(basis,coefficients):
            for n,d in zip(basis,coefficients):add(seed,tuple(sorted(m+n)),w*c*d)
    for atom in data['positive_atoms']:
        a,b=atom['indices'];w=atom['weight_numerator'];require(type(w) is int and w>0 and 0<=a<len(H),'positive atom weight')
        if atom['kind']=='hq':
            require(0<=b<35,'square localizer index')
            for i,c in enumerate(H[a]):add(seed,tuple(sorted((i,i,b,b))),w*c)
        elif atom['kind']=='hh':
            require(0<=b<len(H),'product localizer index')
            for i,c in enumerate(H[a]):
                for j,d in enumerate(H[b]):add(seed,tuple(sorted((i,i,j,j))),w*c*d)
        else:raise ArithmeticError('unknown positive atom')
    full={}
    for pi in group:
        image=[]
        for I in J:
            t=[pi[i] for i in I];image.append((idx[tuple(sorted(t))],(-1)**sum(t[i]>t[j] for i in range(3) for j in range(i+1,3))))
        for m,c in seed.items():
            mapped=[image[i] for i in m];s=1
            for _,v in mapped:s*=v
            add(full,tuple(sorted(i for i,_ in mapped)),s*c)
    steps=reduce_to_zero(full,straightening(J))
    kind='positive_N_squared' if gamma>0 else 'generic_minor_strictness'
    print('PASS branch',data['representative'],':',len(grams),'positive definite Grams,',len(square_atoms),'positive squares,',len(data['positive_atoms']),'positive generator atoms;',len(full),'expanded monomials,',steps,'exact straightenings;',kind,';',round(time.time()-start,3),'seconds',flush=True)
    return {'status':'PASS','representative':data['representative'],'degree':4,'proof_kind':kind,'gram_blocks':len(grams),'positive_squares':len(square_atoms),'positive_atoms':len(data['positive_atoms']),'expanded_monomials':len(full),'straightenings':steps,'strict_target':strict_target}


if __name__=='__main__':
    for path in sys.argv[1:]:verify(path)
