#!/usr/bin/env python3
"""Independent strict degree-six certificate verification, standard library.

Reads one JSON and the accompanying degree-four verifier. It validates
every analytic generator, a strict upper-leverage target, every rational
positive-definite Gram core, the full signed stabilizer, and membership in
the ordinary Plucker ideal. No discovery quotient or solver data is read.
"""
from pathlib import Path
from itertools import combinations,permutations
from fractions import Fraction
import heapq,json,sys,time
from verify_degree4_branch import require,add,positive_definite,verify_generator,straightening

def reduce_to_zero(poly,rules):
    work=dict(poly);heap=[tuple(-i for i in m) for m in work];heapq.heapify(heap);queued=set(work);normal={};steps=0
    while heap:
        m=tuple(-i for i in heapq.heappop(heap));queued.remove(m);co=work.pop(m,0)
        if not co:continue
        pair=next(((i,j) for i in range(6) for j in range(i+1,6) if(m[i],m[j]) in rules),None)
        if pair is None:add(normal,m,co);continue
        i,j=pair;rest=tuple(m[k] for k in range(6) if k not in pair)
        for n,a in rules[(m[i],m[j])].items():
            target=tuple(sorted(rest+n));require(target<m,'lifted monomial descent');add(work,target,co*a)
            if target not in queued:heapq.heappush(heap,tuple(-i for i in target));queued.add(target)
        steps+=1
    require(not normal,'nonzero ordinary Plucker remainder');return steps

def verify(path):
    start=time.time();data=json.loads(Path(path).read_text());J=list(combinations(range(7),3));index={I:i for i,I in enumerate(J)};marked=set(map(tuple,data['marked']))
    require(data['format']=='gtz733_degree6_strict_face_v1','strict certificate format')
    require(data['triples']==[list(I) for I in J],'triples')
    require(data['representative']==sum(1<<index[S] for S in marked),'branch representative')
    require(all(set(S)&set(T) for S,T in combinations(marked,2)),'intersecting marked family')
    group=[tuple(pi) for pi in data['group']];expected={pi for pi in permutations(range(7)) if {tuple(sorted(pi[i] for i in S)) for S in marked}==marked}
    require(len(group)==len(expected) and set(group)==expected,'full branch stabilizer')
    denominator=data['denominator'];gamma=data['target_numerator'];require(type(denominator) is int and denominator>0 and type(gamma) is int and gamma>0,'positive rational strict target coefficient')
    H=data['generator_rows'];labels=data['generator_labels'];require(len(H)==len(labels),'generator labeling')
    for h,label in zip(H,labels):verify_generator(h,label,marked,J)
    target_indices=data['target_generator_indices'];require(target_indices and len(set(target_indices))==len(target_indices) and all(type(i) is int and 0<=i<len(H) for i in target_indices),'target is sum of valid nonnegative generators')
    strict=data['strict_generator_index'];require(type(strict) is int and strict in target_indices,'strict generator occurs in target')
    require(labels[strict][0]=='diagonal_upper' and len(labels[strict][1])==1,'strictness from universal d_i<5/7 counterexample bound')
    target=[sum(H[a][i] for a in target_indices) for i in range(35)]
    if data['representative']==32803:
        A=set(range(4));coefficients=(36,-6,705,-4536)
        require(target==[coefficients[len(set(I)&A)] for I in J],'displayed tetrahedral target T=3G')
    seed={}
    for k,co in enumerate(target):
        if not co:continue
        for i in range(35):
            for j in range(i,35):add(seed,tuple(sorted((k,k,i,i,j,j))),gamma*co*(1 if i==j else 2))
    locals={};pure=0;factor_columns=0
    for number,term in enumerate(data['terms']):
        row=term['row'];gen=term['generator_index'];degree=3 if row is None else 2
        if row is None:require(gen is None,'pure term');pure+=1
        else:require(type(gen) is int and 0<=gen<len(H) and row==H[gen],'localizer generator')
        basis=[tuple(m) for m in term['basis']];T=term['transform'];Q=term['core_gram_numerators'];k=len(Q);factor_columns+=k
        require(basis and len(set(basis))==len(basis) and all(len(m)==degree and tuple(sorted(m))==m and all(type(i) is int and 0<=i<35 for i in m) for m in basis),'monomial basis')
        positive_definite(Q)
        require(len(T)==len(basis) and all(len(rowT)==k and all(type(a) is int for a in rowT) for rowT in T),'integer polynomial factor matrix')
        supports=[[(j,a) for j,a in enumerate(rowT) if a] for rowT in T]
        p=seed if row is None else locals.setdefault(gen,{})
        for i,mon in enumerate(basis):
            for j in range(i,len(basis)):
                co=sum(a*b*Q[r][s] for r,a in supports[i] for s,b in supports[j])
                add(p,tuple(sorted(mon+basis[j])),co*(1 if i==j else 2))
        if number%10==0:print('CHECKED_CORES',number,'seconds',round(time.time()-start,2),flush=True)
    for gen,p in locals.items():
        for mon,co in p.items():
            for i,a in enumerate(H[gen]):
                if a:add(seed,tuple(sorted(mon+(i,i))),co*a)
    print('SEED',len(seed),'seconds',round(time.time()-start,2),flush=True)
    full={};full_target=[0]*35
    for pi in group:
        image=[]
        for I in J:
            t=[pi[i] for i in I];image.append((index[tuple(sorted(t))],(-1)**sum(t[i]>t[j] for i in range(3) for j in range(i+1,3))))
        for i,co in enumerate(target):full_target[image[i][0]]+=co
        for mon,co in seed.items():
            mapped=[image[i] for i in mon];sign=1
            for _,sgn in mapped:sign*=sgn
            add(full,tuple(sorted(i for i,_ in mapped)),sign*co)
    print('EXPANDED',len(full),'seconds',round(time.time()-start,2),flush=True)
    steps=reduce_to_zero(full,straightening(J))
    result={'status':'PASS','representative':data['representative'],'degree':6,'proof_kind':'strict_sum_of_generators','group_order':len(group),'gram_cores':len(data['terms']),'pure_gram_cores':pure,'localizer_gram_cores':len(data['terms'])-pure,'factor_columns':factor_columns,'target_generators':len(target_indices),'target_coefficient':str(Fraction(gamma,denominator)),'strict_generator':labels[strict],'expanded_monomials':len(full),'straightenings':steps,'symmetrized_target_row':full_target,'seconds':time.time()-start}
    print(json.dumps(result),flush=True);return result

if __name__=='__main__':
    for path in sys.argv[1:]:verify(path)
