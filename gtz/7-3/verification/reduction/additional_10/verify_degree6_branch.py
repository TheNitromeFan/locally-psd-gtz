#!/usr/bin/env python3
"""Independent exact degree-six GTZ(7,3) branch verification.

Standard library only. Reads one certificate JSON and the existing degree-four
verifier for independently generated ordinary Plucker rules and generator tests.
No moment quotient, cached model, numerical solver, or numerical matrix is read.
"""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from math import factorial
import heapq,json,sys,time
from verify_degree4_branch import require,add,positive_definite,verify_generator,straightening

def reduce_to_zero(poly,rules):
    work=dict(poly);heap=[tuple(-i for i in m) for m in work];heapq.heapify(heap);queued=set(work);normal={};steps=0
    while heap:
        m=tuple(-i for i in heapq.heappop(heap));queued.remove(m);c=work.pop(m,0)
        if not c:continue
        pair=next(((i,j) for i in range(6) for j in range(i+1,6) if(m[i],m[j]) in rules),None)
        if pair is None:add(normal,m,c);continue
        i,j=pair;rest=tuple(m[k] for k in range(6) if k not in pair)
        for n,a in rules[(m[i],m[j])].items():
            target=tuple(sorted(rest+n));require(target<m,'lifted monomial descent');add(work,target,c*a)
            if target not in queued:heapq.heappush(heap,tuple(-i for i in target));queued.add(target)
        steps+=1
    require(not normal,'nonzero ordinary Plucker remainder');return steps

def verify(path):
    start=time.time();data=json.loads(Path(path).read_text());J=list(combinations(range(7),3));idx={I:i for i,I in enumerate(J)};marked=set(map(tuple,data['marked']))
    require(data['format']=='gtz733_degree6_branch_certificate_v1','certificate format')
    require(data['triples']==[list(I) for I in J],'triples')
    require(data['representative']==sum(1<<idx[S] for S in marked),'branch representative')
    require(all(set(S)&set(T) for S,T in combinations(marked,2)),'intersecting marked family')
    group=[tuple(pi) for pi in data['group']]
    expected={pi for pi in permutations(range(7)) if{tuple(sorted(pi[i] for i in S)) for S in marked}==marked}
    require(len(group)==len(expected) and set(group)==expected,'complete branch stabilizer')
    require(type(data['denominator']) is int and data['denominator']>0,'positive denominator')
    gamma=data['gamma_numerator'];require(type(gamma) is int and gamma>0,'positive normalized target')
    H=data['generator_rows'];require(len(H)==len(data['generator_labels']),'generator labeling')
    for row,label in zip(H,data['generator_labels']):verify_generator(row,label,marked,J)
    seed={}
    for mon in combinations_with_replacement(range(35),3):
        c=factorial(3)
        for i in set(mon):c//=factorial(mon.count(i))
        add(seed,tuple(sorted(mon+mon)),gamma*c)
    locals={};pure=0
    for number,term in enumerate(data['terms']):
        row=term['row'];generator=term['generator_index'];degree=3 if row is None else 2
        if row is None:require(generator is None,'pure term');pure+=1
        else:
            require(type(generator) is int and 0<=generator<len(H),'localizer index')
            require(row==H[generator],'localizer generator')
        basis=[tuple(m) for m in term['basis']];Q=term['gram_numerators']
        require(len(set(basis))==len(basis) and all(len(m)==degree and tuple(sorted(m))==m and all(type(i) is int and 0<=i<35 for i in m) for m in basis),'Gram basis')
        require(len(Q)==len(basis),'Gram shape');positive_definite(Q)
        p=seed if row is None else locals.setdefault(generator,{})
        for i,m in enumerate(basis):
            for j in range(i,len(basis)):
                add(p,tuple(sorted(m+basis[j])),Q[i][j]*(1 if i==j else 2))
        if number%100==0:print('CHECKED_GRAMS',number,'seconds',round(time.time()-start,2),flush=True)
    for generator,p in locals.items():
        for m,c in p.items():
            for i,a in enumerate(H[generator]):
                if a:add(seed,tuple(sorted(m+(i,i))),c*a)
    print('SEED',len(seed),'monomials','seconds',round(time.time()-start,2),flush=True)
    full={}
    for pi in group:
        image=[]
        for I in J:
            t=[pi[i] for i in I];image.append((idx[tuple(sorted(t))],(-1)**sum(t[i]>t[j] for i in range(3) for j in range(i+1,3))))
        for m,c in seed.items():
            mapped=[image[i] for i in m];sign=1
            for _,s in mapped:sign*=s
            add(full,tuple(sorted(i for i,_ in mapped)),sign*c)
    print('EXPANDED',len(full),'monomials','seconds',round(time.time()-start,2),flush=True)
    steps=reduce_to_zero(full,straightening(J))
    result={'status':'PASS','representative':data['representative'],'degree':6,'proof_kind':'positive_N_cubed','gram_blocks':len(data['terms']),'pure_gram_blocks':pure,'localizer_gram_blocks':len(data['terms'])-pure,'expanded_monomials':len(full),'straightenings':steps,'seconds':time.time()-start}
    print(json.dumps(result),flush=True);return result

if __name__=='__main__':
    for path in sys.argv[1:]:verify(path)
