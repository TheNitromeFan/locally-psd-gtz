#!/usr/bin/env python3
"""Exact transfer of a checked degree-six identity to another marked family.

In v1 every unsupported localizer is bounded below by
    -max(0,-min_j h_j)*trace(Q)*N^3.
Indeed h>=-M*N, 0<=z^TQz<=trace(Q)*||z||^2<=trace(Q)*N^2.
All monomials in each localizer vector z are distinct quadratic monomials,
also after oriented coordinate permutation. The source identity and all
Gram positivity are independently checked by verify_degree6_branch.py.

In v2 a sharper bound is used when every entry of z is a distinct coordinate
square p_J^2. Then z>=0 and sum(z)<=N. We explicitly check every Q_ij<=C,
where C=max_i Q_ii, so 0<=z^TQz<=C*N^2. Consequently h*z^TQz>=-M*C*N^3.
The optional target relabeling is checked to be an actual permutation of seven
indices before the transferred generators are tested. Both versions rerun the
entire independent source-certificate verification.
"""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import hashlib,json,sys
from verify_degree4_branch import verify_generator,require
from verify_degree6_branch import verify as verify_source

def compute(source,target,method='trace'):
    require(method in ('trace','square_simplex_else_trace'),'permitted multiplier bound')
    J=list(combinations(range(7),3));idx={I:i for i,I in enumerate(J)};marked=set(map(tuple,target));invalid=[];bound=0
    for t,term in enumerate(source['terms']):
        if term['row'] is None:continue
        kind,S=source['generator_labels'][term['generator_index']]
        Q=term['gram_numerators'];trace=sum(Q[i][i] for i in range(len(Q)))
        require(all(len(mon)==2 for mon in term['basis']) and len(set(map(tuple,term['basis'])))==len(term['basis']),'distinct quadratic monomials')
        for gi,pi in enumerate(source['group']):
            T=sorted(pi[i] for i in S);row=[0]*35
            for j,I in enumerate(J):row[idx[tuple(sorted(pi[i] for i in I))]]=term['row'][j]
            try:verify_generator(row,[kind,T],marked,J)
            except ArithmeticError:
                M=max(0,-min(row));multiplier_bound=trace;bound_type='trace'
                if method=='square_simplex_else_trace' and all(a==b for a,b in term['basis']):
                    # Here z consists of distinct coordinate squares. Thus z>=0
                    # and sum(z)<=N. Check the entrywise matrix bound exactly.
                    multiplier_bound=max(Q[i][i] for i in range(len(Q)))
                    require(multiplier_bound>=0 and all(v<=multiplier_bound for rowQ in Q for v in rowQ),'entrywise simplex Gram bound')
                    bound_type='coordinate_square_simplex'
                loss=M*multiplier_bound;bound+=loss
                detail={'term_index':t,'permutation_index':gi,'mapped_subset':T,'negative_generator_bound':M,'trace_numerator':trace,'loss_numerator':loss}
                if method!='trace':detail.update(multiplier_bound_numerator=multiplier_bound,bound_type=bound_type)
                invalid.append(detail)
    positive=len(source['group'])*source['gamma_numerator'];gap=positive-bound
    return {'positive_numerator':positive,'loss_numerator':bound,'gap_numerator':gap,'denominator':source['denominator'],'invalid_terms':invalid}

def verify(path):
    path=Path(path);cert=json.loads(path.read_text());require(cert['format'] in ('gtz733_degree6_transfer_v1','gtz733_degree6_transfer_v2'),'transfer format')
    source_path=path.parent/cert['source_file'];require(source_path.name==cert['source_file'],'source basename')
    require(hashlib.sha256(source_path.read_bytes()).hexdigest()==cert['source_sha256'],'source file hash')
    verify_source(source_path);source=json.loads(source_path.read_text())
    J=list(combinations(range(7),3));idx={I:i for i,I in enumerate(J)};marked=set(map(tuple,cert['marked']))
    require(cert['representative']==sum(1<<idx[S] for S in marked),'target representative')
    require(all(set(S)&set(T) for S,T in combinations(marked,2)),'intersecting target family')
    method='trace'
    if cert['format']=='gtz733_degree6_transfer_v2':
        pi=cert['target_relabeling'];require(sorted(pi)==list(range(7)) and all(type(i) is int for i in pi),'target relabeling is a permutation')
        marked={tuple(sorted(pi[i] for i in S)) for S in marked}
        method=cert['bound_method']
    result=compute(source,marked,method);require(result==cert['bound'],'exact transferred loss accounting');require(result['gap_numerator']>0,'strict positive transferred remainder')
    print('PASS TRANSFER',source['representative'],'to',cert['representative'],'invalid terms',len(result['invalid_terms']),'positive gap',Fraction(result['gap_numerator'],result['denominator']),flush=True)
    return result

if __name__=='__main__':
    for path in sys.argv[1:]:verify(path)
