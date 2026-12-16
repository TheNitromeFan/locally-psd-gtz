#!/usr/bin/env python3
"""Independent generic-matrix chart audit of a degree-four GTZ(7,3) identity.

Reads only certificate JSON. Does not import the primary verifier, any
Plucker relation, normal form, moment model, or orbit table. After direct
oriented group expansion, substitutes the determinants of [I3;X], with
twelve independent entries of X, and checks every coefficient is zero.
Positivity and generator validity are checked separately by the primary
standalone verifier; this audit independently checks the polynomial identity.
"""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import json,sys,time


def add(p,m,c):
    if c:
        p[m]=p.get(m,0)+c
        if not p[m]:del p[m]


def verify(path):
    started=time.time();data=json.loads(Path(path).read_text());J=list(combinations(range(7),3));index={I:i for i,I in enumerate(J)};seed={}
    for i in range(35):
        for j in range(i,35):add(seed,tuple(sorted((i,i,j,j))),data['gamma_numerator']*(1 if i==j else 2))
    if data.get('strict_target'):
        target=data['strict_target'];assert target['kind']=='N_minor_square';j=target['minor_index']
        for i in range(35):add(seed,tuple(sorted((i,i,j,j))),target['coefficient_numerator'])
    for raw,Q in zip(data['gram_bases'],data['gram_numerators']):
        basis=list(map(tuple,raw))
        for i,m in enumerate(basis):
            for j in range(i,len(basis)):add(seed,tuple(sorted(m+basis[j])),Q[i][j]*(1 if i==j else 2))
    for atom in data.get('square_atoms',[]):
        terms=list(zip(map(tuple,atom['basis']),atom['coefficients']));w=atom['weight_numerator']
        for i,(m,c) in enumerate(terms):
            for j in range(i,len(terms)):
                n,d=terms[j];add(seed,tuple(sorted(m+n)),w*c*d*(1 if i==j else 2))
    H=data['generator_rows']
    for atom in data['positive_atoms']:
        a,b=atom['indices'];w=atom['weight_numerator']
        if atom['kind']=='hq':
            for i,c in enumerate(H[a]):add(seed,tuple(sorted((i,i,b,b))),w*c)
        elif atom['kind']=='hh':
            for i in range(35):
                for j in range(i,35):add(seed,(i,i,j,j),w*(H[a][i]*H[b][j] if i==j else H[a][i]*H[b][j]+H[a][j]*H[b][i]))
        else:raise ArithmeticError('Unknown atom type')
    full={}
    for perm in data['group']:
        images=[]
        for I in J:
            a=[perm[i] for i in I];images.append((index[tuple(sorted(a))],(-1)**sum(a[i]>a[j] for i in range(3) for j in range(i+1,3))))
        for m,c in seed.items():
            target=[];coefficient=c
            for i in m:j,s=images[i];target.append(j);coefficient*=s
            add(full,tuple(sorted(target)),coefficient)
    units=[1<<(3*i) for i in range(12)];minors=[]
    for I in J:
        determinant={}
        for perm in permutations(range(3)):
            coefficient=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3));exponent=0
            for row,col in zip(I,perm):
                if row<3:
                    if row!=col:coefficient=0;break
                else:exponent+=units[3*(row-3)+col]
            add(determinant,exponent,coefficient)
        minors.append(determinant)
    @lru_cache(None)
    def substitute(m):
        if not m:return {0:1}
        out={}
        for a,c in substitute(m[:-1]).items():
            for b,d in minors[m[-1]].items():add(out,a+b,c*d)
        return out
    result={};count=0
    for m,c in full.items():
        for exponent,d in substitute(m).items():
            if any(((exponent>>(3*i))&7)>4 for i in range(12)):raise ArithmeticError('Chart exponent encoding')
            add(result,exponent,c*d);count+=1
    if result:raise ArithmeticError('Nonzero generic-chart polynomial coefficient')
    print('INDEPENDENT CHART AUDIT PASS branch',data['representative'],':',len(full),'Plucker monomials,',count,'chart contributions,all coefficients zero;',round(time.time()-started,3),'seconds')
    return {'status':'PASS','representative':data['representative'],'expanded_monomials':len(full),'chart_contributions':count,'chart_variables':12}


if __name__=='__main__':
    for path in sys.argv[1:]:verify(path)
