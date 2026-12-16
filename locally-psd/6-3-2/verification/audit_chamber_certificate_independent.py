#!/usr/bin/env python3
"""Independent exact arithmetic audit of the doubled-triangle certificate.

This program imports no primary verification code. It discovers D6 as all
permutations preserving the six-cycle, expands full group sums divided by
stabilizer sizes, and uses exponent vectors rather than monomial multisets.
Field signs use a certified rational bracket for sqrt(3), not the primary
verifier's difference-of-squares sign implementation.

Usage: python3 audit_chamber_certificate_independent.py chamber_certificate.json
Only the Python standard library and the supplied JSON file are required.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path
import json
import sys


def require(statement, label):
    if not statement:
        raise ValueError(label)


def f(a=0, b=0):
    return F(a), F(b)


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, y):
    return x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


SCALE=10**120
LOWER=isqrt(3*SCALE*SCALE)
LO, HI=F(LOWER,SCALE), F(LOWER+1,SCALE)
require(LO*LO<3<HI*HI, 'certified sqrt(3) bracket')


def positive(x):
    return x[0]+x[1]*(LO if x[1]>=0 else HI)>0


VERTICES=tuple(range(1,7))
EDGES=tuple(combinations(VERTICES,2))
INDEX={edge:i for i,edge in enumerate(EDGES)}
CYCLE={tuple(sorted((i,1+i%6))) for i in VERTICES}
GROUP=[]
for perm in permutations(VERTICES):
    image={tuple(sorted((perm[a-1],perm[b-1]))) for a,b in CYCLE}
    if image==CYCLE:
        GROUP.append(perm)
require(len(GROUP)==12,'six-cycle automorphism group has order12')


def transform_set(vertices, perm):
    return tuple(sorted(perm[v-1] for v in vertices))


def exponents(edges):
    result=[0]*15
    for edge in edges:
        result[INDEX[tuple(edge)]]+=1
    return tuple(result)


def transform_monomial(mon, perm):
    result=[0]*15
    for i, power in enumerate(mon):
        if power:
            a,b=EDGES[i]
            result[INDEX[tuple(sorted((perm[a-1],perm[b-1])))]]+=power
    return tuple(result)


def product_monomial(first, second):
    return tuple(a+b for a,b in zip(first,second))


def accumulate(poly, mon, coeff):
    value=plus(poly.get(mon,f()),coeff)
    if value==f():
        poly.pop(mon,None)
    else:
        poly[mon]=value


def relation(quad):
    a,b,c,d=quad
    return [(exponents(((a,c),(b,d))),1),
            (exponents(((a,b),(c,d))),-1),
            (exponents(((a,d),(b,c))),-1)]


def verify(path):
    data=json.loads(Path(path).read_text())
    require(data['parameters']==[6,3,2], 'parameter order')
    require(data['degree']==6, 'homogeneous degree')
    require(data['field']=={'radicand':3,'embedding':'positive'},'field')
    require(data['tau']==['-2','1'],'endpoint')
    tau=f(-2,1)
    tau2=times(tau,tau)
    require(plus(plus(tau2,times(f(4),tau)),f(1))==f(),'endpoint polynomial')
    require(positive(f(2,-1)),'tau<0')
    require(positive(f(-10,6)), 'e3(1,1,1,tau,tau)=10-6sqrt(3)<0')

    # The unsigned action preserves the displayed cyclic Plucker quadrics,
    # including rotations crossing labels6 and1 and all reflections.
    for quad in combinations(VERTICES,4):
        original=relation(quad)
        for perm in GROUP:
            transformed={transform_monomial(mon,perm):sgn for mon,sgn in original}
            target=dict(relation(transform_set(quad,perm)))
            require(transformed==target, 'D6 action on a Plucker relation')

    residual={}
    expanded=[0,0,0]
    relevant=(tuple((1,2,6)),exponents(((1,6),(1,6),(1,6),(2,4))))
    strictness_coefficient=f()
    seen=[set(),set(),set()]
    for kind,key in enumerate(('g_terms','relation_terms','remainder_terms')):
        for record in data[key]:
            coeff=f(*record['coefficient'])
            if kind!=1:
                require(positive(coeff), 'positive inequality coefficient')
            else:
                require(coeff!=f(), 'nonzero ideal coefficient')
            mon=exponents(record['monomial' if kind==2 else 'multiplier'])
            require(sum(mon)==(6 if kind==2 else 4),'input degree')
            vertices=tuple(record.get('triple',record.get('quadruple',())))
            objects=[(transform_set(vertices,p),transform_monomial(mon,p)) for p in GROUP]
            distinct=set(objects)
            require(not(seen[kind]&distinct),'disjoint stored orbits')
            seen[kind].update(distinct)
            require(12%len(distinct)==0, 'integer stabilizer size')
            stabilizer=12//len(distinct)
            scaled=(coeff[0]/stabilizer,coeff[1]/stabilizer)
            expanded[kind]+=len(distinct)
            if kind==0 and relevant in distinct:
                strictness_coefficient=plus(strictness_coefficient,coeff)

            # Full12-element sum divided by stabilizer implements exactly
            # the orbit sum in the certificate, by a different expansion.
            for image_vertices,image_mon in objects:
                if kind==0:
                    for pair in EDGES:
                        overlap=len(set(pair)&set(image_vertices))
                        factor=(f(1),tau,tau2)[overlap]
                        term=product_monomial(image_mon,exponents((pair,pair)))
                        accumulate(residual,term,times(scaled,factor))
                elif kind==1:
                    for extra,sgn in relation(image_vertices):
                        term=product_monomial(image_mon,extra)
                        accumulate(residual,term,times(scaled,f(sgn)))
                else:
                    accumulate(residual,image_mon,scaled)

    require(not residual,'independent full polynomial identity')
    require(positive(strictness_coefficient), 'positive g126*p16^3*p24 term')
    require(expanded==[1764,4560,408], 'expanded term counts')
    result={'status':'PASS','expanded_terms':expanded,
            'residual_monomials':len(residual),
            'dihedral_relation_checks':12*15,
            'strictness_term':'g126*p16^3*p24',
            'sign_method':'120-digit rational bracket, all comparisons exact'}
    print('PASS independent group discovery and180 unsigned Plucker-action identities')
    print('PASS independent coefficient signs by a rational sqrt(3) bracket')
    print('PASS independent full degree-six polynomial expansion')
    print('PASS positive g126*p16^3*p24 strictness term and zero-row obstruction')
    return result


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python3 audit_chamber_certificate_independent.py chamber_certificate.json')
    print(json.dumps(verify(sys.argv[1]),indent=2))
