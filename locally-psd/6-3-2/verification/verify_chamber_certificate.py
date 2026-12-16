#!/usr/bin/env python3
"""Verify the exact degree-six doubled-triangle chamber certificate.

Usage: python3 verify_chamber_certificate.py [chamber_certificate.json]
Python standard library only. No floating-point decisions, solvers, or search.
The default JSON input is beside this program.

All coefficients are pairs of integers representing a+b*sqrt(3), sqrt(3)>0.
This verifies the full expanded identity, its coefficient signs, the required
strictness orbit, all 171 partitions into >=3 direction classes, and the
exact sign excluding zero frame rows. The companion mathematical proof
explains how these finite checks imply global strict infeasibility.
"""
from pathlib import Path
from itertools import combinations
import json
import sys


def require(value,label):
    if not value:raise ValueError(label)


def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def sign(x):
    a,b=x
    if not b:return (a>0)-(a<0)
    if not a:return (b>0)-(b<0)
    if (a>0)==(b>0):return 1 if a>0 else -1
    comparison=(a*a>3*b*b)-(a*a<3*b*b)
    return comparison if a>0 else -comparison


EDGES=list(combinations(range(1,7),2));EI={e:i for i,e in enumerate(EDGES)}
GROUP=[{i:1+((sgn*(i-1)+shift)%6) for i in range(1,7)}
       for shift in range(6) for sgn in (1,-1)]
EP=[[EI[tuple(sorted((g[a],g[b])))] for a,b in EDGES] for g in GROUP]


def read_monomial(data,degree):
    require(len(data)==degree,'monomial degree')
    edges=[tuple(e) for e in data]
    require(all(e in EI for e in edges),'sorted edge labels')
    return tuple(sorted(EI[e] for e in edges))


def orbit(obj,mon):
    return sorted({(tuple(sorted(g[v] for v in obj)),tuple(sorted(p[i] for i in mon)))
                   for g,p in zip(GROUP,EP)})


def monomial_orbit(mon):
    return sorted({tuple(sorted(p[i] for i in mon)) for p in EP})


def accumulate(poly,mon,coefficient):
    mon=tuple(sorted(mon));value=add(poly.get(mon,(0,0)),coefficient)
    if value!=(0,0):poly[mon]=value
    elif mon in poly:del poly[mon]


def partitions(items):
    if not items:
        yield []
        return
    first,*rest=items
    for partition in partitions(rest):
        yield [[first]]+[block[:] for block in partition]
        for j in range(len(partition)):
            new=[block[:] for block in partition]
            new[j]=[first]+new[j]
            yield new


def verify(path=None):
    path=Path(path) if path is not None else Path(__file__).with_name('chamber_certificate.json')
    data=json.loads(path.read_text())
    require(data['schema']=='doubled_triangle_chamber_certificate_v1','certificate schema')
    require(data['parameters']==[6,3,2] and data['degree']==6,'parameters and degree')
    require(data['field']=={'radicand':3,'embedding':'positive'},'field embedding')
    require(data['tau']==['-2','1'],'endpoint')
    tau=(-2,1)
    require(add(add(mul(tau,tau),mul((4,0),tau)),(1,0))==(0,0),'primitive endpoint polynomial')
    powers=[(1,0),tau,mul(tau,tau)]
    require(powers==[(1,0),(-2,1),(7,-4)],'determinant coefficients')
    poly={};term_counts={};g_orbit_set=set()
    g_terms=relation_terms=remainder_terms=0
    required_mon=read_monomial([[1,2],[1,2],[1,2],[3,5]],4)
    required_orbit=set(orbit((1,2,3),required_mon))
    has_strictness_orbit=False

    for record in data['g_terms']:
        coefficient=tuple(map(int,record['coefficient']))
        require(len(coefficient)==2 and sign(coefficient)>0,'positive determinant multiplier coefficient')
        K=tuple(record['triple']);require(K in set(combinations(range(1,7),3)),'triple labels')
        mon=read_monomial(record['multiplier'],4)
        orb=orbit(K,mon)
        require(not (set(orb)&g_orbit_set),'no repeated determinant multiplier orbit')
        g_orbit_set.update(orb);g_terms+=len(orb)
        if set(orb)==required_orbit:has_strictness_orbit=True
        for KK,mm in orb:
            for j,J in enumerate(EDGES):
                val=mul(coefficient,powers[len(set(KK)&set(J))])
                accumulate(poly,mm+(j,j),val)
    require(has_strictness_orbit,'positive p12^3*p35 strictness orbit')

    relation_orbit_set=set()
    for record in data['relation_terms']:
        coefficient=tuple(map(int,record['coefficient']))
        require(len(coefficient)==2 and coefficient!=(0,0),'nonzero relation coefficient')
        Q=tuple(record['quadruple']);require(Q in set(combinations(range(1,7),4)),'quadruple labels')
        mon=read_monomial(record['multiplier'],4);orb=orbit(Q,mon)
        require(not (set(orb)&relation_orbit_set),'no repeated relation multiplier orbit')
        relation_orbit_set.update(orb);relation_terms+=len(orb)
        for (a,b,c,d),mm in orb:
            for term,sgn in (((EI[a,c],EI[b,d]),1),((EI[a,b],EI[c,d]),-1),((EI[a,d],EI[b,c]),-1)):
                accumulate(poly,mm+term,(sgn*coefficient[0],sgn*coefficient[1]))

    remainder_orbit_set=set()
    for record in data['remainder_terms']:
        coefficient=tuple(map(int,record['coefficient']))
        require(len(coefficient)==2 and sign(coefficient)>0,'positive remainder coefficient')
        mon=read_monomial(record['monomial'],6);orb=monomial_orbit(mon)
        require(not (set(orb)&remainder_orbit_set),'no repeated remainder orbit')
        remainder_orbit_set.update(orb);remainder_terms+=len(orb)
        for mm in orb:accumulate(poly,mm,coefficient)
    require(not poly,'full expanded degree-six polynomial identity')

    # With nonzero frame rows, the zero pattern of p_ij records equal directions.
    strictness_mons=monomial_orbit(required_mon)
    partition_count=0
    for partition in partitions(list(range(1,7))):
        if len(partition)<3:continue
        labels={v:j for j,block in enumerate(partition) for v in block}
        require(any(all(labels[EDGES[e][0]]!=labels[EDGES[e][1]] for e in mon)
                    for mon in strictness_mons),'strictness orbit covers >=3 direction classes')
        partition_count+=1
    require(partition_count==171,'direction partition count')
    # If a row vanishes, the remaining 5x5 matrix has spectrum 1^3,tau^2.
    e3=add(add((1,0),mul((6,0),tau)),mul((3,0),mul(tau,tau)))
    require(e3==(10,-6) and sign(e3)<0,'zero-row exclusion by negative e3')
    require(sign(tau)<0,'three-parallel-row exclusion uses negative tau')

    result={'status':'PASS','field':'Q(sqrt(3)), positive embedding','degree':6,
            'g_orbits':len(data['g_terms']),'g_terms_after_orbit_expansion':g_terms,
            'relation_orbits':len(data['relation_terms']),'relation_terms_after_orbit_expansion':relation_terms,
            'remainder_orbits':len(data['remainder_terms']),'remainder_monomials':remainder_terms,
            'direction_partitions_checked':partition_count,'identity_residual_monomials':len(poly)}
    print('PASS exact endpoint and positive embedding')
    print('PASS all multiplier and remainder coefficient signs')
    print('PASS complete expanded degree-six polynomial identity')
    print('PASS required strictness orbit and all 171 direction partitions')
    print('PASS exact zero-row obstruction e3=10-6*sqrt(3)<0')
    print('ALL EXACT CHAMBER CERTIFICATE CHECKS PASSED')
    return result


if __name__=='__main__':
    if len(sys.argv)>2:raise SystemExit('Usage: verify_chamber_certificate.py [chamber_certificate.json]')
    print(json.dumps(verify(sys.argv[1] if len(sys.argv)==2 else None),indent=2))
