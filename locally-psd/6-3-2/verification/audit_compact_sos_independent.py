#!/usr/bin/env python3
"""Independent exact audit of the S6 doubled-triangle SOS certificate.

Usage: python3 audit_compact_sos_independent.py compact_sos_certificate.json

No primary-verifier code is imported. The auditor expands all720 signed
permutations directly and uses standard-tableau straightening (nested
p_il*p_jk -> p_ik*p_jl-p_ij*p_kl), a different basis and rule from the
primary checker's noncrossing straightening. Only the standard library and
the supplied JSON are required. No floating-point proof decisions occur.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, isqrt
from pathlib import Path
from functools import lru_cache
import heapq
import json
import sys
import time


def require(statement, label):
    if not statement:
        raise ValueError(label)


def f(a=0,b=0):
    return F(a),F(b)


def add_field(x,y):
    return x[0]+y[0],x[1]+y[1]


def mul_field(x,y):
    return x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0]


SCALE=10**400
LOWER=isqrt(3*SCALE*SCALE)
LO,HI=F(LOWER,SCALE),F(LOWER+1,SCALE)
require(LO*LO<3<HI*HI,'certified rational bracket for sqrt(3)')


def positive(x):
    return x[0]+x[1]*(LO if x[1]>=0 else HI)>0


EDGES=tuple(combinations(range(6),2))
INDEX={edge:i for i,edge in enumerate(EDGES)}


def accumulate(poly,mon,coefficient):
    previous=poly.get(mon,(0,0))
    value=(previous[0]+coefficient[0],previous[1]+coefficient[1])
    if value==(0,0):
        poly.pop(mon,None)
    else:
        poly[mon]=value


@lru_cache(None)
def tableau_info(mon):
    columns=[EDGES[i] for i in mon]
    top=tuple(e[0] for e in columns)
    bottom=tuple(e[1] for e in columns)
    inversions=sum(bottom[i]>bottom[j] for i in range(len(mon)) for j in range(i+1,len(mon)))
    bad=None
    for a,(i,l) in enumerate(columns):
        for b in range(a+1,len(mon)):
            j,k=columns[b]
            if i<j<k<l:
                bad=(a,b,i,j,k,l)
                break
        if bad is not None:
            break
    return (top,-inversions),bad


def straighten(polynomial):
    """Return the standard-tableau remainder by exact Plucker substitutions."""
    pending=dict(polynomial)
    heap=[(tableau_info(mon)[0],mon) for mon in pending]
    heapq.heapify(heap)
    remainder={}
    steps=0
    while heap:
        parent_key,mon=heapq.heappop(heap)
        if mon not in pending:
            continue
        coefficient=pending.pop(mon)
        bad=tableau_info(mon)[1]
        if bad is None:
            accumulate(remainder,mon,coefficient)
            continue
        a,b,i,j,k,l=bad
        rest=mon[:a]+mon[a+1:b]+mon[b+1:]
        replacements=[(INDEX[i,k],INDEX[j,l],1),
                      (INDEX[i,j],INDEX[k,l],-1)]
        for first,second,sgn in replacements:
            child=tuple(sorted(rest+(first,second)))
            child_key=tableau_info(child)[0]
            require(child_key>parent_key,'strictly increasing tableau rewrite order')
            fresh=child not in pending
            accumulate(pending,child,(sgn*coefficient[0],sgn*coefficient[1]))
            if fresh and child in pending:
                heapq.heappush(heap,(child_key,child))
        steps+=1
    return remainder,steps


def verify(path):
    started=time.monotonic()
    data=json.loads(Path(path).read_text())
    require((data['n'],data['d'],data['k'],data['r'])==(6,3,2,4),'problem parameters')
    require(data['J']==[list(e) for e in EDGES],'variable indexing')
    require(data['tau']==['-2','1'],'endpoint')
    weights=[f(*atom['weight']) for atom in data['atoms']]
    require(all(positive(w) for w in weights),'all field weights strictly positive')
    denominator=1
    for weight in weights:
        for component in weight:
            denominator=denominator*component.denominator//gcd(denominator,component.denominator)

    seed={}
    counts={0:0,3:0}
    tau=(-2,1)
    powers=((1,0),tau,(7,-4))
    for atom,weight in zip(data['atoms'],weights):
        size=atom['sizeK']
        require(size in counts,'localizer is1 or g123')
        counts[size]+=1
        degree=4 if size==0 else 3
        polynomial={}
        parities=set()
        for term in atom['polynomial']:
            mon=tuple(term['monomial']);value=term['coefficient']
            require(len(mon)==degree and mon==tuple(sorted(mon)),'square polynomial degree/order')
            require(isinstance(value,int) and value!=0,'integer nonzero polynomial coefficient')
            require(all(0<=i<15 for i in mon),'variable indices')
            require(mon not in polynomial,'unique stored polynomial monomials')
            polynomial[mon]=value
            mask=0
            for edge in mon:
                a,b=EDGES[edge]
                mask^=(1<<a)^(1<<b)
            parities.add(mask)
        require(parities=={atom['parity']},'fixed stated coordinate parity')
        scaled=(weight[0]*denominator,weight[1]*denominator)
        require(all(v.denominator==1 for v in scaled),'denominator clearing is exact')
        scaled=tuple(int(v) for v in scaled)
        # Full ordered-pair multiplication, independently of triangular
        # square expansion and doubled off-diagonal factors.
        for first,left in polynomial.items():
            for second,right in polynomial.items():
                mon=tuple(sorted(first+second))
                coeff=(scaled[0]*left*right,scaled[1]*left*right)
                if size==0:
                    accumulate(seed,mon,coeff)
                else:
                    for e,pair in enumerate(EDGES):
                        overlap=sum(v<3 for v in pair)
                        p=powers[overlap]
                        term=tuple(sorted(mon+(e,e)))
                        accumulate(seed,term,(coeff[0]*p[0]+3*coeff[1]*p[1],coeff[0]*p[1]+coeff[1]*p[0]))
    require(counts=={0:5,3:14},'final19-atom certificate counts')
    print('PASS independent rational-bracket field signs and polynomial data',flush=True)

    symmetrized={}
    for permutation in permutations(range(6)):
        images=[];signs=[]
        for i,j in EDGES:
            a,b=permutation[i],permutation[j]
            images.append(INDEX[min(a,b),max(a,b)])
            signs.append(1 if a<b else -1)
        for mon,coeff in seed.items():
            transformed=tuple(sorted(images[e] for e in mon))
            sgn=1
            for e in mon:
                sgn*=signs[e]
            accumulate(symmetrized,transformed,(sgn*coeff[0],sgn*coeff[1]))
    require(all(len(mon)==8 for mon in symmetrized),'total degree8')
    sym_count=len(symmetrized)
    require(sym_count==9450,'full720-permutation expansion has9450 monomials')
    print('PASS direct full720-element oriented S6 sum',flush=True)
    remainder,steps=straighten(symmetrized)
    require(not remainder,'zero standard-tableau remainder')
    print('PASS independent standard-tableau reduction:',steps,'rewrites',flush=True)

    def mon(*edges):
        return tuple(sorted(INDEX[tuple(v-1 for v in e)] for e in edges))
    atom=data['atoms'][data['strictness_atom_index']]
    require(atom['sizeK']==3 and f(*atom['weight'])==f(1),'distinguished localizer and weight')
    actual={tuple(t['monomial']):t['coefficient'] for t in atom['polynomial']}
    expected={mon((1,2),(3,4),(5,6)):2,
              mon((1,2),(3,5),(4,6)):-1,
              mon((1,3),(2,4),(5,6)):-1,
              mon((1,3),(2,5),(4,6)):-1,
              mon((1,4),(2,5),(3,6)):3}
    require(actual==expected,'distinguished cubic coefficients')
    positive_form={mon((1,4),(2,5),(3,6)):1,
                   mon((1,2),(3,4),(5,6)):1,
                   mon((1,6),(2,3),(4,5)):1,
                   mon((1,6),(2,5),(3,4)):2}
    difference={m:(v,0) for m,v in actual.items()}
    for m,v in positive_form.items():
        accumulate(difference,m,(-v,0))
    strict_remainder,strict_steps=straighten(difference)
    require(not strict_remainder,'positive cyclic expansion of distinguished cubic')
    require(positive(f(-10,6)),'zero-row obstruction sign')
    require(positive(f(2,-1)),'negative endpoint for parallel-row obstruction')
    print('PASS distinguished cubic equals the stated positive cyclic expression',flush=True)
    result={'status':'PASS','atoms':len(weights),'pure_squares':counts[0],
            'localizer_squares':counts[3],'seed_monomials':len(seed),
            'signed_symmetrized_monomials':sym_count,'tableau_rewrites':steps,
            'strictness_rewrites':strict_steps,'residual_monomials':len(remainder),
            'seconds':round(time.monotonic()-started,3)}
    return result


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python3 audit_compact_sos_independent.py compact_sos_certificate.json')
    print(json.dumps(verify(sys.argv[1]),indent=2))
