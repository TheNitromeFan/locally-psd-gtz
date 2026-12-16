#!/usr/bin/env python3
"""Verify the endpoint SOS identity exactly in Q(sqrt(3)).

Usage: python3 verify_compact_sos.py [compact_sos_certificate.json]
Python standard library only. All proof decisions use integers and rational
numbers. No numerical solver or floating-point sign test is used.

The identity is the ordinary S6 average of 19 nonnegative terms: five pure
squares and fourteen triple-determinant localizers times squares. It is zero
modulo the rank-two Plucker ideal at tau=sqrt(3)-2. A distinguished localizer
polynomial is strictly nonzero in the cyclic chamber under strict endpoint
local PSD, as explained in the mathematical proof.
"""
from pathlib import Path
from fractions import Fraction
from itertools import combinations,permutations
from functools import lru_cache
from math import lcm,factorial
import json,sys,heapq,time


def require(value,message):
    if not value:raise ValueError(message)


def field_sign(a,b):
    if not b:return (a>0)-(a<0)
    if not a:return (b>0)-(b<0)
    if (a>0)==(b>0):return 1 if a>0 else -1
    cmp=(a*a>3*b*b)-(a*a<3*b*b)
    return cmp if a>0 else -cmp


def verify(path=None):
    start=time.monotonic()
    if path is None:path=Path(__file__).with_name('compact_sos_certificate.json')
    c=json.loads(Path(path).read_text())
    require((c['n'],c['d'],c['k'],c['r'])==(6,3,2,4),'wrong problem')
    require(c['tau']==['-2','1'],'wrong endpoint')
    J=list(combinations(range(6),2));idx={j:i for i,j in enumerate(J)}
    require(c['J']==[list(j) for j in J],'wrong variable order')
    weights=[tuple(Fraction(x) for x in a['weight']) for a in c['atoms']]
    require(all(field_sign(a,b)>0 for a,b in weights),'nonpositive weight')
    D=lcm(*(x.denominator for w in weights for x in w))
    P={}
    def add(poly,m,a,b):
        old=poly.get(m,(0,0));v=(old[0]+a,old[1]+b)
        if v!=(0,0):poly[m]=v
        else:poly.pop(m,None)
    powers=[(1,0),(-2,1),(7,-4)]
    pure=local=0
    for atom,(aw,bw) in zip(c['atoms'],weights):
        size=atom['sizeK'];require(size in (0,3),'wrong localizer size')
        pure+=size==0;local+=size==3
        deg=4 if not size else 3
        pol=[];pars=set()
        for term in atom['polynomial']:
            m=tuple(term['monomial']);v=term['coefficient']
            require(isinstance(v,int) and v and len(m)==deg and tuple(sorted(m))==m and all(0<=i<15 for i in m),'invalid square polynomial')
            pol.append((m,v));p=0
            for e in m:
                for j in J[e]:p^=1<<j
            pars.add(p)
        require(len({m for m,v in pol})==len(pol),'duplicate monomial in a square polynomial')
        require(len(pars)==1,'square is not invariant under coordinate signs')
        ar=int(aw*D);br=int(bw*D)
        for a,(m,v) in enumerate(pol):
            for n,w in pol[a:]:
                factor=v*w*(1 if m==n else 2)
                mm=tuple(sorted(m+n))
                if not size:add(P,mm,ar*factor,br*factor)
                else:
                    for e,edge in enumerate(J):
                        gr,gs=powers[len(set(edge)&set(range(size)))]
                        add(P,tuple(sorted(mm+(e,e))),factor*(ar*gr+3*br*gs),factor*(ar*gs+br*gr))
    print('PASS positive exact field weights:',len(weights),'atoms;',pure,'pure squares;',local,'localizer squares')
    acts=[]
    for perm in permutations(range(6)):
        images=[];signs=[]
        for i,j in J:
            a,b=perm[i],perm[j];images.append(idx[tuple(sorted((a,b)))]);signs.append(1 if a<b else -1)
        acts.append((images,signs))
    orbit_cache={};orbit_data={}
    def get_orbit(m):
        if m in orbit_cache:return orbit_cache[m]
        one={};bad=False
        for images,signs in acts:
            v=tuple(sorted(images[x] for x in m));sg=1
            for x in m:sg*=signs[x]
            if v in one and one[v]!=sg:bad=True
            one[v]=sg
        if bad:
            for v in one:orbit_cache[v]=(None,0)
            return None,0
        key=min(one);ss=one[key];data={v:sg*ss for v,sg in one.items()}
        orbit_data[key]=data
        for v,sg in data.items():orbit_cache[v]=(key,sg)
        return orbit_cache[m]
    totals={}
    for m,(a,b) in P.items():
        key,sg=get_orbit(m)
        if key is not None:add(totals,key,sg*a,sg*b)
    Q={}
    for key,(a,b) in totals.items():
        data=orbit_data[key];mult=factorial(6)//len(data)
        require(mult*len(data)==factorial(6),'bad orbit size')
        for m,sg in data.items():add(Q,m,sg*mult*a,sg*mult*b)
    print('PASS exact signed S6 symmetrization:',len(Q),'monomials')
    @lru_cache(None)
    def crossings(m):
        count=0;first=None
        for a in range(len(m)):
            i,k=J[m[a]]
            for b in range(a+1,len(m)):
                j,l=J[m[b]]
                if i<j<k<l or j<i<l<k:
                    count+=1
                    if first is None:first=(a,b)
        return count,first
    heap=[(-crossings(m)[0],m) for m in Q];heapq.heapify(heap);steps=0
    while heap:
        neg,m=heapq.heappop(heap)
        if neg==0:break
        if m not in Q:continue
        ar,br=Q.pop(m);a,b=crossings(m)[1]
        i,j,k,l=sorted(set(J[m[a]])|set(J[m[b]]))
        rest=m[:a]+m[a+1:b]+m[b+1:]
        for u,v in [((i,j),(k,l)),((i,l),(j,k))]:
            new=tuple(sorted(rest+(idx[u],idx[v])));fresh=new not in Q
            add(Q,new,ar,br)
            if fresh and new in Q:heapq.heappush(heap,(-crossings(new)[0],new))
        steps+=1
    require(not Q,'nonzero remainder modulo the Plucker ideal')
    print('PASS zero remainder after',steps,'exact Plucker rewrites')
    # Check the distinguished multiplier and its positive cyclic straightening.
    atom=c['atoms'][c['strictness_atom_index']]
    require(atom['sizeK']==3 and atom['weight']==['1','0'],'wrong strictness atom')
    actual={tuple(t['monomial']):t['coefficient'] for t in atom['polynomial']}
    def mon(*edges):return tuple(sorted(idx[tuple(i-1 for i in e)] for e in edges))
    expected={mon((1,2),(3,4),(5,6)):2,mon((1,2),(3,5),(4,6)):-1,mon((1,3),(2,4),(5,6)):-1,mon((1,3),(2,5),(4,6)):-1,mon((1,4),(2,5),(3,6)):3}
    require(actual==expected,'wrong distinguished cubic')
    @lru_cache(None)
    def straighten_monomial(m):
        first=crossings(m)[1]
        if first is None:return ((m,1),)
        a,b=first;i,j,k,l=sorted(set(J[m[a]])|set(J[m[b]]))
        rest=m[:a]+m[a+1:b]+m[b+1:];out={}
        for u,v in [((i,j),(k,l)),((i,l),(j,k))]:
            new=tuple(sorted(rest+(idx[u],idx[v])))
            for mm,cc in straighten_monomial(new):out[mm]=out.get(mm,0)+cc
        return tuple(sorted(out.items()))
    def straighten(poly):
        out={}
        for m,a in poly.items():
            for mm,b in straighten_monomial(m):out[mm]=out.get(mm,0)+a*b
        return {m:a for m,a in out.items() if a}
    five=[mon((1,2),(3,4),(5,6)),mon((1,2),(3,6),(4,5)),
          mon((1,4),(2,3),(5,6)),mon((1,6),(2,3),(4,5)),
          mon((1,6),(2,5),(3,4))]
    require(straighten(actual)==dict(zip(five,[2,1,1,2,3])),
            'wrong positive straightening of distinguished cubic')
    require(straighten({mon((1,4),(2,5),(3,6)):1})==dict.fromkeys(five,1),
            'wrong straightening of the crossing perfect matching')
    require(field_sign(10,-6)<0,'wrong zero-row elementary-symmetric obstruction')
    print('PASS distinguished cubic and crossing matching have the stated positive straightenings')
    print('PASS exact sign of 10-6*sqrt(3) for the zero-row obstruction')
    print('ALL EXACT COMPACT SOS CHECKS PASSED in',round(time.monotonic()-start,3),'seconds')
    return {'status':'PASS','atoms':len(weights),'pure_squares':pure,'localizer_squares':local,'rewriting_steps':steps}


if __name__=='__main__':verify(sys.argv[1] if len(sys.argv)>1 else None)
