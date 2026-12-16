#!/usr/bin/env python3
"""Independent exact audit of the branch-0 degree-ten certificate.

Reads only the certificate JSON and imports only the Python standard library.
No discovery quotient, SDP data, precomputed orbit table, or primary checker
is read. Signed S6 orbits are built by breadth-first traversal using the five
adjacent transpositions. This differs from enumerating all 720 permutations.

An orbit coordinate represents the AVERAGE of one representative monomial
under oriented S6. Thus any monomial reduces to plus/minus that coordinate,
or to zero when an odd stabilizer is explicitly encountered. We expand all
integer factor squares, apply Hodge on these ordinary orbit coordinates,
and compare with explicit S6 averages of ordinary Plucker quadratic multiples.
This proves a full polynomial identity, not only an equality in a numerical
moment quotient. No Hodge relation is treated as a Plucker ideal relation.
"""
from collections import deque
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
import json,sys,time


def require(test,message):
    if not test:raise ArithmeticError(message)


def add(poly,key,value):
    if value:
        poly[key]=poly.get(key,0)+value
        if not poly[key]:del poly[key]


def sign(sequence):
    return (-1)**sum(sequence[i]>sequence[j] for i in range(len(sequence)) for j in range(i+1,len(sequence)))


def monomial(raw,degree):
    m=tuple(raw)
    require(len(m)==degree and tuple(sorted(m))==m and all(type(i) is int and 0<=i<20 for i in m),'monomial convention')
    return m


def normalize(poly):
    poly={m:c for m,c in poly.items() if c}
    if not poly:return ()
    divisor=0
    for c in poly.values():divisor=gcd(divisor,abs(c))
    if poly[min(poly)]<0:divisor=-divisor
    return tuple(sorted((m,c//divisor) for m,c in poly.items()))


def ordinary_quadrics(triples):
    """Alternating minors, derived directly from the 2-set/4-set relation."""
    idx={I:i for i,I in enumerate(triples)};relations=set()
    for A in combinations(range(6),2):
        for B in combinations(range(6),4):
            row={}
            for position,b in enumerate(B):
                if b in A:continue
                left=idx[tuple(sorted(A+(b,)))];right=idx[tuple(x for x in B if x!=b)]
                add(row,tuple(sorted((left,right))),(-1)**(position+sum(a>b for a in A)))
            row=normalize(row)
            if row:relations.add(row)
    require(len(relations)==45,'ordinary indexed Plucker relation count')
    return relations


class SignedOrbits:
    def __init__(self,triples,representatives):
        self.triples=triples;self.index={I:i for i,I in enumerate(triples)}
        self.reps=[monomial(m,10) for m in representatives];self.table={}
        self.actions=[];self.zero_orbits=0
        for k in range(5):
            perm=list(range(6));perm[k],perm[k+1]=perm[k+1],perm[k]
            action=[]
            for I in triples:
                image=tuple(perm[i] for i in I)
                action.append((self.index[tuple(sorted(image))],sign(image)))
            self.actions.append(action)
        self.star=[]
        for I in triples:
            complement=tuple(i for i in range(6) if i not in I)
            self.star.append((self.index[complement],sign(I+complement)))
        for i,(j,s) in enumerate(self.star):
            require(self.star[j]==(i,-s),'Hodge square equals minus identity on 3-vectors')
        # Hodge anticommutes with each odd row permutation on single minors,
        # so it commutes on homogeneous polynomials of even degree ten.
        for action in self.actions:
            for i in range(20):
                j,s=self.star[i];a,t=action[j]
                k,u=action[i];b,v=self.star[k]
                require(a==b and s*t==-u*v,'Hodge equivariance with adjacent transpositions')
        require(len(set(self.reps))==len(self.reps),'distinct orbit representatives')
        for i,rep in enumerate(self.reps):
            require(rep not in self.table,'duplicate signed orbit')
            orbit,zero=self.build(rep)
            require(not zero,'provided nonzero orbit has odd stabilizer')
            require(min(orbit)==rep,'lexicographic orbit representative')
            for m,s in orbit.items():self.table[m]=s*(i+1)

    @staticmethod
    def image(m,action):
        out=[];s=1
        for i in m:
            j,a=action[i];out.append(j);s*=a
        return tuple(sorted(out)),s

    def build(self,rep):
        orbit={rep:1};queue=deque([rep]);zero=False
        while queue:
            m=queue.popleft();s=orbit[m]
            for action in self.actions:
                n,t=self.image(m,action);t*=s
                if n not in orbit:orbit[n]=t;queue.append(n)
                elif orbit[n]!=t:zero=True
        return orbit,zero

    def lookup(self,m):
        value=self.table.get(m)
        if value is not None:return value
        orbit,zero=self.build(m)
        require(zero,'certificate omitted a nonzero signed orbit')
        require(not any(n in self.table for n in orbit),'new zero orbit intersects existing orbit')
        for n in orbit:self.table[n]=0
        self.zero_orbits+=1
        return 0

    def accumulate(self,column,m,c):
        if not c:return
        value=self.lookup(m)
        if value:column[abs(value)-1]+=(c if value>0 else -c)

    def hodge(self,column):
        out=[0]*len(self.reps)
        for rep,c in zip(self.reps,column):
            if not c:continue
            m,s=self.image(rep,self.star)
            self.accumulate(out,m,c*s)
        return out


def square(terms):
    out={}
    for i,(m,c) in enumerate(terms):
        for j in range(i,len(terms)):
            n,d=terms[j]
            add(out,tuple(sorted(m+n)),c*d*(1 if i==j else 2))
    return out


def verify(path=None):
    start=time.time();root=Path(__file__).resolve().parent
    path=Path(path) if path else root/'exact_branch0_degree10_certificate.json'
    data=json.loads(path.read_text());triples=list(combinations(range(6),3))
    require(data['triples']==[list(I) for I in triples],'triple indexing')
    D=[(monomial(m,4),int(c)) for m,c in data['D_terms']]
    require(dict(D)=={(1,5,12,19):1,(0,7,14,18):-1},'conic quartic')
    h=data['localizer_coefficients']
    require(h==[-(-1,5,-25,125)[len(set(I)&{0,1,2})] for I in triples],'localizer is minus L3(123)')
    target=int(data['target_coefficient']);require(target>0,'strictly positive target coefficient')
    orbits=SignedOrbits(triples,data['nonzero_orbit_representatives'])
    print('PASS independently generated',len(orbits.reps),'nonzero oriented S6 orbits with',len(orbits.table),'monomials',flush=True)
    # Verify Hodge sends the localizer to a permitted complementary localizer.
    hstar=[0]*20
    for i,a in enumerate(h):hstar[orbits.star[i][0]]+=a
    require(hstar==[-(-1,5,-25,125)[len(set(I)&{3,4,5})] for I in triples],'complementary Hodge localizer')
    Dstar={}
    for m,c in D:
        n,s=orbits.image(m,orbits.star);add(Dstar,n,c*s)
    require(Dstar=={m:-c for m,c in D},'D(*p) equals minus D(p)')
    lhs=[0]*len(orbits.reps)
    for m,c in square(D).items():
        for i in range(20):orbits.accumulate(lhs,tuple(sorted(m+(i,i))),target*c)
    atoms=data['atoms'];require(len(atoms)==70,'seventy square atoms')
    counts={'one':0,'minus_L3_123':0};pair_count=0
    for a,atom in enumerate(atoms):
        localizer=atom['localizer'];require(localizer in counts,'permitted localizer')
        counts[localizer]+=1;degree=5 if localizer=='one' else 4
        weight=int(atom['weight']);require(weight>0,'strictly positive integer atom weight')
        terms=[(monomial(m,degree),int(c)) for m,c in atom['factor']]
        require(terms and all(c for m,c in terms) and len(set(m for m,c in terms))==len(terms),'nonzero distinct factor terms')
        column=[0]*len(orbits.reps);expanded=square(terms)
        pair_count+=len(terms)*(len(terms)+1)//2
        if localizer=='one':
            for m,c in expanded.items():orbits.accumulate(column,m,c)
        else:
            for m,c in expanded.items():
                for i,b in enumerate(h):orbits.accumulate(column,tuple(sorted(m+(i,i))),c*b)
        for j,c in enumerate(column):lhs[j]+=weight*c
        if (a+1)%10==0:print('Expanded',a+1,'of70 atoms in',round(time.time()-start,2),'seconds',flush=True)
    require(counts=={'one':24,'minus_L3_123':46},'atom distribution')
    starred=orbits.hodge(lhs);lhs=[a+b for a,b in zip(lhs,starred)]
    require(orbits.hodge(starred)==[a-b for a,b in zip(lhs,starred)],'Hodge involution on even degree-ten orbit average')
    print('PASS positive atom expansion and explicit Hodge averaging',flush=True)
    relations=ordinary_quadrics(triples);rhs=[Fraction(0)]*len(orbits.reps)
    witnesses=data['ideal_witness'];require(len(witnesses)==990,'ordinary Plucker multiplier count')
    for entry in witnesses:
        q={}
        for m,c in entry['quadratic']:add(q,monomial(m,2),int(c))
        require(normalize(q) in relations,'witness quadratic is an ordinary Plucker relation')
        multiplier=monomial(entry['multiplier_monomial'],8)
        numerator,denominator=map(int,entry['coefficient']);require(denominator>0,'positive witness denominator')
        coefficient=Fraction(numerator,denominator)
        for m,c in q.items():orbits.accumulate(rhs,tuple(sorted(m+multiplier)),coefficient*c)
    require(lhs==rhs,'full oriented polynomial identity failed')
    print('PASS exact equality with',len(witnesses),'averaged ordinary Plucker quadratic multiples',flush=True)
    print('PASS positivity: S6 and Hodge preserve all twenty minus-L3 constraints; the identity group term contains positive target*N*D^2',flush=True)
    print('INDEPENDENT BRANCH-0 AUDIT PASSED in',round(time.time()-start,2),'seconds',flush=True)
    return {'status':'PASS','degree':10,'atoms':len(atoms),'atom_counts':counts,'signed_orbits':len(orbits.reps),'expanded_orbit_monomials':len(orbits.table),'witnesses':len(witnesses),'factor_pair_products':pair_count,'seconds':time.time()-start}


if __name__=='__main__':verify(*sys.argv[1:])
