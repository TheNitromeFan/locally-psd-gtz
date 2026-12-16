#!/usr/bin/env python3
"""Independent rational-interval audit of the three Jensen transports.

Does not use the quadratic-field class of the primary verifier. Instead it
bounds sqrt(5) between two rational numbers whose squares straddle 5.
Reads only the two JSON certificates beside this program.
"""

if not __debug__:
    raise SystemExit("Run this verifier without -O or -OO.")

import json
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
R=Path(__file__).resolve().parent
D=json.loads((R/'plucker_sign_patterns.json').read_text())
certs=json.loads((R/'transport_certificates.json').read_text())['certificates']
E=list(combinations(range(6),3));assert D['triples']==[list(e) for e in E]
lo,hi=Q(2236067977499789,10**15),Q(2236067977499790,10**15)
assert lo*lo<5<hi*hi
T=[(5816,2601),(436,195),(96,43),(36,17)]
assert sorted(c['chamber'] for c in certs)==[0,1,2]
total_checks=0
for c in certs:
    k=c['chamber'];sig=D['orbits'][k]['signature'];assert c['signature']==sig
    counts=[0]*20;allcounts=[0]*20
    for rel,dom in zip(D['relations'],sig):
        for term in rel['terms']:
            for i in term['pair']:allcounts[i]+=1
        for i in rel['terms'][dom]['pair']:counts[i]+=1
    assert allcounts==[9]*20
    exponent=[d-3 for d in counts];assert c['dominant_counts']==counts
    pos=[i for i,e in enumerate(exponent) if e>0];neg=[i for i,e in enumerate(exponent) if e<0]
    assert pos==c['positive'] and neg==c['negative']
    aa=[exponent[i] for i in pos];bb=[-exponent[j] for j in neg]
    assert aa==c['positive_exponents'] and bb==c['negative_exponents']
    U=[[Q(x) for x in row] for row in c['transport']];C=Q(c['constant'])
    assert len(U)==len(neg) and all(len(row)==len(pos) for row in U)
    assert all(sum(row)==1 and all(v>=0 for v in row) for row in U)
    assert all(sum(bb[j]*U[j][i] for j in range(len(neg)))==aa[i] for i in range(len(pos)))
    assert sum(aa)==sum(bb)==c['degree'] and C**sum(aa)<2**40
    min_margin=None
    for j,n in enumerate(neg):
        for col in E:
            a,b=T[len(set(E[n])&set(col))];a,b=C*a,C*b
            for i,p in enumerate(pos):
                ta,tb=T[len(set(E[p])&set(col))];a-=U[j][i]*ta;b-=U[j][i]*tb
            lower=a+b*(lo if b>=0 else hi)
            assert lower>0,(k,j,col)
            if min_margin is None or lower<min_margin:min_margin=lower
            total_checks+=1
    print('PASS chamber',k,'exact interval margin >',min_margin)
assert total_checks==380
print('PASS all 380 transport inequalities, exponent bookkeeping, and Jensen row/column balances.')
