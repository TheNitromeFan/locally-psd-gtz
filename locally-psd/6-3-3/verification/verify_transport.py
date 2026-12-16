#!/usr/bin/env python3
"""Verify three exact Jensen/AM-GM obstructions using only Python stdlib.

The supporting mathematical argument is given in the proof.  This program
checks every finite equality and ordered-field inequality in the certificate.
No optimizer and no floating-point arithmetic are used in verification.
"""

if not __debug__:
    raise SystemExit("Run this verifier without -O or -OO.")

from fractions import Fraction as Q
from pathlib import Path
import json
from prove_product_inequality import F

ROOT=Path(__file__).resolve().parent

def verify():
    data=json.loads((ROOT/'plucker_sign_patterns.json').read_text())
    certificates=json.loads((ROOT/'transport_certificates.json').read_text())['certificates']
    E=list(map(set,data['triples']))
    t=[F(5816,2601),F(436,195),F(96,43),F(36,17)]
    T=[[t[len(e&f)] for f in E] for e in E]
    total=[0]*20
    for rel in data['relations']:
        for term in rel['terms']:
            for i in term['pair']:total[i]+=1
    assert total==[9]*20
    assert {c['chamber'] for c in certificates}=={0,1,2}
    checks=0
    for cert in certificates:
        chamber=cert['chamber']
        assert cert['signature']==data['orbits'][chamber]['signature']
        counts=[0]*20
        for rel,dominant in zip(data['relations'],cert['signature']):
            for i in rel['terms'][dominant]['pair']:counts[i]+=1
        assert counts==cert['dominant_counts']
        c=[i-3 for i in counts]
        positive=[i for i,v in enumerate(c) if v>0]
        negative=[i for i,v in enumerate(c) if v<0]
        assert positive==cert['positive'] and negative==cert['negative']
        a=[c[i] for i in positive];b=[-c[j] for j in negative]
        assert a==cert['positive_exponents'] and b==cert['negative_exponents']
        assert sum(c)==0 and all(v==3 for v in b)
        U=[[Q(u) for u in row] for row in cert['transport']]
        if 'common_denominator' in cert:
            den=cert['common_denominator']
            assert den>0
            assert [[Q(v,den) for v in row] for row in cert['integer_numerators']]==U
        C=Q(cert['constant']);degree=sum(a)
        assert degree==sum(b)==cert['degree']
        assert len(U)==len(negative) and all(len(row)==len(positive) for row in U)
        assert all(u>=0 for row in U for u in row)
        assert all(sum(row)==1 for row in U)
        assert all(sum(b[j]*U[j][i] for j in range(len(negative)))==a[i] for i in range(len(positive)))
        for j,n in enumerate(negative):
            for k in range(20):
                gap=C*T[n][k]-sum((U[j][i]*T[p][k] for i,p in enumerate(positive)),F())
                assert gap>0,(chamber,j,k,gap)
                checks+=1
        assert C**degree < 2**40
        print(f'PASS chamber {chamber}: exact rational transport, C={C}, degree={degree}, C^degree<2^40')
    print(f'PASS all {checks} exact Q(sqrt(5)) transport inequalities and all row/column identities')
    return {'chambers':3,'field_inequalities':checks,'status':'PASS'}

if __name__=='__main__':verify()
