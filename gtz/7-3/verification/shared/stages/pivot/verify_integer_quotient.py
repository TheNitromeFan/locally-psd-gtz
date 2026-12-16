"""Finite equivalence checks for exact integer-only outward interval division."""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import random,json,time,hashlib
from two_minor_reference import quotient_enclosure
HERE=Path(__file__).resolve().parent

def quotient_enclosure_integer(numerator,denominator):
    assert numerator[0]<=numerator[1] and denominator[0]<=denominator[1]
    if denominator[0]<=0<=denominator[1]:return None
    pairs=[(n,d) for n in numerator for d in denominator]
    return min(n//d for n,d in pairs),max(-((-n)//d) for n,d in pairs)

def main():
    start=time.time();cases=[];rng=random.Random(180606);S=65536
    for a,b in combinations_with_replacement(range(-8,9),2):
        for c,d in combinations_with_replacement(range(-4,5),2):cases.append(((a,b),(c,d)))
    limits=[-2*S*S,-S*S,-1,0,1,S*S,2*S*S]
    denominators=[-S,-S+1,-1,0,1,S-1,S]
    for _ in range(20000):
        n=tuple(sorted(rng.choice(limits) if rng.randrange(2) else rng.randint(-2*S*S,2*S*S) for i in range(2)))
        d=tuple(sorted(rng.choice(denominators) if rng.randrange(2) else rng.randint(-S,S) for i in range(2)))
        cases.append((n,d))
    counts=Counter()
    for n,d in cases:
        assert quotient_enclosure_integer(n,d)==quotient_enclosure(n,d)
        counts['zero_containing' if d[0]<=0<=d[1] else 'positive' if d[0]>0 else 'negative']+=1
    result=dict(status='PASS',scope='Exact integer formula equals the Fraction reference on finite adversarial cases. General proof: floor and ceiling are monotone, so floor(min ratios)=min(floor ratios), and ceil(max ratios)=max(ceil ratios). Python // gives floor for either denominator sign; ceil(n/d)=-floor(-n/d). No search replay or mutation of agent files.',cases=len(cases),branches=dict(counts),reference_sha256=hashlib.sha256((HERE/'two_minor_reference.py').read_bytes()).hexdigest(),seconds=time.time()-start)
    (HERE/'integer_quotient_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))

if __name__=='__main__':main()
