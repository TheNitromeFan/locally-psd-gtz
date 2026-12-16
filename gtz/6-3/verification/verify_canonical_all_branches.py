#!/usr/bin/env python3
"""Exact canonical GTZ633 branch cover and192 rational linear exclusions.

Only the standard library is used. Every inequality row is derived here from
its mathematical formula, not loaded from unchecked coefficient metadata.
The full59049 canonical choices are partitioned into194 S6 orbits. Exact
Farkas certificates exclude192orbits;0and1 remain for other arguments.
This program alone does NOT prove GTZ633.
"""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import comb
from pathlib import Path
import json,sys

def require(test,message):
 if not test:raise ArithmeticError(message)

def derive_rows(digits,triples,pairs):
 sets=[set(I) for I in triples];allset=set(range(6));rows=[];marked=[]
 for S,choice in zip(pairs,digits):
  T=tuple(sorted(allset-set(S)))
  kinds=((3,3),(2,3),(3,2))[choice]
  for block,kind in zip((S,T),kinds):
   row=[]
   for I in sets:
    r=len(set(block)&I)
    row.append(12*comb(r,2)-4*r+1 if kind==2 else (-1)**(3-r)*5**r)
   rows.append(row)
  if choice:marked.append(S if choice==1 else T)
 for i in range(6):
  rows.append([5-18*int(i in I) for I in sets])
  rows.append([18*int(i in I)-13 for I in sets])
 for S in triples:rows.append([5-6*len(set(S)&I) for I in sets])
 for S in combinations(range(6),2):
  for a,b in ((25,45),(7,27)):
   rows.append([a-b*len(set(S)&I)+72*comb(len(set(S)&I),2) for I in sets])
 for S in marked:
  T=tuple(sorted(allset-set(S)))
  rows.append([-(-1)**(3-len(set(S)&I))*5**len(set(S)&I) for I in sets])
  for K in combinations(S,2):
   rows.append([1-6*len(set(K)&I)+36*comb(len(set(K)&I),2) for I in sets])
  for K in combinations(T,2):
   rows.append([25-30*len(set(K)&I)+36*comb(len(set(K)&I),2) for I in sets])
 return rows

def verify(path=None):
 path=Path(path) if path else Path(__file__).with_name('canonical_all_branch_certificate.json')
 data=json.loads(path.read_text());triples=list(combinations(range(6),3));pairs=[S for S in triples if 0 in S]
 require(data['triples']==list(map(list,triples)),'Tripleindexing')
 require(data['pair_representatives']==list(map(list,pairs)),'Pairindexing')
 require(data['spectral_box_facets'] is False,'Thisverifierusesnofacetextras')
 pair_index={S:i for i,S in enumerate(pairs)};powers=[3**i for i in range(10)];allset=set(range(6));actions=[]
 for perm in permutations(range(6)):
  action=[]
  for S in pairs:
   T={perm[i] for i in S};flip=0 not in T;R=tuple(sorted(allset-T if flip else T));action.append((pair_index[R],flip))
  actions.append(action)
 require(len(actions)==720,'S6size')
 seen=set();excluded=0;remaining=[];multipliers=0;zero_collected=0
 for case in data['cases']:
  digits=case['digits'];require(len(digits)==10 and all(type(d)is int and d in (0,1,2) for d in digits),'Branchdigits')
  rep=sum(p*d for p,d in zip(powers,digits));require(rep==case['representative'],'Representativeencoding')
  orbit=set()
  for action in actions:
   image=0
   for d,(target,flip) in zip(digits,action):
    if flip and d:d=3-d
    image+=powers[target]*d
   orbit.add(image)
  require(min(orbit)==rep and len(orbit)==case['size'],'Canonicalorbitmetadata')
  require(not(seen&orbit),'Orbitsoverlap');seen.update(orbit)
  C=derive_rows(digits,triples,pairs)
  if case['kind']=='excluded':
   lam=list(map(Q,case['multipliers']))
   require(len(lam)==len(C) and all(v>=0 for v in lam) and any(lam),'NonnegativeFarkasmultipliers')
   collected=[sum(lam[j]*C[j][i] for j in range(len(C))) for i in range(20)]
   require(all(v>=0 for v in collected),'Nonnegativecollectedqcoefficients')
   require(collected==list(map(Q,case['collected_coefficients'])),'Storedidentitycoefficients')
   excluded+=1;multipliers+=sum(v>0 for v in lam);zero_collected+=all(v==0 for v in collected)
  elif case['kind']=='linear_relaxation_feasible':
   q=list(map(Q,case['squared_coordinate_witness']))
   require(len(q)==20 and all(v>=0 for v in q) and sum(q)==1,'Relaxedqnormalization')
   values=[sum(Q(a)*b for a,b in zip(row,q)) for row in C]
   require(all(v<0 for v in values),'Strictlinearrelaxationfeasibility')
   require(values==list(map(Q,case['strict_constraint_values'])),'Storedqconstraintvalues')
   remaining.append(rep)
  else:raise ArithmeticError('Unknowncasetype')
 require(len(data['cases'])==194,'194canonicalorbits')
 require(seen==set(range(3**10)),'All59049assignmentscovered')
 require(excluded==192 and sorted(remaining)==[0,1],'Onlybranches0and1remain')
 print('PASS exact full59049-state cover by194 disjoint S6 orbits')
 print('PASS all canonical, interlacing, leverage, trace, and pair rows derived from formulas')
 print('PASS192 exact rational Farkas certificates')
 print('PASS exact strictly feasible linear-relaxation witnesses for remainingbranches0and1')
 print('No spectral-box facets or optimization package are used by this verifier.')
 return {'status':'PASS','orbits':194,'excluded_orbits':excluded,'remaining_orbits':remaining,'positive_multipliers':multipliers,'zero_collected_identities':zero_collected}

if __name__=='__main__':print(verify(sys.argv[1] if len(sys.argv)>1 else None))
