#!/usr/bin/env python3
"""Exact degree-six infeasibility certificate at (n,d,k)=(6,2,2), tau=-2/3.

Run: python verify_certificate.py [certificate.json]
Only Python's standard library is required. All polynomial computations use
integers. The checker does not use a solver or assume dihedral symmetry.
The spectral-to-Plucker reduction is a separate mathematical argument.
"""
import argparse
import hashlib
import json
import re
from itertools import combinations,combinations_with_replacement
from pathlib import Path

EDGES=list(combinations(range(1,7),2))
INDEX={e:i for i,e in enumerate(EDGES)}
QUADRUPLES=list(combinations(range(1,7),4))

def require(condition,message):
 if not condition:raise ValueError(message)

def exact_json(text):
 def unique(pairs):
  out={}
  for k,v in pairs:
   require(k not in out,'Duplicate JSON key.');out[k]=v
  return out
 def reject(token):raise ValueError('Noninteger JSON number.')
 return json.loads(text,object_pairs_hook=unique,parse_float=reject,parse_constant=reject)

def multiply(left,right):
 out={}
 for a,x in left.items():
  for b,y in right.items():
   m=tuple(sorted(a+b));out[m]=out.get(m,0)+x*y
 return out

def add(left,right,factor=1):
 out=left.copy()
 for m,c in right.items():out[m]=out.get(m,0)+factor*c
 return out

def build_polynomials():
 T=[[37 if e==f else -3 if set(e)&set(f) else 27 for f in EDGES] for e in EDGES]
 N=[[4 if e==f else -6 if set(e)&set(f) else 9 for f in EDGES] for e in EDGES]
 for A,B in [(N,T),(T,N)]:
  for i in range(15):
   for j in range(15):
    require(sum(A[i][k]*B[k][j] for k in range(15))==(1750 if i==j else 0),'Inverse identity failed.')
 Ys=[{(j,):v for j,v in enumerate(row)} for row in T];Hs=[];Fs=[]
 for i,j,k,l in QUADRUPLES:
  H=multiply(Ys[INDEX[i,k]],Ys[INDEX[j,l]])
  H=add(H,multiply(Ys[INDEX[i,j]],Ys[INDEX[k,l]]),-1)
  H=add(H,multiply(Ys[INDEX[i,l]],Ys[INDEX[j,k]]),-1)
  four=multiply(multiply(Ys[INDEX[i,j]],Ys[INDEX[k,l]]),multiply(Ys[INDEX[i,l]],Ys[INDEX[j,k]]))
  Hs.append(H);Fs.append(add(multiply(H,H),four,-4))
 return Hs,Fs

def verify(certificate):
 expected={'a_numerator':2,'a_denominator':3,'degree':6,'T_integer_entries':[37,-3,27],'T_scale':1,'normalization':'Use y=T_integer*w; all H,F polynomials are evaluated on unscaled integer T.','edge_order':list(map(list,EDGES)),'quadruple_order':list(map(list,QUADRUPLES)),'H_multiplier_degree':4,'F_multiplier_degree':2}
 require(type(certificate) is dict and set(certificate)==set(expected)|{'H','F'},'Unexpected schema.')
 def strict_equal(a,b):
  if type(a) is not type(b):return False
  if isinstance(a,list):return len(a)==len(b) and all(strict_equal(x,y) for x,y in zip(a,b))
  return a==b
 for k,v in expected.items():require(strict_equal(certificate[k],v),'Incorrect metadata: '+k)
 Hs,Fs=build_polynomials();polynomial={};updates=0
 for kind,degree,sources in [('H',4,Hs),('F',2,Fs)]:
  require(type(certificate[kind]) is list,'Multiplier records must be lists.');seen=set()
  for record in certificate[kind]:
   require(type(record) is dict and set(record)=={'quadruple_index','monomial','coefficient'},'Invalid record.')
   raw=record['coefficient'];require(type(raw) is str and re.fullmatch(r'-?[1-9][0-9]*',raw) is not None,'Noncanonical coefficient.')
   c=int(raw);q=record['quadruple_index'];m=record['monomial']
   require(type(q) is int and 0<=q<15,'Invalid quadruple.')
   require(type(m) is list and len(m)==degree and all(type(i) is int and 0<=i<15 for i in m),'Invalid monomial.')
   require(m==sorted(m),'Noncanonical monomial.');m=tuple(m)
   require((q,m) not in seen,'Duplicate record.');seen.add((q,m))
   require(kind!='H' or c>0,'Negative inequality multiplier.')
   for n,v in sources[q].items():
    key=tuple(sorted(m+n));polynomial[key]=polynomial.get(key,0)+c*v;updates+=1
 negative=zero=0;example=None;stream=hashlib.sha256()
 for m in combinations_with_replacement(range(15),6):
  c=polynomial.get(m,0);require(c<=0,'Positive output coefficient.')
  if c<0:
   negative+=1
   if example is None:example={'monomial':list(m),'coefficient':str(c)}
  else:zero+=1
  stream.update((','.join(map(str,m))+':'+str(c)+'\n').encode('ascii'))
 require(negative>0 and negative+zero==38760,'Wrong output coefficient count or zero certificate.')
 require(all(len(m)==6 and all(0<=i<15 for i in m) for m in polynomial),'Wrong output support.')
 return {'status':'PASS','verified':True,'inverse_identity_scalar':1750,'degree':6,'variables':15,'quadruples':15,'H_multiplier_terms':len(certificate['H']),'F_multiplier_terms':len(certificate['F']),'negative_coefficients':negative,'zero_coefficients':zero,'positive_coefficients':0,'touched_monomials':len(polynomial),'coefficient_updates':updates,'coefficient_stream_sha256':stream.hexdigest(),'coefficient_stream_format':'Sorted variable-index tuples of length six in lexicographic order; comma-separated indices, colon, signed decimal coefficient, LF, including zero coefficients.','negative_example':example}

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('certificate',nargs='?',type=Path,default=Path(__file__).with_name('certificate.json'));p.add_argument('--report',type=Path);args=p.parse_args()
 data=args.certificate.read_bytes();report=verify(exact_json(data.decode('utf-8')));report['certificate_sha256']=hashlib.sha256(data).hexdigest()
 if args.report:args.report.write_text(json.dumps(report,indent=2)+'\n')
 display={k:v for k,v in report.items() if k!='negative_example'};display['negative_example_monomial']=report['negative_example']['monomial'];display['negative_example_coefficient_digits']=len(report['negative_example']['coefficient'].lstrip('-'));print(json.dumps(display,indent=2))

if __name__=='__main__':main()
