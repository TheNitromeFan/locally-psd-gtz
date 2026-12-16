"""Independently audit the old inequalities and exact new row consequences."""
from pathlib import Path
from fractions import Fraction as F
from math import gcd
import json,hashlib
from verify_base_constraints import verify as verify_base
HERE=Path(__file__).resolve().parent
def load(name):
 lines=(HERE/name).read_text().splitlines();rows=[tuple(map(int,s.split())) for s in lines[1:]]
 assert len(rows)==int(lines[0]) and all(len(r)==35 for r in rows)
 return rows
def verify():
 base_audit=verify_base();assert base_audit['status']=='PASS'
 base=load('base_generators.tsv');rows=load('interval_generators.tsv')
 data=json.loads((HERE/'combined_row_certificates.json').read_text());certs=data['certificates']
 assert len(base)==356 and len(rows)==372 and rows[:356]==base and len(certs)==16 and data['scale']==65536
 assert len(set(rows))==372
 multiplier_count=0
 for row,c in zip(rows[356:],certs):
  result=[F(0) for _ in range(35)];seen=set()
  for index,pair in c['multipliers']:
   assert type(index) is int and 0<=index<356 and index not in seen;seen.add(index)
   assert len(pair)==2 and all(type(z) is int for z in pair) and pair[1]>0
   lam=F(*pair);assert lam>=0;multiplier_count+=1
   for i,value in enumerate(base[index]):result[i]+=lam*value
  assert list(row)==result==c['row'] and gcd(*row)==1
  assert all(abs(x)<2**31 for x in row) and sum(map(abs,row))*65536**6<2**127
 out=dict(status='PASS',base_constraint_audit=base_audit,rows=len(rows),exact_combined_rows=len(certs),nonnegative_rational_multipliers=multiplier_count,generator_sha256=hashlib.sha256((HERE/'interval_generators.tsv').read_bytes()).hexdigest(),scope='Base356 justify the chamber and all analytic necessities. Every new row is an exact nonnegative combination valid throughout that branch; no closure of the selected cut set under symmetry is required. No global exclusion.')
 (HERE/'constraint_verification.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':print(json.dumps(verify()),flush=True)
