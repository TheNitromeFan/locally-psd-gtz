"""Exact coverage replay; no floating-point pruning or first-action emulation."""
from pathlib import Path
from itertools import combinations,permutations,product
from collections import deque,Counter
from array import array
from math import gcd,isqrt,prod
from fractions import Fraction as F
import json,hashlib,sys,time,gc
from branch_constraints import branch_rows
HERE=Path(__file__).resolve().parent
S=65536;SS=S*S;QMAX=S**6
J=list(combinations(range(7),3));PV=(3,4,5);XR=(0,1,2,6)
PERMS=[(p,(-1)**sum(p[a]>p[b] for a in range(3) for b in range(a+1,3))) for p in permutations(range(3))]
DIRECTIONS=((1,0),(0,1),(1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1))
def sha(path):
 digest=hashlib.sha256()
 with Path(path).open('rb') as stream:
  while chunk:=stream.read(1024*1024):digest.update(chunk)
 return digest.hexdigest()
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
 z=[x*y for x in a for y in b];return min(z),max(z)
def scale(a,c):return (c*a[0],c*a[1]) if c>=0 else (c*a[1],c*a[0])
def square(a):
 z=[x*x for x in a];return (0 if a[0]<=0<=a[1] else min(z),max(z))
def psd(A):
 return all(A[i][i]>=0 for i in range(3)) and all(A[i][i]*A[j][j]>=A[i][j]**2 for i,j in combinations(range(3),2)) and (A[0][0]*A[1][1]*A[2][2]+2*A[0][1]*A[0][2]*A[1][2]-A[0][0]*A[1][2]**2-A[1][1]*A[0][2]**2-A[2][2]*A[0][1]**2>=0)
def tighten(lo,hi):
 for unused in range(3):
  for i in range(1,9):
   lo[0]=max(lo[0],0 if lo[i]<=0<=hi[i] else min(abs(lo[i]),abs(hi[i])))
   lo[i]=max(lo[i],-hi[0]);hi[i]=min(hi[i],hi[0])
  for a,b in ((1,2),(3,6)):
   lo[a]=max(lo[a],lo[b]);hi[b]=min(hi[b],hi[a])
  if any(a>b for a,b in zip(lo,hi)):return False
 return True
def trace_contract(lo,hi):
 upper=[max(a*a,b*b) for a,b in zip(lo,hi)];total=sum(upper);changes=0
 if total<=6*SS:return 0
 for i in range(12):
  need=6*SS-total+upper[i]
  if need<=0:continue
  low=isqrt(need)
  if lo[i]>=0 and low>lo[i]:lo[i]=low;changes+=1
  elif hi[i]<=0 and -low<hi[i]:hi[i]=-low;changes+=1
 return changes
def qbounds(lo,hi):
 # Independent full six-permutation determinants of the seven-row chart.
 X=[[(lo[3*r+c],hi[3*r+c]) for c in range(3)] for r in range(4)]
 Y=X[:3]+[[(S*int(c==r),S*int(c==r)) for c in range(3)] for r in range(3)]+[X[3]]
 qlo=[];qhi=[]
 for I in J:
  det=(0,0)
  for p,sgn in PERMS:
   z=(1,1)
   for r in range(3):z=mul(z,Y[I[r]][p[r]])
   det=add(det,scale(z,sgn))
  l,u=square(det);qlo.append(l);qhi.append(min(u,QMAX))
 return qlo,qhi
def gram_intervals(lo,hi,transpose=False):
 size,inner=(4,3) if transpose else (3,4)
 out=[[None]*size for unused in range(size)]
 for i in range(size):
  for j in range(i,size):
   z=(0,0)
   for r in range(inner):
    a=3*i+r if transpose else 3*r+i;b=3*j+r if transpose else 3*r+j
    z=add(z,square((lo[a],hi[a])) if i==j else mul((lo[a],hi[a]),(lo[b],hi[b])))
   out[i][j]=out[j][i]=z
 return out
def gram_certificate(lo,hi,reason):
 if reason==-2000:return sum(max(a*a,b*b) for a,b in zip(lo,hi))<=6*SS
 C=gram_intervals(lo,hi,reason==-2002);size=len(C)
 if reason in (-2001,-2002):return max(C[i][i][1]+sum(max(map(abs,C[i][j])) for j in range(size) if j!=i) for i in range(size))<=6*SS
 if reason==-2003:
  return psd([[6*SS-C[i][i][1] if i==j else -max(map(abs,C[i][j])) for j in range(3)] for i in range(3)])
 assert reason==-2004
 K=[[add((6*SS,6*SS) if i==j else (0,0),neg(C[i][j])) for j in range(3)] for i in range(3)]
 B=[[2*K[i][i][0]-sum(K[i][k][1]-K[i][k][0] for k in range(3) if k!=i) if i==j else sum(K[i][j]) for j in range(3)] for i in range(3)]
 return psd(B)
def marked_certificate(lo,hi,reason):
 if reason==-3008:
  K={}
  for i,j in ((1,1),(1,2),(2,2)):
   z=(-SS,-SS) if i==j else (0,0)
   for r in range(4):
    a=(lo[3*r+i],hi[3*r+i]);b=(lo[3*r+j],hi[3*r+j])
    z=add(z,scale(square(a) if i==j else mul(a,b),6 if r<3 else -1))
   K[i,j]=z
  return K[1,1][0]>0 and K[2,2][0]>0 and K[1,1][0]*K[2,2][0]>max(map(abs,K[1,2]))**2
 index=-3000-reason;assert 0<=index<8
 u,v=DIRECTIONS[index];k=(-SS,-SS);t=(-(u*u+v*v)*SS,)*2;cross=(0,0)
 for r in range(4):
  a=(lo[3*r],hi[3*r]);w=add(scale((lo[3*r+1],hi[3*r+1]),u),scale((lo[3*r+2],hi[3*r+2]),v));c=6 if r<3 else -1
  k=add(k,scale(square(a),c));t=add(t,scale(square(w),c));cross=add(cross,scale(mul(a,w),c))
 return square(cross)[1]-mul(k,t)[0]<0
def constraints():
 def prim(a):
  g=gcd(*a);assert g;return tuple(x//g for x in a)
 H={prim(tuple(-x for x in row)) for row in branch_rows(1,-1)};assert len(H)==321
 H.update(prim(tuple(int(I==PV)-int(I==T) for I in J)) for T in J if T!=PV)
 H.add(prim(tuple(-6 if I==PV else int(len(set(I)&set(PV))==2) for I in J)))
 H=sorted(H);raw=list(map(int,(HERE/'interval_generators.tsv').read_text().split()));assert raw[0]==len(H)==356
 assert [tuple(raw[1+35*i:36+35*i]) for i in range(len(H))]==H
 assert max(sum(map(abs,h)) for h in H)*36*S**6<2**127
 return H
def chamber_audit():
 # A fourth-row entry larger than all marked entries catches accidental d ordering.
 X=[[2,-7,4],[-8,1,6],[5,9,-3],[12,-11,10]];count=0
 for rr in permutations(range(3)):
  for cc in permutations(range(3)):
   for bits in product((-1,1),repeat=6):
    R=(1,)+bits[:3];C=bits[3:]
    Z=[R[r]*C[c]*X[rr[r] if r<3 else 3][cc[c]] for r in range(4) for c in range(3)]
    count+=int(all(Z[i]>=0 for i in (0,1,2,3,6,9)) and Z[0]==max(map(abs,Z[:9])) and Z[1]>=Z[2] and Z[3]>=Z[6])
 assert count==1
 assert 3*37837**2<=S*S<3*37838**2
 return dict(generic_signed_permutation_images=2304,canonical_images=count,chamber_volume='16/9',fourth_row_ordered=False)
def unpack(record):return record[0],record[1],list(record[2::2]),list(record[3::2])
def pack(ident,depth,lo,hi):
 assert 0<=ident<2**31 and 0<=depth<2**31
 return array('i',[ident,depth]+[z for pair in zip(lo,hi) for z in pair])
def read_node(line):
 z=list(map(int,line.split()));assert len(z)==26
 i,d,l,h=unpack(z);assert i>=0 and d>=0 and all(-S<=a<=b<=S for a,b in zip(l,h))
 return pack(i,d,l,h)
def main():
 prefix=sys.argv[1];start=time.monotonic();H=constraints();chamber=chamber_audit();gc.disable()
 report=json.loads((HERE/f'{prefix}_report.json').read_text());assert report['propagation_passes']==0 and report['initial_boxes']==1
 lo=[-S]*12;hi=[S]*12
 for i in (0,1,2,3,6,9):lo[i]=0
 lo[0]=37837;root=pack(0,0,lo,hi)
 with (HERE/f'{prefix}_initial.tsv').open() as f:
  assert list(map(int,f.readline().split()))==[S,1];assert read_node(f.readline())==root;assert not f.read().strip()
 todo=deque([root]);terminal=[];nextid=1;counts=Counter();gram=[0]*5;marked=[0]*9;hist=[0]*len(H);trace_nodes=trace_updates=0;maxdepth=0;maxvol=0
 with (HERE/f'{prefix}_ledger.tsv').open() as f:
  assert list(map(int,f.readline().split()))==[S,1]
  for line in f:
   z=line.split();action=z[0];reason,axis,mid=map(int,z[1:4]);assert len(z)==30;logged=array('i',map(int,z[4:]));ident,depth,lo,hi=unpack(todo.pop() if report['queue_policy']=='dfs' else todo.popleft())
   maxdepth=max(maxdepth,depth);valid=tighten(lo,hi)
   if valid:
    changes=trace_contract(lo,hi);trace_nodes+=int(bool(changes));trace_updates+=changes;valid=tighten(lo,hi)
   # An O record may have contradictory intervals; parse without the nonempty check.
   assert list(logged)==list(pack(ident,depth,lo,hi))
   counts[action]+=1
   if action=='O':assert not valid and reason==-1 and axis==-1 and mid==0
   elif action=='P':
    assert valid and axis==-1 and mid==0
    if -2004<=reason<=-2000:assert gram_certificate(lo,hi,reason);gram[-2000-reason]+=1
    elif -3008<=reason<=-3000:assert marked_certificate(lo,hi,reason);marked[-3000-reason]+=1
    else:
     ql,qh=qbounds(lo,hi)
     if reason==-2:assert any(x>QMAX for x in ql);maxvol+=1
     else:
      assert 0<=reason<len(H) and all(a<=b for a,b in zip(ql,qh));assert sum(c*(b if c>0 else a) for c,a,b in zip(H[reason],ql,qh))<0;hist[reason]+=1
   elif action=='S':
    assert valid and reason==-1 and 0<=axis<12 and lo[axis]<mid<hi[axis]
    al,ah=lo[:],hi[:];bl,bh=lo[:],hi[:];ah[axis]=mid;bl[axis]=mid
    a=pack(nextid,depth+1,al,ah);b=pack(nextid+1,depth+1,bl,bh);nextid+=2
    todo.extend((b,a) if report['queue_policy']=='dfs' else (a,b))
   elif action=='T':assert valid and reason==-1;terminal.append(logged)
   else:raise AssertionError(action)
   if sum(counts.values())%25000==0:print('VERIFIED',sum(counts.values()),'FRONTIER',len(todo),'SECONDS',round(time.monotonic()-start,3),flush=True)
 assert sum(counts.values())==report['visited'] and counts['S']==report['splits'] and counts['P']==report['all_pruned'] and counts['O']==report['symmetry_order_pruned'] and len(terminal)==report['grid_terminal']
 assert gram==report['gram_prunes'] and marked==report['marked_schur_prunes'] and hist==report['constraint_prunes'] and maxdepth==report['max_depth']
 assert trace_nodes==report['trace_contracted_nodes'] and trace_updates==report['trace_coordinate_updates']
 assert maxvol==report['maxvolume_pruned'] and report['local_pruned']==0
 volume=0;depths=Counter();remaining=len(todo)+len(terminal)
 with (HERE/f'{prefix}_frontier.tsv').open() as f:
  assert list(map(int,f.readline().split()))==[S,remaining]
  for source in (todo,terminal):
   for node in source:
    assert read_node(f.readline())==node;ident,depth,lo,hi=unpack(node);volume+=prod(b-a for a,b in zip(lo,hi));depths[depth]+=1
  assert not f.read().strip()
 assert remaining==report['unresolved']
 result=dict(status='PASS_EXACT_COVERAGE',visited=report['visited'],unresolved=remaining,counts=dict(counts),frontier_depths=dict(sorted(depths.items())),frontier_box_volume=str(F(volume,S**12)),frontier_box_volume_approx=float(F(volume,S**12)),initial_enclosing_box_volume=str(F(64*(S-37837),S)),chamber=chamber,trace_contracted_nodes=trace_nodes,trace_coordinate_updates=trace_updates,gram_prunes=gram,marked_schur_prunes=marked,seconds=time.monotonic()-start,scope='Complete exact ledger replay covers all strict counterexamples in the singleton overlap-zero maximum-volume chart. Frontier is unresolved; summed enclosing-box volume is an upper bound, not a proved fraction of the chamber excluded.',hashes={n:sha(HERE/n) for n in ('verify_coverage_stream.py','branch_constraints.py','interval_generators.tsv','interval_overlap0.cpp','marked_schur.inc','pivot_radius.inc',f'{prefix}_initial.tsv',f'{prefix}_ledger.tsv',f'{prefix}_frontier.tsv',f'{prefix}_report.json')})
 (HERE/f'{prefix}_coverage_verification.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
