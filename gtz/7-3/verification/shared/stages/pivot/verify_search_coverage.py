"""Verify complete search coverage with Python arbitrary-precision integers.

Every split, canonical-chamber contraction, rejection, and retained leaf is
checked. Singleton overlap-one has no endpoint neighborhood exclusions.
"""
from pathlib import Path
from itertools import combinations,permutations
from collections import deque,Counter
from array import array
from compact_initial import load_initial
from fractions import Fraction as F
import json,sys,time,hashlib
from math import prod,isqrt
HERE=Path(__file__).resolve().parent

def filehash(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):h.update(block)
    return h.hexdigest()

def tighten(lo,hi):
    lo=list(lo);hi=list(hi)
    for _ in range(3):
        for a,b in ((0,3),(6,9),(1,2)):
            lo[a]=max(lo[a],lo[b]);hi[b]=min(hi[b],hi[a])
        if any(a>b for a,b in zip(lo,hi)):return False,lo,hi
    return True,lo,hi

def mul(a,b):
    values=[x*y for x in a for y in b];return min(values),max(values)

def trace_contract(lo,hi,S):
    lo=list(lo);hi=list(hi);squares=[max(a*a,b*b) for a,b in zip(lo,hi)];total=sum(squares);threshold=6*S*S;changes=0
    if total<=threshold:return lo,hi,changes
    for i,u in enumerate(squares):
        required=threshold-(total-u)
        if required<=0:continue
        assert required<=u
        bound=isqrt(required);assert bound*bound<=required<(bound+1)**2
        if lo[i]>=0 and bound>lo[i]:lo[i]=bound;changes+=1
        elif hi[i]<=0 and -bound<hi[i]:hi[i]=-bound;changes+=1
    return lo,hi,changes

DIRECTIONS=((1,0),(0,1),(1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1))
def schur_reason(lo,hi,S):
    def plus(a,b):return a[0]+b[0],a[1]+b[1]
    def times(c,a):return (c*a[0],c*a[1]) if c>=0 else(c*a[1],c*a[0])
    def square(a):return (0 if a[0]<=0<=a[1] else min(x*x for x in a),max(x*x for x in a))
    X=[[(lo[3*r+c],hi[3*r+c]) for c in range(3)] for r in range(4)];weights=(6,6,-1,-1)
    k=(6*S*S,6*S*S)
    for weight,row in zip(weights,X):k=plus(k,times(weight,square(row[0])))
    assert k[0]>=4*S*S
    for index,w in enumerate(DIRECTIONS):
        constant=-sum(a*a for a in w)*S*S;t=(constant,constant);cross=(0,0)
        for weight,row in zip(weights,X):
            dot=plus(times(w[0],row[1]),times(w[1],row[2]))
            t=plus(t,times(weight,square(dot)));cross=plus(cross,times(weight,mul(row[0],dot)))
        # Check the full interval product independently, including signs.
        upper=max(a*a for a in cross)-min(a*b for a in k for b in t)
        if upper<0:return -3000-index
    return -1

def gram_reason(lo,hi,S):
    upper_squares=[max(a*a,b*b) for a,b in zip(lo,hi)];threshold=6*S*S
    if sum(upper_squares)<=threshold:return -2000
    X=[[(lo[3*r+c],hi[3*r+c]) for c in range(3)] for r in range(4)]
    for reason,vectors in [(-2001,list(zip(*X))),(-2002,X)]:
        rows=[]
        for i,v in enumerate(vectors):
            row=sum(max(a*a,b*b) for a,b in v)
            for j,w in enumerate(vectors):
                if i==j:continue
                intervals=[mul(a,b) for a,b in zip(v,w)]
                row+=max(abs(sum(a for a,b in intervals)),abs(sum(b for a,b in intervals)))
            rows.append(row)
        if max(rows)<=threshold:return reason
    vectors=list(zip(*X));M=[[0]*3 for _ in range(3)]
    for i,v in enumerate(vectors):
        M[i][i]=threshold-sum(max(a*a,b*b) for a,b in v)
        for j in range(i+1,3):
            intervals=[mul(a,b) for a,b in zip(v,vectors[j])]
            M[i][j]=M[j][i]=-max(abs(sum(a for a,b in intervals)),abs(sum(b for a,b in intervals)))
    # Independent generic permutation determinants, rather than the C++ formula.
    for size in range(1,4):
        for indices in combinations(range(3),size):
            determinant=0
            for p in permutations(range(size)):
                sign=(-1)**sum(p[i]>p[j] for i in range(size) for j in range(i+1,size))
                determinant+=sign*prod(M[indices[i]][indices[p[i]]] for i in range(size))
            if determinant<0:return -1
    return -2003
from all_triple_gram_reference import intervals,midpoint_radius_twice,psd
def pivot_radius_reason(lo,hi,S):
    L,U=intervals(lo,hi,(2,3,4),S)
    return -2004 if psd(midpoint_radius_twice(L,U)) else -1

J=list(combinations(range(7),3))
PERMS=[(p,(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))) for p in permutations(range(3))]
def qbounds_reference(lo,hi,S):
    PV=(2,3,4);XR=(0,1,5,6)
    Y=[[((S,S) if PV.index(r)==c else(0,0)) if r in PV else(lo[3*XR.index(r)+c],hi[3*XR.index(r)+c]) for c in range(3)] for r in range(7)]
    ql=[];qh=[]
    for tri in J:
        lower=upper=0
        for p,sign in PERMS:
            a,b=mul(mul(Y[tri[0]][p[0]],Y[tri[1]][p[1]]),Y[tri[2]][p[2]])
            if sign<0:a,b=-b,-a
            lower+=a;upper+=b
        ql.append(0 if lower<=0<=upper else min(lower**2,upper**2));qh.append(min(max(lower**2,upper**2),S**6))
    return ql,qh

from q_intervals import qbounds
import two_minor_reference as _minor_reference
from verify_integer_quotient import quotient_enclosure_integer
_minor_reference.quotient_enclosure=quotient_enclosure_integer
all_two_minors=_minor_reference.all_two_minors

PV=(2,3,4);XR=(0,1,5,6)
EXCHANGE=[J.index(tuple(sorted((XR[r],*(p for j,p in enumerate(PV) if j!=c))))) for r in range(4) for c in range(3)]

def read_witness(stream):
    line=stream.readline()
    if not line:return None
    values=list(map(int,line.split()));assert len(values)>=3
    node,phase,n=values[:3];assert node>=0 and phase>=0 and n>=0 and len(values)==3+4*n
    return node,phase,[tuple(values[k:k+4]) for k in range(3,len(values),4)]

def feedback_from_witness(lo,hi,S,H,sparse,steps):
    """Check sufficient row-update implications without emulating discovery."""
    ql,qh=qbounds(lo,hi,S);limit=S**6
    assert all(0<=a<=b<=limit for a,b in zip(ql,qh))
    previous_row=None;upper=None
    for row,i,lower,value in steps:
        assert 0<=row<len(H) and 0<=i<35 and lower in(0,1)
        coeff=H[row][i]
        if row!=previous_row:
            upper=sum(c*(qh[j] if c>0 else ql[j]) for j,c in sparse[row]);previous_row=row
        # A valid update by this row changes qlo only for c>0, or qhi
        # only for c<0. Its own support upper bound is therefore invariant.
        assert upper>=0,'A feedback chain may not conceal a scalar contradiction'
        if lower:
            assert coeff>0 and ql[i]<value<=qh[i]
            assert coeff*value<=coeff*qh[i]-upper
            ql[i]=value
        else:
            a=-coeff;assert a>0 and ql[i]<=value<qh[i]
            assert a*value>=a*ql[i]+upper
            qh[i]=value
    unit=S**4;newlo=list(lo);newhi=list(hi);changes=0
    for i,j in enumerate(EXCHANGE):
        lower=isqrt(ql[j]//unit);floor_upper=isqrt(qh[j]//unit)
        upper=floor_upper+int(floor_upper*floor_upper*unit<qh[j])
        assert lower*lower*unit<=ql[j]<(lower+1)**2*unit
        assert upper*upper*unit>=qh[j] and (upper==0 or (upper-1)**2*unit<qh[j])
        a=max(lo[i],-upper);b=min(hi[i],upper)
        if a>=0:a=max(a,lower)
        elif b<=0:b=min(b,-lower)
        if (a,b)!=(lo[i],hi[i]):changes+=1
        newlo[i]=a;newhi[i]=b
    newlo,newhi,minor_changes=all_two_minors(newlo,newhi,ql,qh,S)
    changes+=minor_changes
    assert changes>0,'Only actual coordinate contractions belong in the witness stream'
    return newlo,newhi,changes

def polynomial_reason(lo,hi,S,H,passes,initial=None,sparse=None):
    ql,qh=qbounds(lo,hi,S) if initial is None else initial
    if max(ql)>S**6:return -2
    for step in range(passes+1):
        changed=False
        for index,terms in enumerate(sparse):
            upper=sum(c*(qh[i] if c>0 else ql[i]) for i,c in terms)
            if upper<0:return index
            if step==passes:continue
            for i,c in terms:
                aa=abs(c)
                if not aa or upper>=aa*(qh[i]-ql[i]):continue
                gap=(upper+aa-1)//aa
                if c>0:
                    bound=qh[i]-gap
                    if bound>ql[i]:ql[i]=bound;changed=True
                else:
                    bound=ql[i]+gap
                    if bound<qh[i]:qh[i]=bound;changed=True
        if not changed:break
    return -1

def decode_node(row):
    assert len(row)==26
    ident,depth=row[:2];return ident,depth,row[2::2],row[3::2]
def read_nodes(path):
    with path.open() as f:
        S,n=map(int,next(f).split());nodes=[decode_node(list(map(int,line.split()))) for line in f]
    assert len(nodes)==n;return S,nodes

def pack_node(node):
    ident,depth,lo,hi=node
    assert 0<=ident<2**31 and 0<=depth<2**31
    result=array('i',[ident,depth,*[v for pair in zip(lo,hi) for v in pair]])
    assert result.itemsize==4 and len(result)==26
    return result

def unpack_node(packed):
    return decode_node(list(packed))

def main():
    start=time.time();prefix=sys.argv[1] if len(sys.argv)>1 else 'pilot_100k'
    report=json.loads((HERE/f'{prefix}_report.json').read_text());S,initial_count,queue,initial_grid_volume=load_initial(HERE/f'{prefix}_initial.tsv')
    from verify_constraints import verify
    constraint_audit=verify();assert constraint_audit['status']=='PASS'
    from verify_schur_bounds import audit
    assert audit()['status']=='PASS'
    gtext=(HERE/'interval_generators.tsv').read_text();lines=gtext.splitlines();H=[list(map(int,line.split())) for line in lines[1:]]
    assert len(H)==int(lines[0]) and all(len(row)==35 for row in H)
    sparse=[[(i,c) for i,c in enumerate(h) if c] for h in H]
    pivot={2,3,4};trace_row=[-6 if set(I)==pivot else int(len(set(I)&pivot)==2) for I in J]
    assert trace_row in H
    assert S==65536 and report['grid_denominator']==S and report['local_centers']==0 and report['smallest_local_radius']=='none'
    assert 6*S**3<2**63 and 632*S**6<2**127 and max(sum(abs(c) for c in h) for h in H)*S**6<2**127
    assert report['initial_boxes']==initial_count
    if report['domain']=='full singleton overlap-one max-volume chamber':
        assert initial_count==1
        initial_root=unpack_node(queue[0]);assert initial_root[1]==0
        expected_lo=[0 if i in (0,1,2,3,6,9) else -S for i in range(12)]
        assert initial_root[2:]==(expected_lo,[S]*12)
    custom_initial_local=0
    terminal=[];nextid=initial_count;count=Counter();hist=Counter();maxdepth=0
    dfs=report.get('queue_policy','bfs')=='dfs'
    witness_path=HERE/f'{prefix}_q_witness.tsv';witness_stream=witness_path.open()
    witness_scale,feedback_limit=map(int,next(witness_stream).split())
    assert witness_scale==S and feedback_limit==report['q_feedback_limit']==2
    next_witness=read_witness(witness_stream)
    with (HERE/f'{prefix}_ledger.tsv').open() as f:
        assert list(map(int,next(f).split()))==[S,initial_count]
        for line in f:
            fields=line.split();action=fields[0];reason,axis,mid=map(int,fields[1:4]);logged=decode_node(list(map(int,fields[4:])))
            assert queue;ident,depth,lo,hi=unpack_node(queue.pop() if dfs else queue.popleft());maxdepth=max(maxdepth,depth)
            valid,lo,hi=tighten(lo,hi)
            if valid:
                lo,hi,changes=trace_contract(lo,hi,S)
                if changes:count['trace_nodes']+=1;count['trace_coordinates']+=changes
                still_valid,lo,hi=tighten(lo,hi);assert still_valid
            phase=0
            while next_witness is not None and next_witness[0]==ident:
                assert valid and next_witness[1]==phase and phase<feedback_limit
                steps=next_witness[2]
                lo,hi,changes=feedback_from_witness(lo,hi,S,H,sparse,steps)
                valid,lo,hi=tighten(lo,hi)
                count['q_phases']+=1;count['q_coordinates']+=changes;count['q_updates']+=len(steps)
                phase+=1;next_witness=read_witness(witness_stream)
            if phase:count['q_nodes']+=1
            assert logged==(ident,depth,lo,hi)
            if action=='O':assert not valid and (reason,axis,mid)==(-1,-1,0)
            else:
                assert valid
                if action=='P':
                    assert axis==-1 and mid==0
                    if reason<=-3000:
                        assert schur_reason(lo,hi,S)==reason;count[f'schur{reason}']+=1
                    elif reason<=-2000:
                        assert (pivot_radius_reason(lo,hi,S) if reason==-2004 else gram_reason(lo,hi,S))==reason;count[f'gram{reason}']+=1
                    elif reason<=-1000:
                        raise AssertionError('No local exclusions are valid in this chart')
                    else:
                        ql,qh=qbounds(lo,hi,S)
                        if reason==-2:
                            assert max(ql)>S**6;count['maxvol']+=1
                        else:
                            assert 0<=reason<len(H)
                            upper=sum(c*(qh[i] if c>0 else ql[i]) for i,c in sparse[reason])
                            if upper<0:count['direct_linear']+=1
                            else:
                                assert polynomial_reason(lo,hi,S,H,report['propagation_passes'],(ql,qh),sparse)==reason
                                count['propagated_linear']+=1
                            hist[reason]+=1
                elif action in ('S','T'):
                    widths=[b-a for a,b in zip(lo,hi)];first=depth%12 if report['branch_policy']=='cyclic' else 0
                    order=[(first+i)%12 for i in range(12)] if report['branch_policy']=='cyclic' else list(range(12))
                    chosen=max(order,key=lambda i:widths[i]);assert axis==chosen
                    # Search does not need to prove that an unresolved box
                    # survives every possible rejection; retaining it is safe.
                    if action=='T':assert max(widths)<=1 and mid==0;terminal.append(logged)
                    else:
                        assert lo[axis]<mid<hi[axis] and widths[axis]>1
                        total=lo[axis]+hi[axis];expected=total//2 if total>=0 else-((-total)//2)
                        if expected==lo[axis]:expected+=1
                        assert mid==expected
                        left_hi=list(hi);left_hi[axis]=mid;right_lo=list(lo);right_lo[axis]=mid
                        left=(nextid,depth+1,list(lo),left_hi);right=(nextid+1,depth+1,right_lo,list(hi))
                        queue.extend(pack_node(child) for child in ((right,left) if dfs else(left,right)));nextid+=2
                else:raise AssertionError(action)
            count[action]+=1
            if sum(count[k] for k in ('O','P','S','T'))%10000==0:print('REPLAY',sum(count[k] for k in ('O','P','S','T')),'QUEUE',len(queue),'QPHASES',count['q_phases'],'SECONDS',round(time.time()-start,2),file=sys.stderr,flush=True)
    assert next_witness is None and witness_stream.readline()==''
    witness_stream.close()
    # Stream the saved frontier against the reconstructed queue. Holding a
    # second full Python copy of a million-node frontier is unnecessary.
    unresolved_count=len(queue)+len(terminal);frontier_grid_volume=0;terminal_used=0;frontier_read=0
    with (HERE/f'{prefix}_frontier.tsv').open() as f:
        S2,n=map(int,next(f).split());assert S2==S and n==unresolved_count
        for line in f:
            node=decode_node(list(map(int,line.split())));frontier_read+=1
            if queue:expected_node=unpack_node(queue.popleft())
            else:assert terminal_used<len(terminal);expected_node=terminal[terminal_used];terminal_used+=1
            assert node==expected_node
            frontier_grid_volume+=prod(b-a for a,b in zip(node[2],node[3]))
    assert frontier_read==unresolved_count and not queue and terminal_used==len(terminal)
    assert report['visited']==sum(count[k] for k in ('O','P','S','T'))
    assert report['splits']==count['S'] and report['all_pruned']==count['P'] and report['symmetry_order_pruned']==count['O']
    assert report['local_pruned']==count['local'] and report['maxvolume_pruned']==count['maxvol'] and report['grid_terminal']==count['T']
    assert report['gram_prunes']==[count[f'gram{reason}'] for reason in (-2000,-2001,-2002,-2003,-2004)]
    assert report['schur_prunes']==[count[f'schur{-3000-i}'] for i in range(8)]
    assert report['trace_contracted_nodes']==count['trace_nodes'] and report['trace_coordinate_updates']==count['trace_coordinates']
    assert report['q_feedback_nodes']==count['q_nodes'] and report['q_feedback_phases']==count['q_phases']
    assert report['q_feedback_coordinate_updates']==count['q_coordinates'] and report['q_feedback_witness_updates']==count['q_updates']
    assert report['constraint_prunes']==[hist[i] for i in range(len(H))] and report['max_depth']==maxdepth
    assert report['unresolved']==unresolved_count and count['P']+count['O']+unresolved_count==initial_count+count['S']
    volume_ratio=F(frontier_grid_volume,initial_grid_volume) if initial_grid_volume else None
    result=dict(status='PASS',prefix=prefix,domain=report['domain'],visited=report['visited'],every_node_operation_replayed=True,exact_rejections=count['P'],local_neighborhood_rejections=count['local'],gram_rejections=report['gram_prunes'],symmetry_rejections=count['O'],initial_custom_boxes_already_local=custom_initial_local,unresolved_boxes=unresolved_count,generator_sha256=hashlib.sha256(gtext.encode()).hexdigest(),ledger_sha256=filehash(HERE/f'{prefix}_ledger.tsv'),seconds=time.time()-start,scope='Independent exact singleton overlap-one replay and constraint audit. A nonempty frontier remains unresolved; custom-domain closure is not a global GTZ proof.')
    result.update(unresolved_box_volume=str(F(frontier_grid_volume,S**12)),initial_box_volume=str(F(initial_grid_volume,S**12)),unresolved_to_initial_volume_ratio=str(volume_ratio) if volume_ratio is not None else None,frontier_sha256=filehash(HERE/f'{prefix}_frontier.tsv'),volume_scope='Sum of box volumes bounds unresolved Euclidean volume, relative to the initial enclosing box, not the canonical chamber volume. Zero-volume unresolved sets still require proof.')
    result['pivot_midpoint_radius']=True
    result['integer_outward_quotients']=True
    result['compact_initial_loader']=True
    result['cached_row_support']=True
    result['two_minor_feedback']=True
    result['empty_contracted_boxes']=count['O']
    result['schur_rejections']=report['schur_prunes']
    result.update(trace_contracted_nodes=count['trace_nodes'],trace_coordinate_updates=count['trace_coordinates'])
    result.update(q_feedback_nodes=count['q_nodes'],q_feedback_phases=count['q_phases'],q_feedback_coordinate_updates=count['q_coordinates'],q_feedback_witness_updates=count['q_updates'],q_witness_sha256=filehash(witness_path),every_feedback_update_independently_certified=True)
    result.update(verification_kind='independent_exact_coverage',direct_linear_rejections=count['direct_linear'],propagated_linear_rejections=count['propagated_linear'],first_action_emulation_required=False)
    (HERE/f'{prefix}_coverage_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)

if __name__=='__main__':main()
