"""Replay the complete search ledger using Python arbitrary-precision integers.

Every split, canonical-chamber contraction, rejection, and retained leaf is
checked. Local rejections use an independent Fraction predicate and the
separately verified four empty-endpoint neighborhood theorems.
"""
from pathlib import Path
from itertools import combinations,permutations
from collections import deque,Counter
from fractions import Fraction as F
import json,sys,time,hashlib,struct
from math import prod
HERE=Path(__file__).resolve().parent
RESULT_PATH=None
LARGE_DIR=None
PACK=struct.Struct('<QI24i')
def packed(n):
    ident,depth,lo,hi=n
    return PACK.pack(ident,depth,*(v for a,b in zip(lo,hi) for v in (a,b)))
def unpacked(n):
    t=PACK.unpack(n);return t[0],t[1],list(t[2::2]),list(t[3::2])
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def near_interval(lo,hi,entry,S,e):
    lo=F(lo,S);hi=F(hi,S);sign,q=entry;q=F(q)
    assert sign in(-1,0,1) and 0<=q<=1 and (sign==0)==(q==0)
    if sign==0:return lo>=-e and hi<=e
    if sign<0:lo,hi=-hi,-lo
    lower=lo+e;upper=hi-e
    return lower>=0 and lower**2>=q and (upper<=0 or upper**2<=q)

def certified_centers():
    certdir=HERE/'local_certificates';provenance=json.loads((HERE/'input_provenance.json').read_text())
    for name,digest in provenance['sources'].items():
        data=(certdir/name).read_bytes()
        assert hashlib.sha256(data).hexdigest()==digest and json.loads(data)['status']=='PASS'
    proof=json.loads((certdir/'tetra_local_verification.json').read_text())
    assert proof['maxvolume_chart_box_radius']=='1/256';centers=[]
    for i,C in enumerate(proof['canonical_center_codes']):
        entries=[[(x>0)-(x<0),str(F(3,5) if abs(x)==2 else F(abs(x)))] for row in C for x in row]
        centers.append(dict(endpoint='empty_four_2221',index=i,radius='1/256',entries=entries))
    assert len(centers)==20
    for name,expected_count,expected_radius in [('empty_five_22111_same_pair',12,'1/128'),('empty_five_21211_separate_pairs',12,'1/64'),('empty_five_21112_pair_singleton',1,'1/64')]:
        data=json.loads((certdir/(name+'_balanced_verification.json')).read_text())
        assert data['maximum_volume_box_radius']==expected_radius and len(data['canonical_centers'])==expected_count
        for i,C in enumerate(data['canonical_centers']):
            centers.append(dict(endpoint=name,index=i,radius=expected_radius,entries=[x for row in C for x in row]))
    assert len(centers)==45 and json.loads((HERE/'all_centers.json').read_text())==dict(status='PASS',centers=centers)
    encoded=[]
    for c in centers:
        row=[F(c['radius']).denominator]
        for sign,square in c['entries']:
            q=F(square);row.extend([sign,q.numerator,q.denominator])
        encoded.append(row)
    lines=(HERE/'all_centers.tsv').read_text().splitlines()
    assert lines[0]=='45' and [list(map(int,x.split())) for x in lines[1:]]==encoded
    return centers

def tighten(lo,hi):
    lo=list(lo);hi=list(hi)
    for _ in range(3):
        for i in range(1,12):
            lo[i]=max(lo[i],-hi[0]);hi[i]=min(hi[i],hi[0])
            amin=lo[i] if lo[i]>0 else(-hi[i] if hi[i]<0 else 0)
            lo[0]=max(lo[0],amin)
        for a,b in ((1,2),(3,6),(6,9)):
            lo[a]=max(lo[a],lo[b]);hi[b]=min(hi[b],hi[a])
        if any(a>b for a,b in zip(lo,hi)):return False,lo,hi
    return True,lo,hi

def mul(a,b):
    values=[x*y for x in a for y in b];return min(values),max(values)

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
    return -1
J=list(combinations(range(7),3))
PERMS=[(p,(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))) for p in permutations(range(3))]
def qbounds(lo,hi,S):
    Y=[[(lo[3*r+c],hi[3*r+c]) for c in range(3)] for r in range(3)]+[[(S,S) if r==c else(0,0) for c in range(3)] for r in range(3)]+[[(lo[9+c],hi[9+c]) for c in range(3)]]
    ql=[];qh=[]
    for tri in J:
        lower=upper=0
        for p,sign in PERMS:
            a,b=mul(mul(Y[tri[0]][p[0]],Y[tri[1]][p[1]]),Y[tri[2]][p[2]])
            if sign<0:a,b=-b,-a
            lower+=a;upper+=b
        ql.append(0 if lower<=0<=upper else min(lower**2,upper**2));qh.append(min(max(lower**2,upper**2),S**6))
    return ql,qh

def polynomial_reason(lo,hi,S,H,passes):
    ql,qh=qbounds(lo,hi,S)
    if max(ql)>S**6:return -2
    for step in range(passes+1):
        changed=False
        for index,h in enumerate(H):
            upper=sum(c*(b if c>0 else a) for c,a,b in zip(h,ql,qh))
            if upper<0:return index
            if step==passes:continue
            for i,c in enumerate(h):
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

def main():
    start=time.time();prefix=sys.argv[1] if len(sys.argv)>1 else 'all_probe'
    report=json.loads((HERE/f'{prefix}_report.json').read_text());S,initial=read_nodes(HERE/f'{prefix}_initial.tsv')
    centers=certified_centers()
    gtext=(HERE/'interval_generators.tsv').read_text();lines=gtext.splitlines();H=[list(map(int,line.split())) for line in lines[1:]]
    assert len(H)==int(lines[0]) and all(len(row)==35 for row in H)
    pivot={3,4,5};trace_row=[-6 if set(I)==pivot else int(len(set(I)&pivot)==2) for I in J]
    assert trace_row in H
    assert S==65536 and report['grid_denominator']==S and report['local_centers']==45 and report['smallest_local_radius']=='1/256'
    assert 6*S**3<2**63 and 36*S**6<2**127 and max(sum(abs(c) for c in h) for h in H)*S**6<2**127
    assert report['initial_boxes']==len(initial) and [r[0] for r in initial]==list(range(len(initial)))
    for ident,depth,lo,hi in initial:assert depth>=0 and all(-S<=a<=b<=S for a,b in zip(lo,hi))
    if report['domain']=='full canonical max-volume chamber':
        assert len(initial)==1 and initial[0][1]==0
        expected_lo=[0 if i in (0,1,2,3,6,9) else -S for i in range(12)]
        assert initial[0][2:]==(expected_lo,[S]*12)
    def local_reason(lo,hi):
        for index,center in enumerate(centers):
            e=F(center['radius'])
            if all(near_interval(a,b,c,S,e) for a,b,c in zip(lo,hi,center['entries'])):return -1000-index
        return -1
    custom_initial_local=sum(local_reason(lo,hi)!=-1 for ident,depth,lo,hi in initial)
    queue=deque(packed(n) for n in initial);terminal=[];nextid=len(initial);count=Counter();hist=Counter();maxdepth=0
    dfs=report.get('queue_policy','bfs')=='dfs'
    with ((LARGE_DIR or HERE)/f'{prefix}_ledger.tsv').open() as f:
        assert list(map(int,next(f).split()))==[S,len(initial)]
        for line in f:
            fields=line.split();action=fields[0];reason,axis,mid=map(int,fields[1:4]);logged=decode_node(list(map(int,fields[4:])))
            assert queue;ident,depth,lo,hi=unpacked(queue.pop() if dfs else queue.popleft());maxdepth=max(maxdepth,depth)
            valid,lo,hi=tighten(lo,hi);assert logged==(ident,depth,lo,hi)
            if action=='O':assert not valid and (reason,axis,mid)==(-1,-1,0)
            else:
                assert valid
                if action=='P':
                    assert axis==-1 and mid==0
                    if reason<=-2000:
                        assert gram_reason(lo,hi,S)==reason;count[f'gram{reason}']+=1
                    elif reason<=-1000:
                        assert local_reason(lo,hi)==reason;count['local']+=1
                    else:
                        assert polynomial_reason(lo,hi,S,H,report['propagation_passes'])==reason
                        if reason==-2:count['maxvol']+=1
                        else:assert 0<=reason<len(H);hist[reason]+=1
                elif action in ('S','T'):
                    widths=[b-a for a,b in zip(lo,hi)];first=depth%12 if report['branch_policy']=='cyclic' else 0
                    order=[(first+i)%12 for i in range(12)] if report['branch_policy']=='cyclic' else list(range(12))
                    chosen=max(order,key=lambda i:widths[i]);assert axis==chosen
                    # Search does not need to prove that an unresolved box
                    # survives every possible rejection; retaining it is safe.
                    if action=='T':assert max(widths)<=1 and mid==0;terminal.append(packed(logged))
                    else:
                        assert lo[axis]<mid<hi[axis] and widths[axis]>1
                        total=lo[axis]+hi[axis];expected=total//2 if total>=0 else-((-total)//2)
                        if expected==lo[axis]:expected+=1
                        assert mid==expected
                        left_hi=list(hi);left_hi[axis]=mid;right_lo=list(lo);right_lo[axis]=mid
                        left=(nextid,depth+1,list(lo),left_hi);right=(nextid+1,depth+1,right_lo,list(hi))
                        queue.extend((packed(right),packed(left)) if dfs else(packed(left),packed(right)));nextid+=2
                else:raise AssertionError(action)
            count[action]+=1
            if sum(count[k] for k in ('O','P','S','T'))%100000==0:print('REPLAY',sum(count[k] for k in ('O','P','S','T')),'QUEUE',len(queue),'SECONDS',round(time.time()-start,2),file=sys.stderr,flush=True)
    frontier_count=len(queue)+len(terminal);frontier_grid_volume=0
    with ((LARGE_DIR or HERE)/f'{prefix}_frontier.tsv').open() as f:
        assert list(map(int,next(f).split()))==[S,frontier_count]
        for collection in (queue,terminal):
            for stored in collection:
                row=decode_node(list(map(int,next(f).split())));assert row==unpacked(stored)
                ident,depth,lo,hi=row;frontier_grid_volume+=prod(b-a for a,b in zip(lo,hi))
        assert next(f,None) is None
    assert report['visited']==sum(count[k] for k in ('O','P','S','T'))
    assert report['splits']==count['S'] and report['all_pruned']==count['P'] and report['symmetry_order_pruned']==count['O']
    assert report['local_pruned']==count['local'] and report['maxvolume_pruned']==count['maxvol'] and report['grid_terminal']==count['T']
    assert report['gram_prunes']==[count[f'gram{reason}'] for reason in (-2000,-2001,-2002)]
    assert report['constraint_prunes']==[hist[i] for i in range(len(H))] and report['max_depth']==maxdepth
    assert report['unresolved']==frontier_count and count['P']+count['O']+frontier_count==len(initial)+count['S']
    initial_grid_volume=sum(prod(b-a for a,b in zip(lo,hi)) for ident,depth,lo,hi in initial)
    volume_ratio=F(frontier_grid_volume,initial_grid_volume) if initial_grid_volume else None
    result=dict(status='PASS',prefix=prefix,domain=report['domain'],visited=report['visited'],every_node_operation_replayed=True,exact_rejections=count['P'],local_neighborhood_rejections=count['local'],gram_rejections=report['gram_prunes'],symmetry_rejections=count['O'],initial_custom_boxes_already_local=custom_initial_local,unresolved_boxes=frontier_count,generator_sha256=hashlib.sha256(gtext.encode()).hexdigest(),ledger_sha256=digest((LARGE_DIR or HERE)/f'{prefix}_ledger.tsv'),seconds=time.time()-start,scope='Independent exact replay and whole-box local membership audit. A nonempty frontier remains unresolved; custom-domain closure is not a global GTZ proof.')
    result.update(unresolved_box_volume=str(F(frontier_grid_volume,S**12)),initial_box_volume=str(F(initial_grid_volume,S**12)),unresolved_to_initial_volume_ratio=str(volume_ratio) if volume_ratio is not None else None,frontier_sha256=digest((LARGE_DIR or HERE)/f'{prefix}_frontier.tsv'),volume_scope='Sum of box volumes bounds unresolved Euclidean volume, relative to the initial enclosing box, not the canonical chamber volume. Zero-volume unresolved sets still require proof.')
    (RESULT_PATH or (HERE/f'{prefix}_verification.json')).write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)

if __name__=='__main__':main()
