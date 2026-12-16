"""Portable signed Plucker verifier. Requires Python >=3.10 and C++17 w/ __int128.
The initial domains are external proof inputs. Verify those by the pre-cover scripts.
All numeric search proposals are subjected to independent integer checks.
"""
from __future__ import annotations
from pathlib import Path
from hashlib import sha256
import json,sys,subprocess,os,tempfile,argparse
from itertools import chain
here=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError('Python assertions must be enabled')
def digest(path):
    h=sha256()
    with open(path,'rb') as f:
        for c in iter(lambda:f.read(1048576),b''):h.update(c)
    return h.hexdigest()

SOURCES=[
    ('../interval_dec4/all_empty_balanced/pilot_gram_1m_frontier.tsv',625035,'13de320d21003097d762e02d52a63aa6aa837347f4b85709cb9071560104715d'),
    ('../interval_dec4/singleton_overlap1_pivot_radius_tail_dec12/composed_frontier.tsv',299364,'0a18b95500b9d6b4ecb2a53243d7620a139060adf6155747dbeb471f270346a6'),
    ('../interval_dec4/singleton_overlap0_start_dec12/cover_1m/cover_frontier.tsv',581283,'0c46947038724a06b6ab6ade77440bc8f789850a9111ba34aa8bd585ce0c2231')]
FIELDS='branch roots nodes splits retained order gram local lp direct'.split()
def compile_executable(cxx,version,out):
    flags=['-O3','-std=c++17','-fno-fast-math','-ffp-contract=off','-DINDEPENDENT','-DFAST_CHECK']
    if version==2:flags+=['-DWINDOW']
    elif version!=1:raise ValueError('unknown proposal version')
    subprocess.run([cxx,*flags,str(here/'replay.cpp'),'-o',str(out)],cwd=here,check=True)

def readrun(name):
    assert name.isalnum()
    with (here/(name+'.tree')).open('r') as f:
        magic,version,br,sweeps,cap,lo,upper,source=f.readline().split()
    assert magic=='GTZ7' and int(version) in [1,2]
    t=json.loads((here/(name+'.status.json')).read_bytes())
    assert t['status'] in ['CLOSED_INPUT_RANGE_OR_RETAINED','TIME_WINDOW']
    assert t['branch']==int(br) and t['start']==int(lo) and t['goal_end']==int(upper)
    assert t['roots']>0 and t['roots']+int(lo)<=int(upper)
    assert t['nodes']==2*t['splits']+t['roots']
    assert t['nodes']==sum(t[z] for z in ('splits','retained','gram','local','order','empty','direct','lp'))
    return dict(name=name,source=source,version=int(version),lo=int(lo),hi=int(lo)+t['roots'],**{k:t[k] for k in FIELDS},interval=t['empty'])

def verify_receipt(r,j):
    assert j['status']=='PASS' and j['replay']=='independent'
    assert j['from']==r['lo'] and j['to']==r['hi']
    for k in FIELDS+['interval','version']:assert j[k]==r[k],(r['name'],k,j[k],r[k])
    assert j['lp']+j['direct']<=j['weights']<=640*(j['lp']+j['direct'])

def held_lines(names):
    for name in names:
        with (here/(name+'.retained')).open('rb') as f:
            yield from f

def check_chain(b,sets,verify_one,require_closed=True):
    src,n,sha=SOURCES[b]
    assert digest(here/src)==sha
    with (here/src).open('rb') as f:
        assert list(map(int,f.readline().split()))==[65536,n]
        assert sum(1 for _ in f)==n
    total=0;history=[];seen=set()
    for i,group in enumerate(sets):
        assert n>0 and group
        p=0;remaining=0
        for name in group:
            assert name not in seen
            seen.add(name)
            r=readrun(name)
            if not p and i:
                # The next input must contain exactly the preceding held leaves.
                src=r['source']
                assert Path(src).name==src and src.endswith('.tsv')
                with (here/src).open('rb') as f:
                    assert list(map(int,f.readline().split()))==[65536,n]
                    ct=0
                    for v in held_lines(sets[i-1]):
                        assert f.readline()==v;ct+=1
                    assert ct==n and not f.read(1)
            assert b==r['branch'] and r['source']==src and r['lo']==p and p<r['hi']<=n
            a=verify_one(r);verify_receipt(r,a)
            total+=r['nodes'];p=r['hi'];remaining+=r['retained']
            history.append(dict(run=name,**a))
        assert p==n
        n=remaining
    if require_closed:assert n==0,(b,n,'unresolved')
    return dict(chamber=b,nodes=total,retained=n,replays=history,status='CLOSED' if not n else 'PARTIAL')

def execute_reader(b,groups,cxx):
    with tempfile.TemporaryDirectory(prefix='gtz73_replay_') as tmp:
        bins={}
        def run(r):
            ver=r['version'];name=r['name']
            if ver not in bins:
                bins[ver]=Path(tmp)/('check'+str(ver)+('.exe' if os.name=='nt' else ''))
                compile_executable(cxx,ver,bins[ver])
            print('Verifying',name,'on',r['roots'],'input boxes',flush=True)
            args=[bins[ver],name,str(b),r['source'],str(r['lo']),str(r['hi'])]
            raw=subprocess.check_output(args,cwd=here,text=True)
            j=json.loads(raw);print(raw,flush=True)
            return j
        return check_chain(b,groups,run)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--cxx',default=os.environ.get('CXX','g++'))
    parser.add_argument('--chamber',action='append',type=int,choices=[0,1,2])
    parser.add_argument('--results',type=Path)
    args=parser.parse_args()
    plan=json.loads((here/'forests.json').read_bytes())
    results=[]
    for b in (args.chamber or [0,1,2]):
        results.append(execute_reader(b,plan[str(b)],args.cxx))
        print('PASS signed chamber',b,flush=True)
    if args.results:args.results.write_text(json.dumps(results,indent=2)+'\n')

