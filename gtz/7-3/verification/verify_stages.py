"""Full real GTZ(7,3) verification entry point. Run in an extracted archive.
The individual files in records document earlier runs. They do not replace
any of the full verification stages.
"""
from pathlib import Path
import sys,subprocess,argparse,json,os,tempfile,shutil,time,runpy,platform
from concurrent.futures import ThreadPoolExecutor,as_completed
if not __debug__:raise RuntimeError('Do not run Python with -O or -OO')
ROOT=Path(__file__).resolve().parent
S=ROOT/'signed_lp_dec12'
sys.path.insert(0,str(S))
import verify_forest as vf
def filehash(p):return vf.digest(p)
def run(cwd,file,*args):
    print('Running',cwd.name,file,*args,flush=True)
    subprocess.run([sys.executable,'-B','-S','-u',file,*args],cwd=cwd,check=True,env=dict(os.environ,PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1'))
def integrity():
    manifest=json.loads((ROOT/'manifest.json').read_bytes())
    assert manifest['scope']=='complete' and manifest['sha256']
    for n,h in manifest['sha256'].items():
        p=(ROOT/n).resolve()
        if not p.is_relative_to(ROOT) or not p.is_file() or filehash(p)!=h:raise RuntimeError('input integrity mismatch '+n)
    print('PASS input hashes',len(manifest['sha256']),flush=True)
def trusted_report(r):
    return json.loads((S/(r['name']+'.audit.json')).read_bytes())
def references():
    plan=json.loads((S/'forests.json').read_bytes())
    for b in range(3):
        assert plan[str(b)]
        data=vf.check_chain(b,plan[str(b)],trusted_report,require_closed=True)
        print('Linked recorded results',b,data['nodes'],data['retained'],flush=True)
    print('Manifest, input domains, counts and retained-box transfers only. No numerical proposal accepted by this mode alone.')
def local():
    root=ROOT/'gtz7_local_certificates_dec4'
    hashes=json.loads((root/'SHA256SUMS.json').read_bytes())['sha256']
    for p,h in hashes.items():assert filehash(root/p)==h,p
    checks=runpy.run_path(str(root/'VERIFY_LOCAL.py'))['CHECKS']
    assert len(checks)==8
    # Recreate the exact header using freshly derived neighborhood reports.
    with tempfile.TemporaryDirectory(prefix='gtz73_local_') as t:
        tmp=Path(t)
        cert=tmp/'certificates'
        shutil.copytree(root/'certificates',cert,ignore=shutil.ignore_patterns('tetra_local_verification.json','*_balanced_verification.json'))
        for title,script,args in checks:
            run(cert,script,*args)
            print('PASS',title,flush=True)
        paths=['interval_dec4/all_empty_balanced/local_certificates','signed_verify_native_dec12','audit_global/local_neighborhoods/singleton_balanced','signed_lp_dec12']
        e,n,h,a=[tmp/p for p in paths]
        for p in (e,n,h,a):p.mkdir(parents=True)
        shutil.copyfile(cert/'tetra_local_verification.json',e/'tetra_local_verification.json')
        for src,dest in [(cert/'balanced',e),(cert/'singleton_balanced',h)]:
            for f in src.glob('*_balanced_verification.json'):shutil.copyfile(f,dest/f.name)
        shutil.copyfile(S/'center2.txt',a/'center2.txt')
        shutil.copyfile(ROOT/'interval_dec4/all_empty_balanced/all_centers.tsv',e.parent/'all_centers.tsv')
        nv=ROOT/'signed_verify_native_dec12'
        shutil.copyfile(nv/'export_centers.py',n/'export_centers.py')
        run(n,'export_centers.py')
        assert (n/'local_centers.hpp').read_text()==(nv/'local_centers.hpp').read_text()
    print('PASS 49 local centers linked to exact neighborhood certificates',flush=True)
    return {'checks':len(checks),'centers':[45,0,4],'header_sha256':filehash(nv/'local_centers.hpp')}
def inputs(which,cxx):
    name,n,h=vf.SOURCES[which]
    assert filehash(S/name)==h
    with tempfile.TemporaryDirectory(prefix='gtz73_domain_') as t:
        z=Path(t)
        if which==0:
            run(ROOT/'empty_input_bundle_dec12','verify.py','--work-dir',str(z),'--cxx',cxx,'--timeout','14400')
            out=z/'empty/pilot_gram_1m_frontier.tsv'
            status=json.loads((z/'FRONTIER_VERIFICATION.json').read_bytes())
            assert status['status']=='PASS' and status['visited']==1000000 and status['unresolved_boxes']==n and status['every_node_operation_replayed']
        elif which==1:
            pkg=z/'input'
            shutil.copytree(ROOT/'singleton_input_bundle_dec12',pkg)
            run(pkg,'verify.py','--full','--cxx',cxx)
            status=json.loads((pkg/'FULL_REPLAY_STATUS.json').read_bytes())
            assert status['status']=='PASS_FULL_PRE_SIGNED_SINGLETON_COVERAGE'
            assert status['nodes']==1122673 and status['frontier_rows']==n and status['frontier_sha256']==h
            out=pkg/'composed_frontier.tsv'
        else:
            run(ROOT/'singleton_overlap0_input','reproduce.py','--compiler',cxx,'--output',str(z/'run'))
            out=z/'run/cover_frontier.tsv'
            status=json.loads((z/'run/cover_coverage_verification.json').read_bytes())
            assert status['status']=='PASS_EXACT_COVERAGE' and status['visited']==1000000 and status['unresolved']==n
        assert filehash(out)==h
        print('PASS initial cover linked to signed input',which,flush=True)
        return {'chamber':which,'nodes':status.get('visited',status.get('nodes')),'roots':n,'sha256':h}

def original():
    with tempfile.TemporaryDirectory(prefix='gtz73_given_') as tmp:
        bundle=Path(tmp)/'given'
        shutil.copytree(ROOT/'gtz7_research_bundle',bundle)
        summary=Path(tmp)/'original.json'
        run(bundle,'VERIFY.py','--summary',str(summary))
        r=json.loads(summary.read_bytes())
        assert r['status']=='PASS' and [(g['group'],g['exit_code']) for g in r['groups']]==[(k,0) for k in ('prior_6_3','base_592','additional_10','boundary')]
        return r['groups']

def signed(b,plan,cxx):
    result=vf.execute_reader(b,plan[str(b)],cxx)
    assert result['retained']==0 and result['status']=='CLOSED'
    print('PASS independently checked signed cover',b,result['nodes'],flush=True)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--stage',choices=['all','index','original','local','inputs','signed'],default='all')
    p.add_argument('--chamber',choices=[0,1,2],type=int)
    p.add_argument('--cxx',default='g++')
    p.add_argument('--jobs',type=int,default=1,help='Number of parallel verification stages')
    p.add_argument('--receipt',type=Path,help='Write a new JSON file on success')
    a=p.parse_args()
    assert a.jobs>=1
    if a.receipt and a.receipt.exists():raise FileExistsError(a.receipt)
    start=time.monotonic()
    before=filehash(ROOT/'manifest.json')
    integrity()
    references()
    if a.stage=='index':return
    plan=json.loads((S/'forests.json').read_bytes())
    tasks={}
    for b in ([1,0,2] if a.chamber is None else [a.chamber]):
        if a.stage in ('all','inputs'):tasks['input'+str(b)]=(inputs,b,a.cxx)
    if a.stage in ('all','original'):tasks['original']=(original,)
    if a.stage in ('all','local'):tasks['local']=(local,)
    for b in ([0,2,1] if a.chamber is None else [a.chamber]):
        if a.stage in ('all','signed'):tasks['signed'+str(b)]=(signed,b,plan,a.cxx)
    def perform(key):
        begin=time.monotonic()
        fun,*args=tasks[key]
        print('START',key,flush=True)
        try:data=fun(*args)
        except BaseException:
            import traceback
            print('FAILED',key,traceback.format_exc(),flush=True)
            raise
        dt=round(time.monotonic()-begin,3)
        print('VERIFIED',key,dt,'seconds',flush=True)
        return dict(seconds=dt,result=data)
    results={}
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        queue={pool.submit(perform,key):key for key in tasks}
        for finished in as_completed(queue):
            results[queue[finished]]=finished.result()
    assert set(results)==set(tasks)
    integrity()
    assert before==filehash(ROOT/'manifest.json')
    full=a.stage=='all' and a.chamber is None
    if full:assert set(results)=={'original','local','input0','input1','input2','signed0','signed1','signed2'}
    report=dict(status='PASS',scope='full' if full else 'selected',manifest_sha256=before,
                python=platform.python_version(),compiler=a.cxx,jobs=a.jobs,
                stages=results,seconds=round(time.monotonic()-start,3))
    if a.receipt:
        with a.receipt.open('x',encoding='utf-8') as f:json.dump(report,f,indent=2,sort_keys=True)
    if full:print('PASS full finite verification of real GTZ (7,3)')
    else:print('PASS selected stages only')
if __name__=='__main__':main()

