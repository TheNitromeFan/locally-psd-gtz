"""Portable pre-signed empty-domain verification; Python standard library only.

The optional deterministic generator requires a C++17 compiler supporting
__int128. It supplies candidate ledger/frontier files; Python independently
checks every node operation. No original research files are modified.
"""
from pathlib import Path
from fractions import Fraction as F
from math import gcd
from itertools import combinations
import argparse,hashlib,importlib.util,json,os,shutil,subprocess,sys,time
if not __debug__:raise RuntimeError('Verification requires Python assertions; do not use -O.')
P=Path(__file__).resolve().parent

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def write(path,value):path.write_text(json.dumps(value,indent=2)+'\n')
def stripped(obj):
    if isinstance(obj,dict):return {k:stripped(v) for k,v in obj.items() if k not in ('seconds',)}
    if isinstance(obj,list):return [stripped(x) for x in obj]
    return obj

def verify_manifest():
    manifest=json.loads((P/'manifest.json').read_text())
    for name,expected in manifest['files'].items():assert digest(P/name)==expected,('bundle hash',name)
    return manifest

def verify_inputs(work):
    spectral=module('empty_bundle_spectral',P/'analytic/spectral_rows.py')
    rows=spectral.branch_rows(0,-1);H=[];seen=set()
    for row in rows:
        g=gcd(*row);assert g>0;row=tuple(-v//g for v in row)
        if row not in seen:H.append(row);seen.add(row)
    J=list(combinations(range(7),3));pivot={3,4,5}
    extra=tuple(-6 if set(I)==pivot else int(len(set(I)&pivot)==2) for I in J)
    if extra not in seen:H.append(extra)
    raw=(P/'empty/interval_generators.tsv').read_text().splitlines()
    assert len(H)==int(raw[0])==281 and H==[tuple(map(int,x.split())) for x in raw[1:]]
    check=module('empty_bundle_reference',P/'empty/verify_search_compact.py')
    check.HERE=P/'empty';centers=check.certified_centers()
    assert len(centers)==45
    max_l1=max(sum(abs(v) for v in h) for h in H);S=65536
    assert 6*S**3<2**63 and max_l1*S**6<2**127
    initial=(P/'empty/pilot_gram_1m_initial.tsv').read_text().splitlines()
    root=[0,0]+[v for i in range(12) for v in (0 if i in (0,1,2,3,6,9) else -S,S)]
    assert initial==[f'{S} 1',' '.join(map(str,root))]
    report=dict(status='PASS',linear_rows=281,rows_reconstructed_from_exact_spectral_facets=True,local_centers=45,root='full canonical maximum-volume empty chart',int64_determinant_bound=6*S**3,int128_linear_bound=max_l1*S**6,scope='Exact input identities, center ordering, and arithmetic bounds. Analytic necessity uses bundled proof texts; endpoint neighborhoods are replayed by the local stage.')
    write(work/'INPUT_VERIFICATION.json',report);print('INPUTS PASS: 281 rows and 45 local centers',flush=True)

def run(command,cwd,log,timeout):
    print('RUN',Path(command[0]).name,' '.join(str(x) for x in command[1:3]),flush=True)
    began=time.monotonic()
    with log.open('w',encoding='utf8') as out:
        result=subprocess.run(list(map(str,command)),cwd=cwd,stdout=out,stderr=subprocess.STDOUT,timeout=timeout)
    assert result.returncode==0,('subprocess failed',str(log),result.returncode)
    print('DONE',log.name,round(time.monotonic()-began,2),'seconds',flush=True)

def verify_local(work,timeout):
    dest=work/'local';shutil.copytree(P/'local',dest,dirs_exist_ok=True)
    for script,args in [('verify_tetra_radius.py',[]),('verify_tetra_membership.py',[]),('verify_balanced_chart.py',['--all'])]:
        run([sys.executable,'-E',str(dest/script),*args],dest,work/(script+'.log'),timeout)
    compared=[]
    for ref in (dest/'expected').glob('*.json'):
        actual=dest/ref.name if ref.name.startswith('tetra') else dest/'balanced'/ref.name
        assert stripped(json.loads(actual.read_text()))==stripped(json.loads(ref.read_text())),('local theorem replay',ref.name)
        compared.append(ref.name)
    assert len(compared)==8
    # Replayed theorem statements must equal the historical input reports too.
    for name in compared:
        actual=dest/name if name.startswith('tetra') else dest/'balanced'/name
        assert stripped(json.loads(actual.read_text()))==stripped(json.loads((P/'empty/local_certificates'/name).read_text())),('historical local linkage',name)
    result=dict(status='PASS',replayed_theorem_reports=sorted(compared),local_centers=45,scope='Exact Fraction polynomial expansions, positive gradient combinations, spectral/projection constants, all maximum-volume pivots, signed chart symmetries, and box-radius bridge. The accompanying analytic lemmas justify the inequalities.')
    write(work/'LOCAL_VERIFICATION.json',result);print('LOCAL PASS: all four endpoint families and 45 centers',flush=True)

def normalize_crlf(path):
    # Historical Windows files used CRLF. Make that same byte representation
    # explicit on every platform; no mathematical records are changed.
    target=path.with_suffix(path.suffix+'.canonical')
    with path.open('rb') as inp,target.open('wb') as out:
        for line in inp:
            assert line.endswith(b'\n');out.write(line.rstrip(b'\r\n')+b'\r\n')
    os.replace(target,path)

def stage_empty(work):
    dest=work/'empty';dest.mkdir(exist_ok=True)
    for source in (P/'empty').iterdir():
        if source.is_file() and source.suffix not in ('.cpp','.py'):shutil.copyfile(source,dest/source.name)
    shutil.copytree(P/'empty/local_certificates',dest/'local_certificates',dirs_exist_ok=True)
    return dest

def check_external(folder,work):
    external=json.loads((P/'external_inputs.json').read_text());result={}
    for name,record in external.items():
        path=folder/name;assert path.stat().st_size==record['bytes'];actual=digest(path);assert actual==record['sha256'],('regenerated hash',name,actual)
        result[name]=dict(bytes=path.stat().st_size,sha256=actual)
    write(work/'FRONTIER_HASHES.json',dict(status='PASS',files=result));print('HASHES PASS: original frontier and ledger reproduced exactly',flush=True)

def regenerate(work,cxx,timeout):
    dest=stage_empty(work);cxx=cxx or shutil.which('g++') or shutil.which('clang++');assert cxx,'Supply --cxx /path/to/g++ or clang++'
    binary=work/('regenerate_empty.exe' if os.name=='nt' else 'regenerate_empty')
    run([cxx,'-std=c++17','-O2',str(P/'empty/interval_empty.cpp'),'-o',str(binary)],work,work/'compile.log',timeout)
    run([str(binary),str(dest),'1000000','3','pilot_gram_1m','widest','-','bfs'],work,work/'regeneration.log',timeout)
    for suffix in ('initial.tsv','ledger.tsv','frontier.tsv'):normalize_crlf(dest/('pilot_gram_1m_'+suffix))
    original=json.loads((P/'empty/pilot_gram_1m_report.json').read_text());actual=json.loads((dest/'pilot_gram_1m_report.json').read_text())
    assert stripped(original)==stripped(actual)
    assert digest(dest/'pilot_gram_1m_initial.tsv')==digest(P/'empty/pilot_gram_1m_initial.tsv')
    check_external(dest,work)
    write(work/'REGENERATION.json',dict(status='PASS',visited=1000000,unresolved=625035,source_sha256=digest(P/'empty/interval_empty.cpp'),scope='Deterministic proposal regeneration and byte-identical input bridge. Independent coverage verification is a separate stage.'))
    return dest

def coverage(work,folder,timeout):
    check_external(folder,work);dest=stage_empty(work)
    command=[sys.executable,'-E',str(P/'coverage_worker.py'),str(dest),str(folder),str(work/'FRONTIER_VERIFICATION.json')]
    run(command,work,work/'coverage.log',timeout)
    report=json.loads((work/'FRONTIER_VERIFICATION.json').read_text());expected=json.loads((P/'empty/pilot_gram_1m_verification.json').read_text())
    assert stripped(report)==stripped(expected)
    print('COVERAGE PASS: 1,000,000 node operations and 625,035 frontier boxes',flush=True)

def main():
    a=argparse.ArgumentParser();a.add_argument('--stage',choices=['inputs','local','regenerate','coverage','all'],default='all');a.add_argument('--work-dir',type=Path,default=P/'generated');a.add_argument('--existing-empty-dir',type=Path);a.add_argument('--cxx');a.add_argument('--timeout',type=float,default=900);v=a.parse_args()
    assert v.timeout>0;work=v.work_dir.resolve();work.mkdir(parents=True,exist_ok=True);manifest=verify_manifest();verify_inputs(work)
    if v.stage in ('local','all'):verify_local(work,v.timeout)
    folder=v.existing_empty_dir.resolve() if v.existing_empty_dir else work/'empty'
    if v.stage=='regenerate' or (v.stage=='all' and not v.existing_empty_dir):folder=regenerate(work,v.cxx,v.timeout)
    if v.stage in ('coverage','all'):coverage(work,folder,v.timeout)
    result=dict(status='PASS',completed_stage=v.stage,standalone_python_dependencies='standard library',scope='Pre-signed empty-domain bridge and local endpoint certificates only. The 625,035-box frontier remains unresolved here and must be covered by the signed proof.',bundle_files=len(manifest['files']))
    write(work/'VERIFICATION.json',result);print(json.dumps(result),flush=True)
if __name__=='__main__':main()
