"""Manifest audit, bounded smoke equivalence, or full exact coverage replay."""
from pathlib import Path
import argparse,json,subprocess,sys,time,shutil,gc,hashlib,re
import regenerate as R
ROOT=R.ROOT;CONFIG=R.CONFIG
def manifest_check():
 manifest=json.loads((ROOT/'manifest.json').read_text())
 for name,digest in manifest['files'].items():assert R.sha(ROOT/name)==digest,name
 for stage in CONFIG['stages']:
  d=R.directory(stage);old=(d/'original_search.cpp').read_text()
  expected,n=re.subn(r'&&chrono::duration<double>\(chrono::steady_clock::now\(\)-start\)\.count\(\)<(?:550|150)','',old)
  assert n==(0 if stage['key']=='minor' else 1)
  assert (d/'search.cpp').read_text()==expected
 for link in CONFIG['source_equivalence']:
  if 'sha256' in link:assert R.sha(ROOT/link['package'])==link['sha256']
 return len(manifest['files'])
def replay(stage,prefix=None):
 d=R.directory(stage);checker=stage['checker']
 # The verified checkers contain only acyclic queue records. Disabling cyclic
 # GC avoids repeated full-queue scans; reference counting remains enabled.
 command='import gc,runpy;gc.disable();runpy.run_path('+repr(str(d/checker))+',run_name="__main__")'
 subprocess.run([sys.executable,'-S','-c',command,prefix or stage['prefix']],cwd=d,check=True)
 report=json.loads((d/((prefix or stage['prefix'])+'_coverage_verification.json')).read_text());assert report['status']=='PASS' and report['every_node_operation_replayed']
 return report
def smoke(cxx):
 results=[]
 for stage in CONFIG['stages']:
  d=R.directory(stage);original=R.compile_stage(stage,cxx,original=True);current=R.compile_stage(stage,cxx)
  inp='-' if stage['key']=='qback' else str(d/'smoke_input.tsv');budget=64
  for exe,prefix in ((original,'smoke_original'),(current,'smoke')):
   subprocess.run([str(exe),str(d),str(budget),'3',prefix,'widest',inp,'bfs'],check=True)
  for suffix in ('initial.tsv','ledger.tsv','frontier.tsv','q_witness.tsv'):
   assert R.normalized_bytes(d/('smoke_original_'+suffix))==R.normalized_bytes(d/('smoke_'+suffix)),(stage['key'],suffix)
  a=json.loads((d/'smoke_original_report.json').read_text());b=json.loads((d/'smoke_report.json').read_text());a.pop('seconds');b.pop('seconds');assert a==b
  proof=replay(stage,'smoke');assert proof['visited']==budget
  results.append(dict(stage=stage['key'],nodes=budget,original_package_records_equal=True,independent_replay='PASS',counts={k:proof[k] for k in ('exact_rejections','symmetry_rejections','unresolved_boxes')}))
 out=dict(status='PASS_SMALL_EQUIVALENCE_AND_EXACT_REPLAY',stages=results,scope='Checks package transformations and representative small runs. Does not repeat the historical million-node coverage replay.')
 (ROOT/'SMOKE_STATUS.json').write_text(json.dumps(out,indent=2)+'\n');return out
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cxx',default='g++');g=p.add_mutually_exclusive_group();g.add_argument('--smoke',action='store_true');g.add_argument('--full',action='store_true');g.add_argument('--replay-existing',action='store_true');args=p.parse_args();start=time.monotonic();n=manifest_check()
 if args.smoke:out=smoke(args.cxx)
 elif args.full or args.replay_existing:
  reports=[]
  for stage in CONFIG['stages']:
   if args.full:R.generate(stage,args.cxx)
   else:R.make_input(stage);R.validate_output(stage)
   reports.append(replay(stage))
  path=R.compose();out=dict(status='PASS_FULL_PRE_SIGNED_SINGLETON_COVERAGE',nodes=sum(r['visited'] for r in reports),frontier_sha256=R.sha(path),frontier_rows=CONFIG['final_frontier']['rows'],scope=CONFIG['scope'])
  (ROOT/'FULL_REPLAY_STATUS.json').write_text(json.dumps(out,indent=2)+'\n')
 else:out=dict(status='PASS_STATIC_MANIFEST',files=n,scope='File hashes only; use --full for mathematical coverage replay or --smoke for bounded package equivalence.')
 out['seconds']=time.monotonic()-start;print(json.dumps(out,indent=2))
if __name__=='__main__':main()
