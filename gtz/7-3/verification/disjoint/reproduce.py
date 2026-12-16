"""Standalone source/search/replay entry point. Creates a fresh destination."""
from pathlib import Path
import argparse,shutil,subprocess,sys,json,hashlib
HERE=Path(__file__).resolve().parent
FILES=('interval_overlap0.cpp','marked_schur.inc','pivot_radius.inc','branch_constraints.py','interval_generators.tsv','verify_coverage_stream.py')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  while b:=f.read(1024*1024):h.update(b)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True);p.add_argument('--compiler',default='g++');p.add_argument('--budget',type=int,default=1000000);a=p.parse_args()
 assert 0<a.budget<=1000000
 out=Path(a.output).resolve();assert not out.exists(),'Use a fresh output directory';out.mkdir(parents=True)
 for name in FILES:shutil.copyfile(HERE/name,out/name)
 (out/'reproduction_inputs.json').write_text(json.dumps(dict(source_directory=str(HERE),budget=a.budget,hashes={name:sha(out/name) for name in FILES}),indent=2)+'\n')
 executable=out/('interval_overlap0.exe' if sys.platform=='win32' else 'interval_overlap0')
 subprocess.run([a.compiler,'-O3','-std=c++17',str(out/'interval_overlap0.cpp'),'-o',str(executable)],check=True)
 subprocess.run([str(executable),str(out),str(a.budget),'0','cover','widest','-','bfs'],check=True)
 subprocess.run([sys.executable,'-S',str(out/'verify_coverage_stream.py'),'cover'],check=True)
 print('Exact coverage replay completed:',out/'cover_coverage_verification.json')
if __name__=='__main__':main()
