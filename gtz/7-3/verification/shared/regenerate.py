"""Portable deterministic regeneration. GCC/Clang with signed __int128 required."""
from pathlib import Path
import argparse,hashlib,json,subprocess,sys,os,shutil
ROOT=Path(__file__).resolve().parent
CONFIG=json.loads((ROOT/'config.json').read_text())
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  while z:=f.read(1048576):h.update(z)
 return h.hexdigest()
def normalized_bytes(path):return Path(path).read_bytes().replace(b'\r\n',b'\n')
def normalize(path,newline):
 path=Path(path);tmp=path.with_name(path.name+'.normalizing');eol=b'\r\n' if newline=='CRLF' else b'\n'
 with path.open('rb') as i,tmp.open('wb') as o:
  for line in i:o.write(line.rstrip(b'\r\n')+eol)
 os.replace(tmp,path)
def directory(stage):return ROOT/'stages'/stage['key']
def compile_stage(stage,cxx='g++',original=False):
 d=directory(stage);name='original_search' if original else 'search';exe=d/(name+('.exe' if os.name=='nt' else '.bin'))
 subprocess.run([cxx,'-O2','-std=c++17',str(d/(name+'.cpp')),'-o',str(exe)],check=True)
 return exe
def records(path):
 with Path(path).open() as f:
  scale,count=map(int,f.readline().split());assert scale==CONFIG['scale']
  for _ in range(count):
   row=list(map(int,f.readline().split()));assert len(row)==26;yield row
  assert not f.read().strip()
def initial_from_frontier(source,target,start=0,count=None):
 with Path(source).open() as i:
  scale,total=map(int,i.readline().split());count=total-start if count is None else count
  assert 0<=start<=total and 0<count<=total-start
  with Path(target).open('w',newline='\n') as o:
   o.write(f'{scale} {count}\n')
   for j in range(total):
    row=i.readline().split();assert len(row)==26
    if start<=j<start+count:o.write(' '.join(row[1:])+'\n')
   assert not i.read().strip()
 return Path(target)
def make_input(stage):
 key=stage['key'];d=directory(stage)
 if key=='qback':return '-'
 previous={'minor':'qback','pivot':'minor','tail':'pivot'}[key]
 p=next(s for s in CONFIG['stages'] if s['key']==previous)
 source=directory(p)/(p['prefix']+'_frontier.tsv')
 if key!='tail':return str(initial_from_frontier(source,d/'regeneration_input.tsv'))
 # Before any child is visited, the FIFO prefix frontier starts with precisely
 # the unvisited original roots. Compare every one against original input.
 remaining=stage['budget'];pivot_initial=directory(p)/(p['prefix']+'_initial.tsv')
 it=iter(records(pivot_initial))
 for _ in range(238510-remaining):next(it)
 with source.open() as f:
  assert list(map(int,f.readline().split()))==[65536,299299]
  for old in it:assert list(map(int,f.readline().split()))==old
 return str(initial_from_frontier(source,d/'regeneration_input.tsv',count=remaining))
def validate_output(stage,prefix=None):
 d=directory(stage);prefix=prefix or stage['prefix']
 for suffix,expected in stage['expected'].items():
  p=d/(prefix+'_'+suffix);assert p.stat().st_size==expected['bytes'] and sha(p)==expected['sha256'],str(p)
 actual=json.loads((d/(prefix+'_report.json')).read_text());actual.pop('seconds')
 expected=json.loads((ROOT/'expected'/(stage['key']+'_report.json')).read_text());assert actual==expected
 if stage['key']!='qback':
  with (d/'regeneration_input.tsv').open() as i,(d/(prefix+'_initial.tsv')).open() as o:
   assert i.readline().split()==o.readline().split()
   count=0
   for line in i:
    actual=o.readline().split();assert int(actual[0])==count and actual[1:]==line.split();count+=1
   assert not o.read().strip()
def generate(stage,cxx='g++'):
 exe=compile_stage(stage,cxx);inp=make_input(stage);d=directory(stage)
 subprocess.run([str(exe),str(d),str(stage['budget']),'3',stage['prefix'],'widest',inp,'bfs'],check=True)
 for suffix,expected in stage['expected'].items():normalize(d/(stage['prefix']+'_'+suffix),expected['newline'])
 validate_output(stage)
def compose():
 pivot=next(s for s in CONFIG['stages'] if s['key']=='pivot');tail=CONFIG['stages'][-1]
 sources=[(directory(pivot)/(pivot['prefix']+'_frontier.tsv'),6913),(directory(tail)/(tail['prefix']+'_frontier.tsv'),0)]
 target=ROOT/'composed_frontier.tsv';count=0
 with target.open('wb') as o:
  o.write(b'65536 299364\r\n')
  for path,skip in sources:
   for j,row in enumerate(records(path)):
    if j<skip:continue
    o.write((' '.join(map(str,[count]+row[1:]))+'\r\n').encode('ascii'));count+=1
 assert count==CONFIG['final_frontier']['rows'] and sha(target)==CONFIG['final_frontier']['sha256']
 return target
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cxx',default='g++');p.add_argument('--stage',choices=['all']+[s['key'] for s in CONFIG['stages']],default='all');args=p.parse_args()
 for stage in CONFIG['stages']:
  if args.stage in ('all',stage['key']):generate(stage,args.cxx)
 if args.stage=='all':print('BYTE-EXACT FINAL FRONTIER',compose())
 print('Regeneration finished; run verify.py --replay-existing for coverage proof replay.')
if __name__=='__main__':main()
