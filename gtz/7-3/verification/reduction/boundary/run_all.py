"""Verify all new exact endpoint and local-exclusion data; standard library only."""
from pathlib import Path
import hashlib, json, subprocess, sys, time
ROOT=Path(__file__).resolve().parent
started=time.perf_counter()
manifest=json.loads((ROOT/'manifest.json').read_text())
for name,digest in manifest['sha256'].items():
    assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
def run(name):
    p=subprocess.run([sys.executable,'-S',str(ROOT/name)],capture_output=True,text=True,check=True)
    return json.loads(p.stdout)
inventory=run('verify_low_direction_endpoints.py')
assert inventory['status']=='PASS' and inventory['checked_endpoints']==8
print('PASS: eight exact endpoint frames and all 35 block tests for each')
canonical=run('verify_local_endpoint.py')
assert canonical['status']=='PASS' and canonical['gradient_rank']==12
print('PASS: canonical singleton sharp local certificate')
from verify_rational_local import verify
files=sorted(ROOT.glob('*_local.json'))+sorted(ROOT.glob('*_local_certificate.json'))
assert len(files)==7
for p in files:
    r=verify(p)
    assert r['status']=='PASS' and r['rank']==12
    print('PASS:',p.name,'radius='+r['radius'],'growth='+r['growth_constant'])
print('PASS: all eight local certificates; elapsed %.3f seconds'%(time.perf_counter()-started))
print('Scope: exact finite constructions and local arithmetic. General classification and compactness are proved in the report.')
