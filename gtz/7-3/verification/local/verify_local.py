"""Reproduce the local certificates using Python's standard library only.

Run from the exported package with `python -S VERIFY_LOCAL.py`.
Input hashes are checked first. Verifiers run in a temporary copy, preserving
the supplied reports and manifest across repeated verification runs.
"""
from pathlib import Path
import hashlib,json,shutil,subprocess,sys,tempfile,time

ROOT=Path(__file__).resolve().parent
CHECKS=(
    ('Tetrahedral neighborhood','verify_tetra_radius.py',()),
    ('Tetrahedral whole-box membership','verify_tetra_membership.py',()),
    ('Original five-direction chart bridges','verify_five_chart_bridges.py',()),
    ('Original empty-endpoint membership','verify_empty_endpoint_membership.py',()),
    ('Balanced empty-endpoint neighborhoods','verify_balanced_chart.py',('--all',)),
    ('Enlarged empty-endpoint membership','verify_balanced_empty_membership.py',()),
    ('Singleton overlap-zero neighborhoods','verify_singleton_balanced.py',()),
    ('Singleton whole-box membership','verify_singleton_membership.py',()),
)


def main():
    if not __debug__:
        raise SystemExit('Assertions must be enabled; do not use Python -O.')
    start=time.time();manifest=json.loads((ROOT/'SHA256SUMS.json').read_text())
    for filename,expected in manifest['sha256'].items():
        if hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()!=expected:
            raise SystemExit('Input integrity check failed: '+filename)
    results=[]
    with tempfile.TemporaryDirectory(prefix='gtz7_dec4_local_') as temp:
        work=Path(temp)/'certificates';shutil.copytree(ROOT/'certificates',work)
        for title,script,args in CHECKS:
            print(title+': checking',flush=True);began=time.time()
            result=subprocess.run([sys.executable,'-S',str(work/script),*args],cwd=work,
                                  stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
            record=dict(check=title,status='PASS' if result.returncode==0 else 'FAIL',seconds=time.time()-began,
                        stdout=result.stdout,stderr=result.stderr)
            results.append(record);print(title+': '+record['status'],flush=True)
            if result.returncode!=0:
                break
    status='PASS' if len(results)==len(CHECKS) and all(r['status']=='PASS' for r in results) else 'FAIL'
    report=dict(status=status,date='2026-12-04',scope='Local certificates only; no global GTZ exclusion.',
                global_classes_excluded=602,global_classes_total=604,global_remaining=['empty','singleton'],
                immutable_files_checked=len(manifest['sha256']),checks=results,seconds=time.time()-start)
    (ROOT/'VERIFICATION_RESULT.json').write_text(json.dumps(report,indent=2))
    print(status+': local checks only; global count remains 602/604.',flush=True)
    if status!='PASS':
        raise SystemExit(1)


if __name__=='__main__':main()
