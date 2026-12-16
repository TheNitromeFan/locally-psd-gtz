#!/usr/bin/env python3
"""Exact verification of PARTIAL GTZ extensions to(7,3),(8,3),(8,4).

Usage after unzipping: python3 -S run_all.py
Only the Python standard library is needed. The archive intentionally
contains only Python programs and the JSON files read by those programs.
This checks finite exact identities and sharpness examples, NOT a complete
unrestricted proof of any of the three endpoint assertions. Mathematical
reductions using the earlier six-row theorem are explained in the report.
"""
from pathlib import Path
import hashlib,importlib,json,sys,time
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent

def require(ok,message):
    if not ok:raise ArithmeticError(message)

def main():
    start=time.time()
    manifest=json.loads((ROOT/'verification_manifest.json').read_text())
    for name,digest in manifest['sha256'].items():
        require(hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,'File integrity: '+name)
    canonical=importlib.import_module('verify_canonical_7_3').verify(ROOT/'canonical_lp.json')
    verifier=importlib.import_module('verify_degree4_branch')
    excluded=[]
    for entry in manifest['degree4_certificates']:
        result=verifier.verify(ROOT/entry['file'])
        require(result['representative']==entry['branch'],'Certificate branch identity')
        expected_kind='positive_N_squared' if entry['certificate_type']=='positive_constant' else 'generic_minor_strictness'
        require(result['proof_kind']==expected_kind,'Certificate strictness type')
        excluded.append(result['representative'])
        if result['proof_kind']=='generic_minor_strictness':
            importlib.import_module('audit_degree4_chart').verify(ROOT/entry['file'])
    require(len(excluded)==len(set(excluded)),'Unique exact certificates')
    require(set(excluded)<=set(canonical['remaining']),'Certificates belong to LP-surviving cases')
    remaining=sorted(set(canonical['remaining'])-set(excluded))
    require(remaining==manifest['remaining_branches'],'Exact remaining-branch list')
    lp=json.loads((ROOT/'canonical_lp.json').read_text())
    labeled=sum(c['size'] for c in lp['cases'] if c['representative'] in remaining)
    require(labeled==manifest['remaining_labeled_families'],'Remaining labeled-family count')
    importlib.import_module('verify_order2_obstruction_s7').verify()
    importlib.import_module('verify_order2_obstruction_8_3').verify()
    importlib.import_module('verify_exact_extremizers').verify()
    importlib.import_module('verify_radon_counterexample').verify()
    importlib.import_module('verify_two_endpoint_obstruction').verify()
    print('\nALL EXACT CHECKS PASSED')
    print('Canonical branches:',canonical['orbits'])
    print('Exact linear exclusions:',canonical['excluded'])
    print('Additional exact degree-four exclusions:',len(excluded))
    print('Unresolved branches:',remaining)
    print('Unresolved labeled intersecting families:',labeled)
    print('No unrestricted endpoint proof is asserted.')
    print('Elapsed seconds:',round(time.time()-start,3))

if __name__=='__main__':main()
