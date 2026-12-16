#!/usr/bin/env python3
"""Verify the complete exact certificate chain for real GTZ(6,3).

Run from any directory: python3 -S /path/to/verify_all.py
Only the Python standard library and the three adjacent JSON files are read.
The analytic implications of the certificates are proved in the companion
manuscript; no manuscript or numerical discovery data are runtime inputs.
"""
from pathlib import Path
import runpy
import time


def main():
    start = time.time()
    root = Path(__file__).resolve().parent
    jobs = [
        ('verify_basic_identities.py', 'verify', ()),
        ('verify_conic_genericity.py', 'verify', ()),
        ('verify_conic_identity.py', 'verify', ()),
        ('verify_canonical_all_branches.py', 'verify',
         (root/'canonical_all_branch_certificate.json',)),
        ('verify_branch4_linear.py', 'verify', ()),
        ('verify_degree6_preordering_certificate.py', 'verify',
         (root/'exact_star1_canonical_preordering_certificate.json',)),
        ('audit_star1_chart.py', 'verify',
         (root/'exact_star1_canonical_preordering_certificate.json',)),
        ('verify_branch0_degree10.py', 'main',
         (root/'exact_branch0_degree10_certificate.json',)),
        ('audit_branch0_orbits.py', 'verify',
         (root/'exact_branch0_degree10_certificate.json',)),
        ('verify_order2_obstruction.py', 'verify', ()),
    ]
    for name, entry, args in jobs:
        print('\nRunning '+name, flush=True)
        namespace = runpy.run_path(str(root/name))
        result = namespace[entry](*args)
        if isinstance(result, dict) and result.get('status') not in (None, 'PASS'):
            raise ArithmeticError('Unexpected verifier result: '+name)
        print('PASS '+name, flush=True)
    print('\nALL EXACT GTZ(6,3) CERTIFICATE CHECKS PASSED')
    print('194 canonical cases: 192 excluded linearly, case 1 by degree six,')
    print('and case 0 by degree ten with explicit ordinary Plucker ideal membership.')
    print('Sharp attaining projection verified: max least eigenvalue = 1/6.')
    print('Total verification time:', round(time.time()-start, 3), 'seconds.')


if __name__ == '__main__':
    main()
