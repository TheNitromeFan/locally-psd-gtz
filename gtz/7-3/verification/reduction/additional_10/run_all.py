#!/usr/bin/env python3
"""Run all new exact GTZ(7,3) checks. Python standard library only.

Usage: python3 -S run_all.py
The previous 592 exclusions and 604-class cover are established inputs
from gtz_extensions_verification.zip; this archive verifies the supplement.
"""
from pathlib import Path
from itertools import combinations, permutations
import hashlib, importlib, json, runpy, time

def main():
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / 'verification_manifest.json').read_text())
    started = time.time()
    for name, expected in manifest['sha256'].items():
        path = root / name
        if path.parent != root or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ArithmeticError('File hash mismatch: ' + name)
    triples = list(combinations(range(7), 3))
    verified = set()
    for entry in manifest['certificates']:
        print('\nVERIFY', entry['case'], entry['file'], flush=True)
        data = json.loads((root / entry['file']).read_text())
        marked = set(map(tuple, data['marked']))
        case = sum(1 << triples.index(S) for S in marked)
        if case != entry['case']:
            raise ArithmeticError('Certificate branch mismatch')
        stabilizer = sum(
            {tuple(sorted(pi[i] for i in S)) for S in marked} == marked
            for pi in permutations(range(7))
        )
        if 5040 // stabilizer != entry['labeled_orbit_size']:
            raise ArithmeticError('Incorrect orbit size')
        module = importlib.import_module(entry['verifier'])
        module.verify(root / entry['file'])
        if entry.get('independent_chart_audit'):
            importlib.import_module(entry['independent_chart_audit']).verify(root / entry['file'])
        verified.add(case)
    if sorted(verified) != manifest['new_exclusions']:
        raise ArithmeticError('Incorrect exact exclusion count')
    if sorted(verified | set(manifest['remaining'])) != manifest['original_twelve']:
        raise ArithmeticError('Incomplete twelve-case status partition')
    for name in manifest['arithmetic_checks']:
        print('\nARITHMETIC', name, flush=True)
        runpy.run_path(str(root / name), run_name='__main__')
    print('\nALL NEW EXACT CHECKS PASSED', flush=True)
    print('New exclusions:', sorted(verified), flush=True)
    print('Remaining:', manifest['remaining'], flush=True)
    print('Total excluded, including previous verified 592:', 592 + len(verified), 'of 604', flush=True)
    print('Full endpoint is not proved unless the remaining list is empty.', flush=True)
    print('Seconds:', round(time.time() - started, 3), flush=True)

if __name__ == '__main__':
    main()
