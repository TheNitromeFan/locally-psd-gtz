#!/usr/bin/env python3
"""Exact checks for the endpoint tau_min(6,3,3)=4*sqrt(5)-9.

From the case directory, run
    python3 verification/verify_all.py
Only the Python standard library is required. No optimizer, numerical linear
algebra package, network access, or floating-point proof test is used.

This package contains only verification programs and the JSON files they read.
The mathematical proof is in ../proof.pdf and ../proof.tex.
The programs verify every finite coefficient/combinatorial hypothesis of that
proof. Standard facts such as Jensen's inequality and the Hessian convexity
criterion are justified in the accompanying mathematical argument, not by a
formal theorem prover.

Data conventions: plucker_sign_patterns.json labels vertices 0,...,5 and
indexes their 20 triples in lexicographic order, starting with index 0.
The written proof labels vertices 1,...,6 and coordinate indices 1,...,20.
The proof and data use the same ordering, shifted by one.

Checks:
  1. Exact conference matrix, projector, spectrum and 41 principal minors.
  2. All 2^19 normalized sign assignments and the exhaustive four-orbit split.
  3. Three rational transport matrices and all 380 field inequalities.
  4. Petersen-matrix identities and every bound used in the entropy proof.
  5. An independent rational-interval check of the transports, which does not
     use the quadratic-field implementation in check 3.

The square root always means the positive real embedding of Q(sqrt(5)).
"""
if not __debug__:
    raise SystemExit("Run this verifier without -O or -OO.")

from pathlib import Path
import runpy
import time
import verify_attainment
import verify_classification
import verify_transport
import prove_product_inequality

def main():
    folder=Path(__file__).resolve().parent
    started=time.perf_counter()
    print("1. Exact attainment")
    result=verify_attainment.verify()
    assert result['verified'] and result['principal_minors_checked']==41
    print("PASS: spectrum, projection, all 41 principal minors, 225 Plucker relations")
    print("\n2. Exhaustive sign classification")
    verify_classification.verify(folder/'plucker_sign_patterns.json')
    print("\n3. Nonicosahedral transport certificates")
    verify_transport.verify()
    print("\n4. Icosahedral product-inequality hypotheses")
    prove_product_inequality.main()
    print("\n5. Independent interval audit")
    runpy.run_path(str(folder/'audit_transport_interval.py'),run_name='__main__')
    print("\nALL EXACT CHECKS PASSED")
    print("Together with the stated analytic argument: tau_min(6,3,3)=4*sqrt(5)-9.")
    print("Elapsed seconds:",round(time.perf_counter()-started,3))

if __name__=='__main__':main()
