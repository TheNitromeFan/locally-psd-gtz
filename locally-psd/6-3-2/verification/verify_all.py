#!/usr/bin/env python3
"""Run the exact attainment and both independent endpoint certificates.

From the case directory, run
    python3 verification/verify_all.py

Only the Python standard library and the two included JSON files are used.
No optimization solver or floating-point proof decisions are involved.
The mathematical proof explains the strictness and interpolation arguments;
these programs check the finite identities, signs, and attaining matrix.
"""
from pathlib import Path
import runpy


def main():
    root = Path(__file__).resolve().parent
    jobs = (
        ("verify_attainment.py", None),
        ("verify_compact_sos.py", "compact_sos_certificate.json"),
        ("audit_compact_sos_independent.py", "compact_sos_certificate.json"),
        ("verify_chamber_certificate.py", "chamber_certificate.json"),
        ("audit_chamber_certificate_independent.py", "chamber_certificate.json"),
    )
    for filename, data in jobs:
        print("\nRunning " + filename, flush=True)
        namespace = runpy.run_path(str(root / filename))
        result = namespace["verify"]() if data is None else namespace["verify"](root / data)
        if not isinstance(result, dict) or result.get("status") != "PASS":
            raise RuntimeError("Unexpected status from " + filename)
        if filename == "verify_attainment.py":
            print("PASS exact spectrum and all 41 required principal minors")
            print("PASS 120 indexed Plucker relations and 41 determinant identities")
            print("PASS exact doubled-triangle geometry")
        print("PASS " + filename, flush=True)
    print("\nALL EXACT CHECKS PASSED")
    print("Proved endpoint for (n,d,k)=(6,3,2): tau=sqrt(3)-2, sqrt(3)>0")


if __name__ == "__main__":
    main()
