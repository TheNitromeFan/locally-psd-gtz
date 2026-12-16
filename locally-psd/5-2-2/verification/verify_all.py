#!/usr/bin/env python3
"""Check both degree-eight expansions and the matrix attaining t = -2/5.

The two coefficient verifiers use the Python standard library. The exact
attainment check uses SymPy. The reduction to the certificate is in
../proof.pdf.
"""
from pathlib import Path
import runpy


def main():
    if not __debug__:
        raise SystemExit("Run this verifier without -O or -OO.")
    root = Path(__file__).resolve().parent
    data = root / "certificate.json"

    print("Checking the attaining matrix", flush=True)
    runpy.run_path(str(root / "verify_attainment.py"), run_name="__main__")

    print("Expanding the degree-eight certificate", flush=True)
    checker = runpy.run_path(str(root / "verify_certificate.py"))
    report = checker["verify"](checker["exact_json"](data.read_text(encoding="utf-8")))

    print("Checking the expansion independently", flush=True)
    independent = runpy.run_path(str(root / "verify_certificate_independent.py"))
    audit = independent["run"](data)["full_expansion"]
    for key, expected in (("negative_coefficients", 21910),
                          ("zero_coefficients", 2400),
                          ("positive_coefficients", 0)):
        if report[key] != expected or audit[key] != expected:
            raise ArithmeticError("Unexpected coefficient count for " + key)
    print("PASS for (5,2,2). Both expansions have 21,910 negative and 2,400 zero coefficients.")


if __name__ == "__main__":
    main()
