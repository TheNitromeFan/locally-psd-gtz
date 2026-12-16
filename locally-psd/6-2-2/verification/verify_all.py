#!/usr/bin/env python3
"""Check both degree-six expansions and the matrix attaining t = -2/3.

Only the Python standard library is required. The reduction to the
certificate is in ../proof.pdf.
"""
from pathlib import Path
import runpy


def main():
    root = Path(__file__).resolve().parent
    data = root / "certificate.json"

    print("Checking the attaining matrix", flush=True)
    runpy.run_path(str(root / "verify_attainment.py"), run_name="__main__")

    print("Expanding the degree-six certificate", flush=True)
    checker = runpy.run_path(str(root / "verify_certificate.py"))
    report = checker["verify"](checker["exact_json"](data.read_text(encoding="utf-8")))

    print("Checking the expansion independently", flush=True)
    independent = runpy.run_path(str(root / "verify_certificate_independent.py"))
    audit = independent["verify"](data)
    for key, expected in (("negative_coefficients", 34793),
                          ("zero_coefficients", 3967),
                          ("positive_coefficients", 0)):
        if report[key] != expected or audit[key] != expected:
            raise ArithmeticError("Unexpected coefficient count for " + key)
    print("PASS for (6,2,2). Both expansions have 34,793 negative and 3,967 zero coefficients.")


if __name__ == "__main__":
    main()
