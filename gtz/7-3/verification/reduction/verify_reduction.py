#!/usr/bin/env python3
"""Run the exact GTZ(7,3) certificate chain; Python standard library only.

Default: python3 -S VERIFY.py
Quick local checks: python3 -S VERIFY.py --group boundary
File integrity only: python3 -S VERIFY.py --integrity-only

This verifies the recorded partial results, not the two open GTZ(7,3) branches.
"""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
GROUPS = {
    "prior_6_3": ("verify_all.py", "Previously established six-row input"),
    "base_592": ("run_all.py", "604-class census and first 592 exclusions"),
    "additional_10": ("run_all.py", "Ten further exact exclusions and analytic identities"),
    "boundary": ("run_all.py", "Eight conic endpoints and eight sharp local certificates"),
}


def integrity():
    manifest = json.loads((ROOT / "MANIFEST.json").read_text(encoding="utf-8"))
    for name, expected in manifest["sha256"].items():
        relative = Path(name)
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Invalid manifest path: " + name)
        file = ROOT / relative
        if not file.is_file():
            raise FileNotFoundError(name)
        digest = hashlib.sha256(file.read_bytes()).hexdigest()
        if digest != expected:
            raise ArithmeticError("SHA-256 mismatch: " + name)
    print("PASS: integrity of %d files" % len(manifest["sha256"]), flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled: do not use -O or -OO.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=list(GROUPS), action="append", help="Run only this tier; repeat to select several.")
    parser.add_argument("--integrity-only", action="store_true")
    parser.add_argument("--summary", type=Path, help="Optionally save a JSON execution summary to this path.")
    args = parser.parse_args()
    started = time.perf_counter()
    integrity()
    if args.integrity_only:
        return
    selected = args.group or list(GROUPS)
    records = []
    for group in selected:
        runner, description = GROUPS[group]
        directory = ROOT / "verification" / group
        print("\n=== %s: %s ===" % (group, description), flush=True)
        began = time.perf_counter()
        result = subprocess.run([sys.executable, "-B", "-S", "-u", str(directory / runner)], cwd=directory)
        records.append({"group": group, "exit_code": result.returncode, "seconds": round(time.perf_counter() - began, 3)})
        if result.returncode:
            raise RuntimeError("Exact verification failed: " + group)
    summary = {
        "status": "PASS", "python": sys.version, "groups": records,
        "seconds": round(time.perf_counter() - started, 3),
        "scope": "Exact finite checks supporting partial GTZ(7,3) results and the six-row input.",
        "gtz_7_3_status": "602/604 classes excluded; empty and singleton families remain unresolved.",
    }
    if args.summary:
        args.summary.parent.mkdir(parents=True, exist_ok=True)
        args.summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("\nALL SELECTED EXACT CHECKS PASSED", flush=True)
    print(summary["gtz_7_3_status"], flush=True)
    print("Total seconds:", summary["seconds"], flush=True)


if __name__ == "__main__":
    main()
