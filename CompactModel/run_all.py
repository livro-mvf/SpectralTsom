"""Campaign driver.

    python3 run_all.py --list
    python3 run_all.py --validate-only [--quick]      # shared infrastructure tests (T1-T9)
    python3 run_all.py --case C06 [--profile smoke|production] [--resume] [--dry-run]
    python3 run_all.py --all [--profile ...] [--resume] [--dry-run]

Only cases whose folder contains run.py are executable; the others are listed
with their registry status.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--case", nargs="*")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--profile", default="smoke", choices=["smoke", "production"])
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--validate-only", action="store_true")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()

    cases = yaml.safe_load((ROOT / "cases_manifest.yaml").read_text())["cases"]
    if args.list:
        for cid, c in cases.items():
            ready = (ROOT / c["folder"] / "run.py").exists()
            print(f"{cid:4} {c['status']:12} {'runnable' if ready else '-':9} {c['label']:34} {c['folder']}")
        return 0
    if args.validate_only:
        cmd = [sys.executable, str(ROOT / "_shared" / "tests" / "validate_shared.py")] + (["--quick"] if args.quick else [])
        return subprocess.call(cmd)

    selected = list(cases) if args.all else (args.case or [])
    failures = 0
    for cid in selected:
        c = cases[cid]
        script = ROOT / c["folder"] / "run.py"
        if not script.exists():
            print(f"{cid}: not implemented ({c['status']})")
            continue
        cmd = [sys.executable, str(script), "--profile", args.profile] + (["--resume"] if args.resume else [])
        print("$", " ".join(cmd))
        if not args.dry_run:
            failures += subprocess.call(cmd) != 0
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
