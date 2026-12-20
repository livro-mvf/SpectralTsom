"""S04 — sensitivity to dtau_micro. See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
from tsomc.cases import Case                     # noqa: E402
from tsomc.sensitivity import run_sensitivity    # noqa: E402

run_sensitivity(Case(__file__))
