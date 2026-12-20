"""C07 — MMS convergence (tab:conv_A2). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
from tsomc.cases import Case            # noqa: E402
from tsomc.mms_case import run_mms_case  # noqa: E402

run_mms_case(Case(__file__))
