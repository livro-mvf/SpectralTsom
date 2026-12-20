"""CompactModel shared Python tools (configuration, runs, references, manifests)."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]          # CompactModel/
EXE = ROOT / "_build" / "bin" / "tsomc_run"
