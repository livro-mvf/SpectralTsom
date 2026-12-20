"""Run tsomc_run for one run_id and collect its outputs, logs and hashes."""

from __future__ import annotations

import csv
import hashlib
import json
import platform
import subprocess
import time
from pathlib import Path

import numpy as np
import yaml

from . import EXE, ROOT
from .params import Model


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_columns(path: Path, **cols):
    keys = list(cols)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(keys)
        for row in zip(*(cols[k] for k in keys)):
            w.writerow([repr(float(x)) for x in row])


def read_profile(path: Path):
    data = np.genfromtxt(path, delimiter=",", names=True, skip_header=1)
    return {k: np.asarray(data[k]) for k in data.dtype.names}


def read_csv(path: Path):
    data = np.genfromtxt(path, delimiter=",", names=True)
    return {k: np.atleast_1d(np.asarray(data[k])) for k in data.dtype.names}


def run(run_dir: Path, model: Model, N: int, dt: float, steps: int, psi0, v0, *,
        boundary=None, sources=None, snapshot_times=(), diag_stride=None, centre_index=None,
        dump_operator=False, log_dir: Path | None = None, run_id: str = "run",
        diag_log_points=0, centre_ratio_target=None):
    """Execute one solver run in run_dir and return its parsed summary."""
    run_dir.mkdir(parents=True, exist_ok=True)
    write_columns(run_dir / "ic.csv", psi=psi0, v=v0)
    cfg = {
        "run_id": run_id,
        "model": model.yaml_block(),
        "mesh": {"N": int(N), "length": 1.0},
        "time": {"dtau_solver": float(dt), "steps": int(steps)},
        "initial_condition": {"file": "ic.csv"},
        "boundary": boundary or {"west": {"a": 0.0, "b": 1.0, "gamma": 0.0},
                                 "east": {"a": 0.0, "b": 1.0, "gamma": 0.0}},
        "output": {"snapshot_times": [float(t) for t in snapshot_times],
                   "diag_stride": int(diag_stride or max(1, steps // 1000)),
                   "dump_operator": bool(dump_operator)},
    }
    if diag_log_points:
        cfg["output"]["diag_log_points"] = int(diag_log_points)
    if centre_ratio_target is not None:
        cfg["output"]["centre_ratio_target"] = float(centre_ratio_target)
    if centre_index is not None:
        cfg["output"]["centre_index"] = int(centre_index)
    if sources is not None:
        rate, s_psi, s_m, s_v = sources
        write_columns(run_dir / "sources.csv", psi=s_psi, m=s_m, v=s_v)
        cfg["sources"] = {"file": "sources.csv", "time_rate": float(rate)}
    cfg_path = run_dir / "run.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    t0 = time.time()
    proc = subprocess.run([str(EXE), str(cfg_path), str(run_dir / "out")], capture_output=True, text=True)
    log_dir = log_dir or run_dir
    log_dir.mkdir(parents=True, exist_ok=True)
    (log_dir / f"{run_id}.stdout.log").write_text(proc.stdout)
    (log_dir / f"{run_id}.stderr.log").write_text(proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"tsomc_run failed for {run_id}: {proc.stdout}{proc.stderr}")
    summary = yaml.safe_load((run_dir / "out" / "summary.yaml").read_text())
    summary["run_id"] = run_id
    summary["config_sha256"] = sha256(cfg_path)
    summary["python_wall_seconds"] = time.time() - t0
    return summary


def environment():
    out = {"python": platform.python_version(), "platform": platform.platform(),
           "executable": str(EXE.relative_to(ROOT)), "executable_sha256": sha256(EXE)}
    lib = ROOT / "_build" / "bgclib" / "libbgclib.a"
    if not lib.exists():
        found = list((ROOT / "_build").rglob("libbgclib.a"))
        lib = found[0] if found else None
    if lib:
        out["bgclib_sha256"] = sha256(lib)
    return out


def write_manifest(case_dir: Path, payload: dict):
    payload = dict(payload)
    payload["environment"] = environment()
    payload["config_sha256"] = sha256(case_dir / "config.yaml")
    hashes = {}
    for sub in ("data", "tables", "figures"):
        for f in sorted((case_dir / sub).glob("*")) if (case_dir / sub).exists() else []:
            if f.is_file():
                hashes[str(f.relative_to(case_dir))] = sha256(f)
    payload["output_sha256"] = hashes
    payload["generated_unix"] = time.time()
    text = json.dumps(payload, indent=2, default=float)
    (case_dir / "manifest.json").write_text(text)                      # latest run (any profile)
    if payload.get("profile"):
        (case_dir / f"manifest_{payload['profile']}.json").write_text(text)  # kept per profile


def norms(num, exact, h):
    e = np.asarray(num) - np.asarray(exact)
    return {"L1": float(h * np.abs(e).sum()), "L2": float(np.sqrt(h * (e * e).sum())),
            "Linf": float(np.abs(e).max())}
