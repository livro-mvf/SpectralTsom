"""Common machinery for the campaign case folders.

A case's run.py does:

    case = Case(__file__)                    # parses --profile/--resume, loads config.yaml
    r = case.run("P1a", model, N, tau_f, C, psi0, v0, ...)
    case.dump("results", rows)               # data/results_<profile>.csv
    case.table("tab_x", header, tex_rows, csv_header, csv_rows)
    case.finish(checks, claims, summary_md)  # RESULTS_<profile>.md + manifest.json, exit code

Every row written through Case.row() carries the standard columns required by
the campaign (case_id, run_id, variant, all model parameters, N, h, dtau_solver,
steps, tau_final, bc, stop_reason).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import yaml

from . import ROOT
from .params import Model, legacy_steps
from .runner import read_csv, read_profile, run, write_manifest


def centres(N):
    return (np.arange(N) + 0.5) / N


def sin2(x):
    return np.sin(np.pi * x) ** 2


def gaussian(x, s=0.04, mu=0.5):
    return np.exp(-0.5 * ((x - mu) / s) ** 2) / (s * math.sqrt(2 * math.pi))


def fick_neumann(x, D, tau, s0=0.04, mu=0.5, images=6):
    """Exact Fickian evolution of a Gaussian on [0,1] with no-flux walls (images)."""
    s = math.sqrt(s0 * s0 + 2 * D * tau)
    return sum(gaussian(x, s, mu + 2 * k) + gaussian(x, s, -mu + 2 * k) for k in range(-images, images + 1))


def variance(x, psi, h):
    m = h * psi.sum()
    return float(h * np.sum((x - 0.5) ** 2 * psi) / m)


def l2(a, b, h):
    return float(np.sqrt(h * np.sum((np.asarray(a) - np.asarray(b)) ** 2)))


@dataclass
class RunResult:
    run_id: str
    model: Model
    N: int
    h: float
    x: np.ndarray
    dt: float
    steps: int
    summary: dict
    diag: dict
    profiles: list = field(default_factory=list)

    @property
    def tau_final(self):
        return self.dt * self.steps


class Case:
    def __init__(self, file):
        self.dir = Path(file).resolve().parent
        ap = argparse.ArgumentParser()
        ap.add_argument("--profile", default="production", choices=["smoke", "production"])
        ap.add_argument("--resume", action="store_true", help="reuse finished runs")
        self.args = ap.parse_args()
        self.profile = self.args.profile
        self.cfg = yaml.safe_load((self.dir / "config.yaml").read_text())
        self.case_id = self.cfg["case_id"]
        for sub in ("data", "tables", "figures", "logs", "runs"):
            (self.dir / sub).mkdir(exist_ok=True)
        self.t0 = time.time()
        self.runs = []

    @property
    def smoke(self):
        return self.profile == "smoke"

    def p(self, key):
        """Profile-dependent setting: cfg['profiles'][profile][key], else cfg['common'][key]."""
        prof = self.cfg.get("profiles", {}).get(self.profile, {})
        return prof[key] if key in prof else self.cfg["common"][key]

    # ------------------------------------------------------------------ runs
    def run(self, run_id, model, N, tau_f, C, psi0, v0, *, snapshot_times=(), boundary=None, sources=None,
            diag_points=1000, diag_log_points=0, centre_ratio_target=None, dt=None, steps=None):
        if dt is None:
            dt, steps = legacy_steps(N, tau_f, C)
        rid = f"{self.profile}_{run_id}"
        rdir = self.dir / "runs" / rid
        done = (rdir / "out" / "summary.yaml").exists()
        if not (self.args.resume and done):
            run(rdir, model, N, dt, steps, psi0, v0, boundary=boundary, snapshot_times=snapshot_times, sources=sources,
                diag_stride=max(1, steps // diag_points), centre_index=N // 2, log_dir=self.dir / "logs",
                run_id=rid, diag_log_points=diag_log_points, centre_ratio_target=centre_ratio_target)
        summary = yaml.safe_load((rdir / "out" / "summary.yaml").read_text())
        diag = read_csv(rdir / "out" / "diagnostics.csv")
        profs = [read_profile(rdir / "out" / f"profiles_{k}.csv") for k in range(len(snapshot_times))
                 if (rdir / "out" / f"profiles_{k}.csv").exists()]
        r = RunResult(run_id, model, N, 1.0 / N, centres(N), dt, steps, summary, diag, profs)
        self.runs.append(r)
        print(f"  [{self.case_id}] {run_id}: {summary['stop_reason']}, {steps} steps, "
              f"{summary.get('wall_seconds', 0):.1f}s", flush=True)
        return r

    def row(self, r: RunResult, variant="revised", bc="no-flux M_xi=0", **extra):
        return {"case_id": self.case_id, "run_id": r.run_id, "variant": variant, **r.model.columns(),
                "q1": r.model.q, "N": r.N, "h": r.h, "dtau_solver": r.dt, "steps": r.steps,
                "tau_final": r.tau_final, "bc": bc, "stop_reason": r.summary["stop_reason"], **extra}

    # --------------------------------------------------------------- outputs
    def dump(self, name, rows, folder="data"):
        if not rows:
            return None
        path = self.dir / folder / f"{name}_{self.profile}.csv"
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        return path

    def table(self, name, colspec, header_tex, tex_rows, csv_rows, caption=""):
        self.dump(name, csv_rows, folder="tables")
        body = [f"% Generated by {self.dir.name}/run.py --profile {self.profile}; do not edit by hand.",
                f"% {caption}" if caption else "%", rf"\begin{{tabular}}{{{colspec}}}", r"\hline",
                header_tex + r" \\", r"\hline"] + [t + r" \\" for t in tex_rows] + [r"\hline", r"\end{tabular}"]
        (self.dir / "tables" / f"{name}_{self.profile}.tex").write_text("\n".join(body) + "\n")

    def legacy_csv(self, key):
        rel = self.cfg.get("historical", {}).get(key)
        if not rel:
            return []
        path = (ROOT / rel).resolve()
        return list(csv.DictReader(open(path))) if path.exists() else []

    def finish(self, checks: dict, claims: dict | None = None, summary_md: str = "", extra: dict | None = None):
        checks = {k: bool(v) for k, v in checks.items()}
        claims = {k: bool(v) for k, v in (claims or {}).items()}
        verdict = "PASS" if all(checks.values()) else "FAIL"
        lines = [f"# {self.case_id} — results ({self.profile} profile)", "",
                 f"Manuscript item: `{self.cfg.get('latex_label', '-')}`. Generated by `run.py --profile "
                 f"{self.profile}` in {time.time() - self.t0:.0f} s. Status: **{verdict}**.", "",
                 "## Acceptance checks (numerical correctness)", "", "| Check | Result |", "|---|---|"]
        lines += [f"| {k} | {'PASS' if v else 'FAIL'} |" for k, v in checks.items()]
        if claims:
            lines += ["", "## Manuscript claims evaluated with the revised model", "",
                      "These are statements of the manuscript, checked against the revised results. "
                      "A `not supported` result is a finding about the paper, not a code failure.", "",
                      "| Claim | Revised result |", "|---|---|"]
            lines += [f"| {k} | {'supported' if v else '**not supported**'} |" for k, v in claims.items()]
        if summary_md:
            lines += ["", summary_md.strip()]
        (self.dir / f"RESULTS_{self.profile}.md").write_text("\n".join(lines) + "\n")
        payload = {"case_id": self.case_id, "latex_label": self.cfg.get("latex_label"), "profile": self.profile,
                   "status": verdict, "checks": checks, "manuscript_claims_revised": claims,
                   "runs": [{"run_id": r.run_id, **{k: r.summary[k] for k in
                             ("stop_reason", "steps_done", "dtau_solver", "wall_seconds", "ksp_iterations_total")
                             if k in r.summary}} for r in self.runs],
                   "command": f"python3 {self.dir.name}/run.py --profile {self.profile}", **(extra or {})}
        write_manifest(self.dir, payload)
        print(json.dumps({"case": self.case_id, "profile": self.profile, "status": verdict, "checks": checks,
                          "claims": claims}, indent=1, default=str))
        sys.exit(0 if verdict == "PASS" else 1)


EPS = float(np.finfo(float).eps)


def mass_conserved(summary, steps):
    """Round-off criterion: |M^n - M^0|_max <= steps * eps * M^0 (per-step drift at most one ulp of the mass).
    A fixed absolute tolerance is not appropriate because round-off accumulates with the number of steps."""
    return summary["max_abs_mass_drift"] <= max(1, steps) * EPS * abs(summary["mass0"])


def md_table(header, rows, fmt=None):
    fmt = fmt or {}
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(
            (fmt.get(h, "{}").format(r[h]) if isinstance(r[h], (int, float)) else str(r[h])) for h in header) + " |")
    return "\n".join(out)


def sci_tex(v, digits=2):
    if v == 0 or not math.isfinite(v):
        return f"${v}$"
    e = int(math.floor(math.log10(abs(v))))
    return rf"${v / 10 ** e:.{digits}f}\times10^{{{e}}}$"
