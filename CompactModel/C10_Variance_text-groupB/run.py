"""C10 — Group B variance (text claim). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                     # noqa: E402

from tsomc.cases import Case, md_table, sin2, variance                 # noqa: E402
from tsomc.params import Model                                         # noqa: E402

case = Case(__file__)
cfg, c = case.cfg, case.cfg["common"]
N, tf, times = case.p("N"), case.p("tau_final"), case.p("sample_times")
x = (np.arange(N) + 0.5) / N
uniform_var = float(np.sum((x - 0.5) ** 2) / N)        # discrete variance of a uniform profile (1/12 - h^2/12)
leg = defaultdict(dict)
for rw in case.legacy_csv("legacy_profiles"):
    leg[(rw["case"], float(rw["time"]))].setdefault("x", []).append(float(rw["x"]))
    leg[(rw["case"], float(rw["time"]))].setdefault("psi", []).append(float(rw["psi"]))
rows = []
for name, a in cfg["alphas"].items():
    model = Model.from_lambda_c(a, a, c["theta"], c["lambda_c"])
    r = case.run(name, model, N, tf, c["C"], sin2(x), np.zeros(N), snapshot_times=times, diag_log_points=300)
    row = case.row(r, uniform_variance_discrete=uniform_var)
    for k, t in enumerate(times):
        row[f"variance_tau_{t:g}"] = variance(x, r.profiles[k]["psi"], r.h)
        L = leg.get((name, t))
        if L and len(L["psi"]) == N:
            row[f"legacy_variance_tau_{t:g}"] = variance(np.array(L["x"]), np.array(L["psi"]), r.h)
    row["printed_tau_0.1"] = cfg["historical"]["printed_tau_0_1"][name]
    rows.append(row)
case.dump("groupB_revised", rows)
t01 = "variance_tau_0.1"
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows)}
claims = {"sigma^2(0.1) decreases with alpha": all(a[t01] > b[t01] for a, b in zip(rows, rows[1:])),
          "printed sigma^2(0.1) values reproduced to 3 decimals": all(abs(r[t01] - r["printed_tau_0.1"]) < 5e-4 for r in rows)}
if not case.smoke:
    claims["all cases converge to the uniform variance (1/12) by tau = 5"] = all(
        abs(r["variance_tau_5"] - uniform_var) < 1e-6 for r in rows)
cols = ["run_id", "alpha", "q1", t01] + (["legacy_variance_tau_0.1"] if "legacy_variance_tau_0.1" in rows[0] else []) + ["printed_tau_0.1"]
md = "\n".join(["## Revised variance of Psi", "", md_table(cols, rows, {t01: "{:.5f}", "legacy_variance_tau_0.1": "{:.5f}",
                                                                       "q1": "{:.2f}", "printed_tau_0.1": "{:.4f}"}),
                "", f"Discrete uniform variance (equilibrium limit) = {uniform_var:.8f}.",
                "This is a text claim without a table; the revised values are in data/groupB_revised_*.csv."])
case.finish(checks, claims, md)
