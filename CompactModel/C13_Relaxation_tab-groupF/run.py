"""C13 — Group F relaxation (tab:groupF). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                     # noqa: E402

from tsomc.cases import Case, md_table, sin2                           # noqa: E402
from tsomc.params import Model                                         # noqa: E402

case = Case(__file__)
cfg, c = case.cfg, case.cfg["common"]
N = case.p("N")
x = (np.arange(N) + 0.5) / N
legacy = {}
for rw in case.legacy_csv("legacy_csv"):
    legacy.setdefault(float(rw["initial_fraction"]), []).append((float(rw["time"]), float(rw["center_ratio"])))
model = Model.from_lambda_c(c["alpha"], c["rho"], c["theta"], c["lambda_c"])
rows = []
for f0 in cfg["initial_fractions"]:
    psi0 = sin2(x)
    r = case.run(f"f{f0:g}", model, N, c["tau_final"], c["C"], psi0, f0 * psi0, snapshot_times=c["sample_times"],
                 diag_log_points=400)
    row = case.row(r, initial_fraction=f0, f_eq=1 - model.phi)
    row["ratio_tau_0"] = f0
    for k, t in enumerate(c["sample_times"]):
        row[f"ratio_tau_{t:g}"] = float(r.profiles[k]["v"][N // 2] / r.profiles[k]["psi"][N // 2])
        if f0 in legacy:
            tl, rl = min(legacy[f0], key=lambda z: abs(z[0] - t))
            row[f"legacy_ratio_tau_{t:g}"] = rl
            row[f"legacy_sample_tau_{t:g}"] = tl
    i = int(np.argmax(r.diag["centre_ratio"]))
    row["max_centre_ratio"] = float(r.diag["centre_ratio"][i])
    row["tau_of_max"] = float(r.diag["tau"][i])
    rows.append(row)
case.dump("groupF_revised", rows)
r0 = rows[0]
pr = cfg["historical"]["printed"]
case.table("tab_groupF_revised", "lcccc", r"$\tau$ & 0 & 1 & 2 & 5",
           ["Centre ratio (revised) & " + " & ".join(f"{r0[f'ratio_tau_{t:g}']:.3f}" for t in (0, 1, 2, 5)),
            "Centre ratio (printed) & " + " & ".join(f"{pr[float(t)]:.3f}" for t in (0, 1, 2, 5))],
           [{"tau": t, "revised": r0[f"ratio_tau_{t:g}"], "printed": pr[float(t)],
             "legacy_csv": r0.get(f"legacy_ratio_tau_{t:g}")} for t in (0, 1, 2, 5)],
           caption="Group F revised: centre retained fraction, initial fraction 0, equilibrium 0.6")
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows)}
claims = {"transient overshoot above 0.6 near tau = 1": r0["ratio_tau_1"] > 0.6,
          "printed centre ratios reproduced to 3 decimals": all(abs(r0[f"ratio_tau_{t:g}"] - pr[float(t)]) < 5e-4 for t in (1, 2, 5)),
          "centre ratio equals 0.600 at tau = 5 (3 decimals)": abs(r0["ratio_tau_5"] - 0.6) < 5e-4}
md = "\n".join(["## Revised centre retained fraction", "",
                md_table(["run_id", "initial_fraction", "ratio_tau_1", "ratio_tau_2", "ratio_tau_5", "max_centre_ratio",
                          "tau_of_max"] + [k for k in ("legacy_ratio_tau_1", "legacy_ratio_tau_2") if k in r0], rows,
                         {k: "{:.4f}" for k in ("ratio_tau_1", "ratio_tau_2", "ratio_tau_5", "max_centre_ratio",
                                               "tau_of_max", "legacy_ratio_tau_1", "legacy_ratio_tau_2")}),
                "", "Rows f0.3 and f1 are the extra legacy initial partitions (not in the manuscript table)."])
case.finish(checks, claims, md)
