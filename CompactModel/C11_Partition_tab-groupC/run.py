"""C11 — Group C equilibrium partition (tab:groupC). See README.md.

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
N, tf = case.p("N"), case.p("tau_final")
x = (np.arange(N) + 0.5) / N
legacy = {rw["case"]: rw for rw in case.legacy_csv("legacy_csv")}
rows = []
for name, a in cfg["alphas"].items():
    model = Model.from_lambda_c(a, cfg["sum_alpha_rho"] - a, c["theta"], c["lambda_c"])
    r = case.run(name, model, N, tf, c["C"], sin2(x), np.zeros(N), diag_log_points=300)
    ratio = float(r.diag["centre_ratio"][-1])
    L = legacy.get(name)
    rows.append(case.row(r, centre_ratio_final=ratio, analytic=1 - model.phi, abs_error=abs(ratio - (1 - model.phi)),
                         legacy_csv_centre_ratio=float(L["center_ratio"]) if L else None,
                         printed=cfg["historical"]["printed"][name], relax_l2_final=float(r.diag["relax_l2"][-1])))
case.dump("groupC_revised", rows)
case.table("tab_groupC_revised", "lccccc", r"Case & $\alpha$ & $\rho$ & Analytical & Computed & Legacy",
           [f"{r['run_id']} & {r['alpha']:.1f} & {r['rho']:.1f} & {r['analytic']:.5f} & {r['centre_ratio_final']:.5f} & "
            f"{r['legacy_csv_centre_ratio']:.5f}" for r in rows],
           [{k: r[k] for k in ("run_id", "alpha", "rho", "analytic", "centre_ratio_final", "abs_error",
                               "legacy_csv_centre_ratio", "printed")} for r in rows],
           caption="Group C revised: centre retained fraction at tau_f")
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows)}
claims = {"centre ratio equals alpha/(alpha+rho) to six significant figures": all(
    r["abs_error"] / r["analytic"] < 5e-6 for r in rows)}
md = "\n".join(["## Revised equilibrium partition", "",
                md_table(["run_id", "alpha", "rho", "q1", "analytic", "centre_ratio_final", "abs_error",
                          "legacy_csv_centre_ratio", "printed"], rows,
                         {"analytic": "{:.6f}", "centre_ratio_final": "{:.8f}", "abs_error": "{:.2e}",
                          "legacy_csv_centre_ratio": "{:.8f}", "q1": "{:.2f}", "printed": "{:.5f}"}),
                "", "The equilibrium value does not depend on the sign of the q-coupling; only the transient does."])
case.finish(checks, claims, md)
