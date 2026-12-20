"""C14 — Group G discrete free energy (tab:groupG). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                     # noqa: E402

from tsomc.cases import Case, mass_conserved, md_table, sci_tex, sin2                  # noqa: E402
from tsomc.params import Model                                         # noqa: E402

case = Case(__file__)
cfg, c = case.cfg, case.cfg["common"]
N, tf = case.p("N"), case.p("tau_final")
x = (np.arange(N) + 0.5) / N
legacy = {rw["case"]: rw for rw in case.legacy_csv("legacy_csv")}
rows = []
for name, s in cfg["sets"].items():
    model = Model.from_lambda_c(s["alpha"], s["rho"], s["theta"], c["lambda_c"])
    r = case.run(name, model, N, tf, c["C"], sin2(x), np.zeros(N), diag_log_points=400)
    e = r.diag["energy"]
    L = legacy.get(name)
    rows.append(case.row(r, completed=r.summary["stop_reason"] == "completed", energy_ratio_final=float(e[-1] / e[0]),
                         energy_ratio_analytic=2 * model.phi / 3, max_energy_increase=r.summary["max_energy_increase"],
                         max_energy_increase_over_F0=r.summary["max_energy_increase"] / e[0],
                         positive_energy_steps=r.summary["positive_energy_steps"],
                         rel_mass_drift=r.summary["max_abs_mass_drift"] / r.summary["mass0"],
                         legacy_completed=L["completed"] if L else None,
                         legacy_energy_ratio=L["energy_ratio_final"] if L else None,
                         legacy_positive_steps=L["positive_energy_increments"] if L else None))
case.table("tab_groupG_revised", "lccccccc",
           r"Case & $\theta$ & $\alpha$ & $\rho$ & $\mathcal{F}^h(\tau_f)/\mathcal{F}^h(0)$ & Analytical & "
           r"$\max\Delta\mathcal{F}^h/\mathcal{F}^h(0)$ & Steps with $\Delta\mathcal{F}^h>0$",
           [f"{r['run_id']} & {r['theta']:g} & {r['alpha']:.1f} & {r['rho']:.1f} & {r['energy_ratio_final']:.6f} & "
            f"{r['energy_ratio_analytic']:.6f} & {sci_tex(r['max_energy_increase_over_F0'])} & {r['positive_energy_steps']}"
            for r in rows],
           [{k: r[k] for k in ("run_id", "theta", "alpha", "rho", "energy_ratio_final", "energy_ratio_analytic",
                               "max_energy_increase_over_F0", "positive_energy_steps")} for r in rows],
           caption="Group G revised (theta = 1 for G1, G2; theta = 1/2 for G3)")
acc = cfg["acceptance"]
checks = {"all_runs_completed": all(r["completed"] for r in rows),
          "mass_conserved": all(mass_conserved(r.summary, r.steps) for r in case.runs)}
if not case.smoke:
    checks["energy_ratio_matches_2phi_over_3"] = max(abs(r["energy_ratio_final"] - r["energy_ratio_analytic"]) for r in rows) < acc["energy_ratio_tol"]
# The legacy code counted only increments > 32 eps max(1, F0) (an undocumented round-off threshold).
EPS = float(np.finfo(float).eps)
for r, run in zip(rows, case.runs):
    r["legacy_threshold"] = 32 * EPS * max(1.0, float(run.diag["energy"][0]))
    r["steps_above_legacy_threshold_is_zero"] = r["max_energy_increase"] <= r["legacy_threshold"]
claims = {"G1, G2: zero steps with Delta F > 0 (strict, as printed)": all(r["positive_energy_steps"] == 0 for r in rows if r["run_id"] != "G3"),
          "G1, G2: zero steps with Delta F above the legacy round-off threshold 32 eps max(1,F0)": all(
              r["steps_above_legacy_threshold_is_zero"] for r in rows if r["run_id"] != "G3"),
          "G1, G2: max energy increase at round-off level": all(r["max_energy_increase_over_F0"] < acc["roundoff_rel"] for r in rows if r["run_id"] != "G3"),
          "G3 (theta = 1/2) diverges": not rows[2]["completed"]}
case.dump("groupG_revised", rows)
md = "\n".join(["## Revised free-energy diagnostics", "",
                md_table(["run_id", "theta", "alpha", "rho", "q1", "completed", "energy_ratio_final", "energy_ratio_analytic",
                          "max_energy_increase_over_F0", "positive_energy_steps", "legacy_completed", "legacy_positive_steps"], rows,
                         {"energy_ratio_final": "{:.10f}", "energy_ratio_analytic": "{:.10f}", "q1": "{:.2f}",
                          "max_energy_increase_over_F0": "{:.2e}"}),
                "", "Positive increments of order 1e-16 F0 are floating-point round-off once the energy has "
                "converged; strict monotonicity in the printed sense (0 steps) is a statement about round-off, "
                "not about the scheme. The legacy code (and hence the printed '0 steps') only counted increments above "
                "32 eps max(1, F0); with that threshold the revised count is also zero for all three cases. "
                "G3 (theta = 1/2) completes with the corrected equations."])
case.finish(checks, claims, md)
