"""C08 — discrete mass conservation, sets A1/A2 (Text/08 tab:mass_conservation). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                  # noqa: E402

from tsomc.cases import Case, md_table, sci_tex, sin2               # noqa: E402
from tsomc.params import Model                                      # noqa: E402

EPS = np.finfo(float).eps
case = Case(__file__)
cfg = case.cfg
rows = []
for name, s in cfg["sets"].items():
    model = Model.from_lambda_c(s["alpha"], s["rho"], s["theta"], s["lambda_c"])
    for N in case.p("meshes"):
        x = (np.arange(N) + 0.5) / N
        r = case.run(f"{name}_N{N}", model, N, case.p("tau_final"), case.p("C"), sin2(x), np.zeros(N))
        m0 = r.summary["mass0"]
        final = abs(r.diag["mass"][-1] - m0)
        rows.append(case.row(r, set=name, mass0=m0, final_drift=final, per_step_drift=final / r.steps,
                             max_abs_drift=r.summary["max_abs_mass_drift"],
                             rel_max_drift=r.summary["max_abs_mass_drift"] / m0,
                             per_step_drift_over_eps=final / r.steps / EPS))
case.dump("mass_conservation_revised", rows)

legacy = {(rw["case"], int(rw["n"])): rw for rw in case.legacy_csv("legacy_csv")}
recon = []
for rw in rows:
    rec = {"set": rw["set"], "N": rw["N"], "steps_revised": rw["steps"], "per_step_revised": rw["per_step_drift"],
           "max_revised": rw["max_abs_drift"]}
    L = legacy.get((rw["set"], rw["N"]))
    if L:
        rec.update(legacy_steps=int(L["steps"]), legacy_final=abs(float(L["final_drift"])), legacy_max=float(L["max_abs_drift"]))
    P = cfg["historical"]["printed"].get(rw["set"], {}).get(rw["N"])
    if P:
        rec.update(printed_steps=P[0], printed_per_step=P[1], printed_max=P[2],
                   printed_per_step_equals_max_over_steps=abs(P[1] - P[2] / P[0]) / P[1] < 0.05,
                   printed_steps_match_tau_f_1=P[0] == rw["steps"] if case.profile == "production" else "")
    else:
        rec["printed_row_missing"] = True
    recon.append(rec)
case.dump("reconciliation", recon)

case.table("tab_mass_conservation_sec8_revised", "lrrcc",
           r"Set & $N$ & $N_{\mathrm{steps}}$ & Per-step drift & Max drift",
           [f"{r['set']} & {r['N']} & {r['steps']} & {sci_tex(r['per_step_drift'])} & {sci_tex(r['max_abs_drift'])}"
            for r in rows],
           [{k: r[k] for k in ("set", "N", "steps", "per_step_drift", "max_abs_drift")} for r in rows],
           caption="Per-step drift = |M(tau_f) - M(0)| / N_steps, tau_f = 1")

checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
          "mass_drift_within_steps_x_eps": all(r["max_abs_drift"] <= r["steps"] * EPS * r["mass0"] for r in rows)}
claims = {"per-step drift at or below O(eps_mach)": max(r["per_step_drift_over_eps"] for r in rows) <= 10.0}
bad = [rec for rec in recon if rec.get("printed_per_step_equals_max_over_steps") is False]
md = "\n".join(["## Revised results", "",
                md_table(["set", "N", "steps", "per_step_drift", "max_abs_drift", "per_step_drift_over_eps"], rows,
                         {"per_step_drift": "{:.3e}", "max_abs_drift": "{:.3e}", "per_step_drift_over_eps": "{:.3f}"}),
                "", f"Printed table: {len(bad)} rows whose per-step drift is not max/N_steps "
                "(the printed per-step column is about 1000x too large; audit item C5). "
                "Printed A2 rows N = 32 and 128 are missing; the revised table has all meshes."])
case.finish(checks, claims, md)
