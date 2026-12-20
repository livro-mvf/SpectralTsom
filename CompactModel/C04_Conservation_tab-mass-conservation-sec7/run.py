"""C04 — discrete mass conservation (Text/07 tab:mass_conservation). See README.md.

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
cfg, mc = case.cfg, case.cfg["model"]
rows = []
for regime, lc in cfg["regimes"].items():
    model = Model.from_lambda_c(mc["alpha"], mc["rho"], mc["theta"], lc, beta=mc["beta"])
    for N in case.p("meshes"):
        x = (np.arange(N) + 0.5) / N
        psi0 = sin2(x)
        r = case.run(f"{regime}_N{N}", model, N, case.p("tau_final"), case.p("C"), psi0, (1 - model.phi) * psi0)
        m0 = r.summary["mass0"]
        final = abs(r.diag["mass"][-1] - m0)
        prof_v = None
        rows.append(case.row(r, regime=regime, mass0=m0, final_drift=final, per_step_drift=final / r.steps,
                             max_abs_drift=r.summary["max_abs_mass_drift"],
                             rel_max_drift=r.summary["max_abs_mass_drift"] / m0,
                             per_step_drift_over_eps=final / r.steps / EPS,
                             final_relax_l2=r.diag["relax_l2"][-1], initial_relax_l2=r.diag["relax_l2"][0]))
case.dump("mass_conservation_revised", rows)

legacy = {(rw["case"].split("_")[1], int(rw["n"])): rw for rw in case.legacy_csv("legacy_csv")}
recon = []
for rw in rows:
    rec = {"regime": rw["regime"], "N": rw["N"], "steps": rw["steps"], "per_step_revised": rw["per_step_drift"],
           "max_revised": rw["max_abs_drift"]}
    L = legacy.get((rw["regime"], rw["N"]))
    if L:
        rec.update(legacy_steps=int(L["steps"]), legacy_final=abs(float(L["final_drift"])),
                   legacy_max=float(L["max_abs_drift"]), legacy_lambda_r=float(L["lambda_r"]))
    pf = cfg["historical"]["printed_fast"].get(rw["N"]) if rw["regime"] == "fast" else None
    if pf:
        rec.update(printed_steps=pf[0], printed_per_step=pf[1], printed_max=pf[2],
                   printed_per_step_consistent=abs(pf[1] - pf[2] / pf[0]) / pf[1] < 0.05)
    recon.append(rec)
case.dump("reconciliation", recon)

case.table("tab_mass_conservation_sec7_revised", "llrrcc",
           r"Regime & $\Lambda_c$ & $N$ & $N_{\mathrm{steps}}$ & Per-step drift & Max drift",
           [f"{r['regime']} & {r['Lambda_c']:g} & {r['N']} & {r['steps']} & {sci_tex(r['per_step_drift'])} & "
            f"{sci_tex(r['max_abs_drift'])}" for r in rows],
           [{k: r[k] for k in ("regime", "Lambda_c", "Lambda_r", "N", "steps", "per_step_drift", "max_abs_drift")}
            for r in rows], caption="Per-step drift = |M(tau_f) - M(0)| / N_steps")

checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
          "mass_drift_within_steps_x_eps": all(r["max_abs_drift"] <= r["steps"] * EPS * r["mass0"] for r in rows)}
claims = {"per-step drift at most 0.3 eps_mach": max(r["per_step_drift_over_eps"] for r in rows) <= 0.3,
          "max drift grows with N (more steps)": all(
              a["max_abs_drift"] <= b["max_abs_drift"] for reg in cfg["regimes"]
              for a, b in zip([r for r in rows if r["regime"] == reg], [r for r in rows if r["regime"] == reg][1:]))}
md = "\n".join(["## Revised results", "",
                md_table(["regime", "Lambda_c", "Lambda_r", "N", "steps", "per_step_drift", "max_abs_drift",
                          "per_step_drift_over_eps"], rows,
                         {"per_step_drift": "{:.3e}", "max_abs_drift": "{:.3e}", "per_step_drift_over_eps": "{:.3f}",
                          "Lambda_r": "{:.3g}"}), "",
                "Note: the initial state is at the *pointwise* equilibrium partition but Psi is non-uniform, so "
                "M = phi Psi is not invariant (D_theta != phi, review F5): ||M - phi Psi|| grows from 0 and decays "
                "again (columns initial_relax_l2/final_relax_l2 in the data CSV). The text's claim that this IC "
                "\"removes any transient exchange source\" does not hold.",
                "", "Printed-table consistency (fast regime): see data/reconciliation_*.csv, column "
                "printed_per_step_consistent (per-step = max/N_steps within 5%)."])
case.finish(checks, claims, md)
