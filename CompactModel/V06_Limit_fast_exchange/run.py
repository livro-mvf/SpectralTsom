"""V06 — fast-exchange limit (dtau_micro -> small, Lambda large). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                        # noqa: E402

from tsomc import limits as L                                             # noqa: E402
from tsomc.cases import Case, mass_conserved, md_table                    # noqa: E402
from tsomc.params import Model                                            # noqa: E402

case = Case(__file__)
cfg, ru, mc = case.cfg, case.cfg["run"], case.cfg["model"]
N, dt = ru["N"], ru["dtau_solver"]
n = round(ru["tau_final"] / dt)
x = (np.arange(N) + 0.5) / N
a0 = ru["amplitude"]
times = [dt * round(n * (j + 1) / ru["snapshots"]) for j in range(ru["snapshots"])]
alpha, rho = (1 - mc["phi"]) * mc["sigma"], mc["phi"] * mc["sigma"]
rows = []
for dtm in cfg["dtau_micro"]:
    model = Model(alpha, rho, mc["theta"], dtau_micro=dtm, beta=mc["beta"])
    psi0 = 1 + a0 * np.cos(math.pi * x)
    r = case.run(f"dtau{dtm:g}", model, N, None, None, psi0, (1 - model.phi) * psi0, dt=dt, steps=n, snapshot_times=times)
    amps = [L.mode_amplitude(p["psi"], x, 1) for p in r.profiles]
    heat = L.heat_mode_discrete(model.phi, L.laplacian_eigenvalue(1, N), dt, n, a0)
    rows.append(case.row(r, eps=dtm, err_vs_fick_phi=abs(amps[-1] - heat) / a0,
                         err_times_Lambda=abs(amps[-1] - heat) / a0 * model.Lambda,
                         amplitude_monotone=all(b < a for a, b in zip([a0] + amps, amps)),
                         mass_ok=mass_conserved(r.summary, n), min_u=r.summary["global_min_u"],
                         min_v=r.summary["global_min_v"], cond_operator=L.operator_condition(model, 32, dt)))
case.dump("limit_fast_exchange", rows)
slope = L.fit_slope([r["eps"] for r in rows], [r["err_vs_fick_phi"] for r in rows])
case.table("tab_limit_fast_exchange", "cccccc", r"$\Delta\tau_{\mathrm{micro}}$ & $\Lambda_\theta$ & $h_{\mathrm{micro}}/L$ & error vs Fick($\phi$) & error$\times\Lambda$ & cond",
           [f"{r['eps']:.0e} & {r['Lambda_theta']:.3g} & {r['h_micro_over_L']:.3g} & {r['err_vs_fick_phi']:.2e} & "
            f"{r['err_times_Lambda']:.3f} & {r['cond_operator']:.3g}" for r in rows],
           [{c: r[c] for c in ("eps", "Lambda_theta", "h_micro_over_L", "err_vs_fick_phi", "err_times_Lambda", "cond_operator")}
            for r in rows], caption="Fast-exchange limit")
L.figure_error_vs_eps(case.dir, f"fig_limit_fast_exchange_{case.profile}",
                      {"distance to Fick($\\phi$)": ([r["eps"] for r in rows], [r["err_vs_fick_phi"] for r in rows])},
                      r"$|\hat\Psi-\hat\Psi_{\mathrm{Fick}(\phi)}|/\hat\Psi_0$",
                      r"fast exchange: $\varepsilon=\Delta\tau_{\mathrm{micro}}$", note="deviation O(1/Lambda)")
acc = cfg["acceptance"]
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
          "mass conserved": all(r["mass_ok"] for r in rows),
          "deviation from Fick(phi) is O(dtau_micro) (slope)": acc["slope_min"] <= slope <= acc["slope_max"],
          "no oscillation (mode amplitude strictly decreasing)": all(r["amplitude_monotone"] for r in rows),
          "operator condition number finite and moderate (< 1e8)": max(r["cond_operator"] for r in rows) < 1e8}
md = "\n".join([f"Fitted slope of the deviation vs dtau_micro: {slope:.3f}.", "",
                md_table(["eps", "Lambda_theta", "h_micro_over_L", "err_vs_fick_phi", "err_times_Lambda", "cond_operator",
                          "amplitude_monotone"], rows,
                         {"eps": "{:.0e}", "Lambda_theta": "{:.4g}", "h_micro_over_L": "{:.3g}", "err_vs_fick_phi": "{:.3e}",
                          "err_times_Lambda": "{:.4f}", "cond_operator": "{:.4g}"}),
                "", "err x Lambda tends to a constant: the Fickian limit is a fast-exchange approximation with an O(1/Lambda) "
                "correction (local equilibrium is not invariant because D_theta != phi)."])
case.finish(checks, None, md)
