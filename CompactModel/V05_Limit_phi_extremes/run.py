"""V05 — limits phi -> eps and phi -> 1 - eps. See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                        # noqa: E402

from tsomc import limits as L, reference                                  # noqa: E402
from tsomc.cases import Case, mass_conserved, md_table                    # noqa: E402
from tsomc.params import Model, legacy_steps                              # noqa: E402

case = Case(__file__)
cfg, mc = case.cfg, case.cfg["model"]
N, tf, C = case.p("N"), case.p("tau_final"), case.p("C")
x = (np.arange(N) + 0.5) / N
h = 1.0 / N
s0 = cfg["ic"]["sigma0"]
psi0 = np.exp(-0.5 * ((x - 0.5) / s0) ** 2)
psi0 /= h * psi0.sum()
var0 = float(h * np.sum((x - 0.5) ** 2 * psi0))
dt, steps = legacy_steps(N, tf, C)
heat = L.solve_heat(N, dt, steps, psi0, 1.0)
nrm = lambda f: float(np.sqrt(h * np.sum(f * f)))
rows = []
for branch in ("phi_small", "phi_near_one"):
    for eps in cfg["eps"]:
        phi = eps if branch == "phi_small" else 1 - eps
        model = Model((1 - phi) * mc["sigma"], phi * mc["sigma"], mc["theta"], dtau_micro=mc["dtau_micro"])
        r = case.run(f"{branch}_eps{eps:g}", model, N, None, None, psi0, np.zeros(N), dt=dt, steps=steps,
                     snapshot_times=[dt * steps], diag_log_points=300)
        d = r.diag
        n = d["step"]
        retained_err = float(np.max(np.abs(d["mass_v"] - (1 - model.phi) * (1 - (1 + model.Lambda * dt) ** (-n)))))
        k = int(np.argmin(np.abs(d["tau"] - cfg["common"]["f3_tau"])))
        f3 = float(reference.second_moment_unbounded(model, var0, d["tau"][k]))
        thr = model.tau_micro * (1 - model.theta) * (1 - model.alpha * model.theta) / model.C
        rows.append(case.row(r, branch=branch, eps=eps, retained_mass_err=retained_err,
                             mass_ok=mass_conserved(r.summary, steps),
                             f3_rel_dev=abs(d["second_moment"][k] - f3) / f3,
                             walls_in_sigma=0.5 / math.sqrt(d["second_moment"][k]),
                             positivity_threshold=thr, predicted_V_negative=s0 ** 2 < thr,
                             observed_V_negative=r.summary["global_min_v"] < 0, min_v=r.summary["global_min_v"],
                             variance_final=float(d["second_moment"][-1]),
                             rel_dist_to_heat_D1=nrm(r.profiles[0]["psi"] - heat) / nrm(heat)))
case.dump("limit_phi_extremes", rows)
near = [r for r in rows if r["branch"] == "phi_near_one"]
slope = L.fit_slope([r["eps"] for r in near], [r["rel_dist_to_heat_D1"] for r in near])
cols = ["branch", "eps", "phi", "alpha", "rho", "D_theta", "Lambda_theta", "retained_mass_err", "f3_rel_dev",
        "min_v", "predicted_V_negative", "rel_dist_to_heat_D1"]
case.table("tab_limit_phi_extremes", "llccccc", r"branch & $\varepsilon$ & $\phi$ & retained mass err & F3 dev. & $\min V$ & dist. to heat ($D=1$)",
           [f"{r['branch'].replace('_', ' ')} & {r['eps']:.0e} & {r['phi']:.8f} & {r['retained_mass_err']:.1e} & "
            f"{r['f3_rel_dev']:.1e} & {r['min_v']:.2e} & {r['rel_dist_to_heat_D1']:.2e}" for r in rows],
           [{c: r[c] for c in cols} for r in rows], caption="Limits phi -> 0 and phi -> 1")
L.figure_error_vs_eps(case.dir, f"fig_limit_phi_extremes_{case.profile}",
                      {"$\\phi=1-\\varepsilon$: distance to heat eq. ($D=1$)": ([r["eps"] for r in near],
                                                                               [r["rel_dist_to_heat_D1"] for r in near])},
                      r"$\|\Psi-\Psi_{\mathrm{heat}}\|/\|\Psi_{\mathrm{heat}}\|$", r"$\phi\to 1$: no retention")
acc = cfg["acceptance"]
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
          "mass conserved": all(r["mass_ok"] for r in rows),
          "retained mass equals exact discrete solution": max(r["retained_mass_err"] for r in rows) < 1e-10,
          "early second moment matches F3 (walls >= 5 sigma)": all(r["f3_rel_dev"] < acc["f3_rel"] for r in rows
                                                                   if r["walls_in_sigma"] >= 5),
          "sign of min V predicted by the positivity criterion": all(r["predicted_V_negative"] == r["observed_V_negative"] for r in rows),
          "phi = 1 - eps: distance to heat equation (D = 1) is O(eps)": acc["slope_min"] <= slope <= acc["slope_max"]}
md = "\n".join([f"Slope of the distance to the heat equation (phi -> 1): {slope:.3f}.", "",
                md_table(cols, rows, {c: "{:.3e}" for c in cols if c not in ("branch", "predicted_V_negative")}),
                "", "phi -> 0: the retained fraction tends to 1 and the late diffusivity phi -> 0 (very slow equalisation, "
                "see variance_final); phi -> 1: no retention, Psi follows the heat equation with D = p = 1 - alpha theta -> 1."])
case.finish(checks, None, md)
