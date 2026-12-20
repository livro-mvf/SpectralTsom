"""C09 — Group E second moment (tab:groupE). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                         # noqa: E402

from tsomc import reference                                                # noqa: E402
from tsomc.cases import Case, gaussian, md_table, variance                 # noqa: E402
from tsomc.params import Model                                             # noqa: E402

case = Case(__file__)
cfg, c = case.cfg, case.cfg["common"]
N = case.p("N")
x = (np.arange(N) + 0.5) / N
legacy = {}
for rw in case.legacy_csv("legacy_csv"):
    legacy[rw["case"]] = rw            # last row per case = final time
rows = []
for name, a in cfg["alphas"].items():
    model = Model.from_lambda_c(a, c["rho"], c["theta"], c["lambda_c"])
    psi0 = gaussian(x, c["sigma0"])
    r = case.run(name, model, N, c["tau_final"], c["C"], psi0, np.zeros(N), snapshot_times=[c["tau_final"]],
                 diag_log_points=300)
    tf = r.tau_final
    var = variance(x, r.profiles[0]["psi"], r.h)
    var0 = variance(x, psi0, r.h)
    ident = float(reference.second_moment_unbounded(model, var0, tf))
    fick_1ma = c["sigma0"] ** 2 + 2 * (1 - a) * tf
    fick_phi = c["sigma0"] ** 2 + 2 * model.phi * tf
    t = r.diag["tau"]
    s2 = r.diag["second_moment"]
    rate_end = float(0.5 * (s2[-1] - s2[-2]) / (t[-1] - t[-2]))
    rate_pred = model.phi + (model.p - model.phi) * np.exp(-model.Lambda * tf)
    L = legacy.get(name)
    rows.append(case.row(r, variance_final=var, variance_initial_discrete=var0, fick_1ma=fick_1ma,
                         rel_dev_vs_fick_1ma=(var - fick_1ma) / fick_1ma, fick_phi=fick_phi,
                         rel_dev_vs_fick_phi=(var - fick_phi) / fick_phi, identity_F3=ident,
                         rel_dev_vs_F3=(var - ident) / ident, half_dsigma2_dtau_end=rate_end,
                         half_dsigma2_dtau_F3=float(rate_pred), Lambda_tau_f=model.Lambda * tf,
                         printed=cfg["historical"]["printed"][name],
                         legacy_csv_variance=float(L["variance"]) if L else None,
                         rel_diff_vs_legacy=(var - float(L["variance"])) / float(L["variance"]) if L else None,
                         min_u_all_steps=r.summary["global_min_u"]))
case.dump("groupE_revised", rows)
case.table("tab_groupE_revised", "lcccccccc",
           r"Case & $\alpha$ & $\phi$ & $\Lambda\tau_f$ & $\sigma^2(\tau_f)$ & Fick $1-\alpha$ & Identity (F3) & Fick $\phi$ & Legacy",
           [f"{r['run_id']} & {r['alpha']:.1f} & {r['phi']:.3f} & {r['Lambda_tau_f']:.3f} & {r['variance_final']:.5e} & "
            f"{r['fick_1ma']:.5e} & {r['identity_F3']:.5e} & {r['fick_phi']:.5e} & {r['legacy_csv_variance']:.5e}"
            for r in rows],
           [{k: r[k] for k in ("run_id", "alpha", "rho", "phi", "Lambda_theta", "variance_final", "fick_1ma",
                               "identity_F3", "fick_phi", "legacy_csv_variance", "printed")} for r in rows],
           caption="Group E revised: second moment at tau_f = 1e-2")
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
          "variance_matches_identity_F3": max(abs(r["rel_dev_vs_F3"]) for r in rows) < cfg["acceptance"]["identity_F3_rel"]}
claims = {"agreement within 0.5% of sigma0^2 + 2(1-alpha) tau_f": max(abs(r["rel_dev_vs_fick_1ma"]) for r in rows) < 5e-3,
          "Psi spreads with D_eff = 1 - alpha independently of rho and exchange (rate at tau_f within 1% of 1-alpha)":
              all(abs(r["half_dsigma2_dtau_end"] - (1 - r["alpha"])) / (1 - r["alpha"]) < 1e-2 for r in rows)}
md = "\n".join(["## Revised second moment", "",
                md_table(["run_id", "alpha", "phi", "Lambda_tau_f", "variance_final", "fick_1ma", "identity_F3",
                          "rel_dev_vs_F3", "legacy_csv_variance", "half_dsigma2_dtau_end", "half_dsigma2_dtau_F3"], rows,
                         {k: "{:.5e}" for k in ("variance_final", "fick_1ma", "identity_F3", "legacy_csv_variance")} |
                         {"phi": "{:.3f}", "Lambda_tau_f": "{:.3f}", "rel_dev_vs_F3": "{:.2e}",
                          "half_dsigma2_dtau_end": "{:.4f}", "half_dsigma2_dtau_F3": "{:.4f}"}), "",
                "Interpretation: the instantaneous spreading rate (1/2) d sigma^2/d tau starts at p = 1 - alpha "
                "(V0 = 0) and relaxes towards phi on the time scale 1/Lambda (identity F3). With Lambda tau_f <= 0.2 "
                "the pulse is still in the early regime, which is why the variance stays close to the 1 - alpha "
                "reference; 1 - alpha is not an effective diffusivity of the model. Small residual deviations "
                "from F3 come from the walls (sigma(tau_f) ~ 0.14)."])
case.finish(checks, claims, md)
