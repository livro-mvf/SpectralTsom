"""V04 — limit q -> small (exact Fickian closure at q = 0). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                        # noqa: E402

from tsomc import limits as L                                             # noqa: E402
from tsomc.cases import EPS, Case, mass_conserved, md_table               # noqa: E402
from tsomc.params import Model                                            # noqa: E402

case = Case(__file__)
cfg, ru, mc = case.cfg, case.cfg["run"], case.cfg["model"]
N, dt = ru["N"], ru["dtau_solver"]
n = round(ru["tau_final"] / dt)
x = (np.arange(N) + 0.5) / N
k, a0 = ru["k"], ru["amplitude"]
sigma = mc["alpha"] + mc["rho"]
rows = []
for side in cfg["sides"]:
    for eps in cfg["eps"]:
        th = (1 + eps) / sigma if side == "plus" else (1 - eps) / sigma
        model = Model(mc["alpha"], mc["rho"], th, dtau_micro=mc["dtau_micro"])
        psi0 = 1 + a0 * np.cos(k * math.pi * x)
        r = case.run(f"{side}_eps{eps:g}", model, N, None, None, psi0, np.zeros(N), dt=dt, steps=n, snapshot_times=[dt * n])
        num = L.mode_amplitude(r.profiles[0]["psi"], x, k)
        heat = L.heat_mode_discrete(model.phi, L.laplacian_eigenvalue(k, N), dt, n, a0)
        d = r.diag
        massv_exact = (1 - model.phi) * (1 - (1 + model.Lambda * dt) ** (-d["step"])) * d["mass"][0]
        rows.append(case.row(r, side=side, eps=eps, p_minus_phi=model.p - model.phi,
                             err_vs_fick_phi=abs(num - heat) / a0,
                             v_identity_gap=r.summary["max_v_identity_gap"],
                             v_identity_gap_times_eps=r.summary["max_v_identity_gap"] * eps,
                             mass_ok=mass_conserved(r.summary, n),
                             retained_mass_err=float(np.max(np.abs(d["mass_v"] - massv_exact))),
                             min_v=r.summary["global_min_v"], cond_operator=L.operator_condition(model, 32, dt)))
case.dump("limit_q_small", rows)
summ = []
for side in cfg["sides"]:
    sub = [r for r in rows if r["side"] == side]
    summ.append({"side": side, "slope_err_vs_fick": L.fit_slope([r["eps"] for r in sub], [r["err_vs_fick_phi"] for r in sub]),
                 "err_eps_1e-2": sub[0]["err_vs_fick_phi"], "err_eps_1e-8": sub[-1]["err_vs_fick_phi"],
                 "max_v_identity_gap": max(r["v_identity_gap"] for r in sub)})
case.dump("slopes", summ)
case.table("tab_limit_q_small", "lcccccc", r"side & $\varepsilon$ & $q$ & error vs Fick($\phi$) & identity gap & retained mass err & cond",
           [f"{r['side']} & {r['eps']:.0e} & {r['q']:.1e} & {r['err_vs_fick_phi']:.2e} & {r['v_identity_gap']:.1e} & "
            f"{r['retained_mass_err']:.1e} & {r['cond_operator']:.1f}" for r in rows],
           [{c: r[c] for c in ("side", "eps", "q", "err_vs_fick_phi", "v_identity_gap", "retained_mass_err", "cond_operator")}
            for r in rows], caption="Limit q -> small")
L.figure_error_vs_eps(case.dir, f"fig_limit_q_small_{case.profile}",
                      {f"q = {'-' if s == 'plus' else '+'}eps: distance to Fick($\\phi$)": (
                          [r["eps"] for r in rows if r["side"] == s], [r["err_vs_fick_phi"] for r in rows if r["side"] == s])
                       for s in cfg["sides"]} |
                      {"identity gap |(p Psi - M)/q - V|": ([r["eps"] for r in rows if r["side"] == "plus"],
                                                            [r["v_identity_gap"] for r in rows if r["side"] == "plus"])},
                      "value", r"$q\to 0$: exact closure $\Psi_\tau=\phi\Psi_{\xi\xi}$",
                      note="identity gap grows like 1/eps: V from the auxiliary equation is used")
acc = cfg["acceptance"]
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
          "mass conserved (steps x eps criterion)": all(r["mass_ok"] for r in rows),
          "retained mass equals exact discrete solution": max(r["retained_mass_err"] for r in rows) < 1e-12,
          "no NaN in V (auxiliary equation stable)": all(math.isfinite(r["min_v"]) for r in rows)}
for s in summ:
    checks[f"q={'-' if s['side'] == 'plus' else '+'}eps: distance to Fick(phi) is O(eps)"] = acc["slope_min"] <= s["slope_err_vs_fick"] <= acc["slope_max"]
md = "\n".join(["## Distance to the exact Fickian closure", "",
                md_table(["side", "slope_err_vs_fick", "err_eps_1e-2", "err_eps_1e-8", "max_v_identity_gap"], summ,
                         {"slope_err_vs_fick": "{:.3f}", "err_eps_1e-2": "{:.2e}", "err_eps_1e-8": "{:.2e}",
                          "max_v_identity_gap": "{:.2e}"}),
                "", "p - phi = -/+ 0.6 eps, so Psi deviates from Fick(phi) by O(eps). The identity gap |(pPsi - M)/q - V| "
                "is round-off amplified by 1/|q|: recovering V from M is ill-conditioned near q = 0, which is why the solver "
                "carries V with its own (auxiliary) equation."])
case.finish(checks, None, md)
