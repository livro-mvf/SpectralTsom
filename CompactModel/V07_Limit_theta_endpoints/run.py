"""V07 — continuity at theta -> 0 and theta -> 1. See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                        # noqa: E402

from tsomc import limits as L                                             # noqa: E402
from tsomc.cases import Case, md_table                                    # noqa: E402
from tsomc.params import Model, legacy_steps                              # noqa: E402

case = Case(__file__)
cfg, mc = case.cfg, case.cfg["model"]
N, tf, C = case.p("N"), case.p("tau_final"), case.p("C")
x = (np.arange(N) + 0.5) / N
h = 1.0 / N
psi0 = np.exp(-0.5 * ((x - 0.5) / cfg["ic"]["sigma0"]) ** 2)
psi0 /= h * psi0.sum()
dt, steps = legacy_steps(N, tf, C)
nrm = lambda f: float(np.sqrt(h * np.sum(f * f)))
tr = cfg["theta_ref"]
ref = {}
for end, th in (("theta0", tr), ("theta1", 1 - tr)):
    m = Model(mc["alpha"], mc["rho"], th, dtau_micro=mc["dtau_micro"])
    ref[end] = (m, case.run(f"ref_{end}", m, N, None, None, psi0, np.zeros(N), dt=dt, steps=steps,
                            snapshot_times=[dt * steps]).profiles[0])
rows = []
for end in ("theta0", "theta1"):
    mref, pref = ref[end]
    for eps in cfg["eps"]:
        th = eps if end == "theta0" else 1 - eps
        m = Model(mc["alpha"], mc["rho"], th, dtau_micro=mc["dtau_micro"])
        r = case.run(f"{end}_eps{eps:g}", m, N, None, None, psi0, np.zeros(N), dt=dt, steps=steps, snapshot_times=[dt * steps])
        pr = r.profiles[0]
        rows.append(case.row(r, end=end, eps=eps, dC=abs(m.C - mref.C), dD=abs(m.D - mref.D),
                             dLambda=abs(m.Lambda - mref.Lambda) / mref.Lambda, R_theta=m.R,
                             rel_diff_psi=nrm(pr["psi"] - pref["psi"]) / nrm(pref["psi"]),
                             rel_diff_u=nrm(pr["u"] - pref["u"]) / nrm(pref["u"]),
                             rel_diff_v=nrm(pr["v"] - pref["v"]) / max(nrm(pref["v"]), 1e-300)))
case.dump("limit_theta_endpoints", rows)
summ = []
for end in ("theta0", "theta1"):
    sub = [r for r in rows if r["end"] == end]
    for f in ("psi", "u", "v"):
        summ.append({"end": end, "field": f, "slope": L.fit_slope([r["eps"] for r in sub], [r[f"rel_diff_{f}"] for r in sub]),
                     "diff_eps_1e-2": sub[0][f"rel_diff_{f}"], "diff_eps_1e-8": sub[-1][f"rel_diff_{f}"]})
case.dump("slopes", summ)
case.table("tab_limit_theta_endpoints", "llccc", r"end & field & slope & diff. ($\varepsilon=10^{-2}$) & diff. ($\varepsilon=10^{-8}$)",
           [f"{s['end']} & {s['field']} & {s['slope']:.3f} & {s['diff_eps_1e-2']:.2e} & {s['diff_eps_1e-8']:.2e}" for s in summ],
           summ, caption="Continuity at the endpoint orderings")
L.figure_error_vs_eps(case.dir, f"fig_limit_theta_endpoints_{case.profile}",
                      {f"{end}: {f}": ([r["eps"] for r in rows if r["end"] == end], [r[f"rel_diff_{f}"] for r in rows if r["end"] == end])
                       for end in ("theta0", "theta1") for f in ("psi", "v")},
                      "relative difference to the endpoint", r"$\theta\to 0$ and $\theta\to 1$")
acc = cfg["acceptance"]
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows)}
for s in summ:
    checks[f"{s['end']} {s['field']}: difference O(eps)"] = acc["slope_min"] <= s["slope"] <= acc["slope_max"]
md = "\n".join(["## Continuity at the endpoints", "",
                md_table(["end", "field", "slope", "diff_eps_1e-2", "diff_eps_1e-8"], summ,
                         {"slope": "{:.3f}", "diff_eps_1e-2": "{:.2e}", "diff_eps_1e-8": "{:.2e}"}),
                "", "No special-case code path exists for the endpoint orderings: Model A (theta -> 0) and Model B "
                "(theta -> 1, R_theta -> 0, V loses its spatial term) are reached continuously."])
case.finish(checks, None, md)
