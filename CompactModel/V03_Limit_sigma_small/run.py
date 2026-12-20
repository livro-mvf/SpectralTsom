"""V03 — weak-exchange limit (protocol A: no exchange; protocol B: classical MIM). See README.md.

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
cfg = case.cfg
N, tf, C = case.p("N"), case.p("tau_final"), case.p("C")
x = (np.arange(N) + 0.5) / N
h = 1.0 / N
psi0 = np.exp(-0.5 * ((x - 0.5) / cfg["ic"]["sigma0"]) ** 2)
psi0 /= h * psi0.sum()
v0 = cfg["ic"]["v_fraction"] * psi0
u0 = psi0 - v0
dt, steps = legacy_steps(N, tf, C)
phi = cfg["phi"]
nrm = lambda f: float(np.sqrt(h * np.sum(f * f)))

# Limit references (same scheme).
uA = L.solve_heat(N, dt, steps, u0, 1.0)
refA = {"psi": uA + v0, "v": v0}
lam = cfg["protocol_B"]["Lambda"]
uB, vB = L.solve_mim(N, dt, steps, u0, v0, (1 - phi) * lam, phi * lam)
refB = {"psi": uB + vB, "v": vB}

rows = []
for prot, ref in (("A", refA), ("B", refB)):
    for th_spec in cfg["thetas"]:
        for eps in cfg["eps"]:
            th = eps if th_spec == "eps" else (1 - eps if th_spec == "1-eps" else float(th_spec))
            a, r_ = (1 - phi) * eps, phi * eps
            model = (Model(a, r_, th, dtau_micro=cfg["protocol_A"]["dtau_micro"]) if prot == "A"
                     else Model(a, r_, th, lam=lam))
            rid = f"{prot}_theta{th_spec}_eps{eps:g}"
            r = case.run(rid, model, N, None, None, psi0, v0, dt=dt, steps=steps, snapshot_times=[dt * steps])
            pr = r.profiles[0]
            rows.append(case.row(r, protocol=prot, theta_spec=str(th_spec), eps=eps,
                                 rel_err_psi=nrm(pr["psi"] - ref["psi"]) / nrm(ref["psi"]),
                                 rel_err_v=nrm(pr["v"] - ref["v"]) / nrm(ref["v"]),
                                 rel_err_u=nrm(pr["u"] - (ref["psi"] - ref["v"])) / nrm(ref["psi"] - ref["v"])))
case.dump("limit_sigma_small", rows)

summ, series = [], {}
for prot in ("A", "B"):
    for th_spec in cfg["thetas"]:
        sub = [r for r in rows if r["protocol"] == prot and r["theta_spec"] == str(th_spec)]
        e = [r["eps"] for r in sub]
        for f in ("psi", "v", "u"):
            err = [r[f"rel_err_{f}"] for r in sub]
            summ.append({"protocol": prot, "theta": str(th_spec), "field": f, "slope": L.fit_slope(e, err),
                         "err_eps_1e-2": err[0], "err_eps_min": err[-1],
                         "monotone": all(b <= a * 1.0001 for a, b in zip(err, err[1:]))})
        series[f"{prot}: $\\theta$={th_spec}"] = (e, [r["rel_err_psi"] for r in sub])
case.dump("slopes", summ)
case.table("tab_limit_sigma_small", "lllccc", r"Protocol & $\theta$ & field & slope & error ($\varepsilon=10^{-2}$) & error ($\varepsilon=10^{-8}$)",
           [f"{s['protocol']} & {s['theta']} & {s['field']} & {s['slope']:.3f} & {s['err_eps_1e-2']:.2e} & {s['err_eps_min']:.2e}"
            for s in summ], summ, caption="Relative L2 distance to the limit model vs epsilon")
tcol = {"eps": "#2a78d6", "0.5": "#eb6834", "1-eps": "#1baf7a"}
styles = {lab: dict(color=tcol[lab.split("=")[1]], ls="-" if lab.startswith("A") else "--",
                    marker="o" if lab.startswith("A") else "s") for lab in series}
L.figure_error_vs_eps(case.dir, f"fig_limit_sigma_small_{case.profile}", series,
                      r"$\|\Psi-\Psi_{\mathrm{lim}}\|/\|\Psi_{\mathrm{lim}}\|$",
                      r"$\sigma\to\varepsilon$: A no exchange, B MIM", note="same discretisation for TSOM and limit", styles=styles)
acc = cfg["acceptance"]
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows)}
for s in summ:
    checks[f"{s['protocol']} theta={s['theta']} {s['field']}: slope in [{acc['slope_min']}, {acc['slope_max']}] and monotone"] = \
        acc["slope_min"] <= s["slope"] <= acc["slope_max"] and s["monotone"]
md = "\n".join(["## Distance to the limit model", "",
                md_table(["protocol", "theta", "field", "slope", "err_eps_1e-2", "err_eps_min", "monotone"], summ,
                         {"slope": "{:.3f}", "err_eps_1e-2": "{:.2e}", "err_eps_min": "{:.2e}"}),
                "", "Protocol B shows that the TSOM tends to the classical mobile-immobile model with first-order "
                "exchange (Lc = (1 - phi) Lambda, Lr = phi Lambda) when the discrete exchange fractions vanish at fixed "
                "exchange rate."])
case.finish(checks, None, md)
