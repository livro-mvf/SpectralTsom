"""V01 — MMS with active boundary flux (Robin, Neumann, Dirichlet on M). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                       # noqa: E402
import sympy as sp                                                       # noqa: E402

from tsomc import mms, plotting as P                                     # noqa: E402
from tsomc.cases import EPS, Case, md_table                              # noqa: E402
from tsomc.params import Model                                           # noqa: E402

case = Case(__file__)
cfg = case.cfg
prof = cfg["profiles"][case.profile]
fpsi = sp.sympify(cfg["manufactured"]["psi"], locals={"x": mms.x})
fv = sp.sympify(cfg["manufactured"]["v"], locals={"x": mms.x})
rate = cfg["manufactured"]["time_rate"]
mc = cfg["model"]


def boundary_data(model, spec):
    fM = model.p * fpsi - model.q * fv
    out = {}
    for side, xb in (("west", 0), ("east", 1)):
        a, b = spec[side]["a"], spec[side]["b"]
        g0 = float(a * fM.subs(mms.x, xb) + b * sp.diff(fM, mms.x).subs(mms.x, xb))
        out[side] = {"a": a, "b": b, "gamma": g0, "gamma_rate": float(rate)}
    return out, float(sp.diff(fM, mms.x).subs(mms.x, 0)), float(sp.diff(fM, mms.x).subs(mms.x, 1))


def errors(r, built, tf, pr=None):
    x = r.x
    ex = built["exact"]
    pr = pr or r.profiles[0]
    ePsi = pr["psi"] - (ex["psi"](x, tf) + 0 * x)
    eV = pr["v"] - (ex["v"](x, tf) + 0 * x)
    eU = pr["u"] - (ex["psi"](x, tf) - ex["v"](x, tf))
    l2 = lambda e: float(np.sqrt(np.sum(e * e) / len(e)))
    return {"L2_psi": l2(ePsi), "L2_v": l2(eV), "L2_u": l2(eU)}


rows, studies = [], {}
for th in cfg["thetas"]:
    model = Model(mc["alpha"], mc["rho"], th, dtau_micro=mc["dtau_micro"])
    built = mms.build(model, fpsi, fv, rate=rate)
    for bname, spec in cfg["boundaries"].items():
        bc, dMw, dMe = boundary_data(model, spec)
        for study, meshes, dts, tf in (
                ("space", prof["space"]["meshes"], [prof["space"]["dtau_solver"]] * len(prof["space"]["meshes"]),
                 prof["space"]["tau_final"]),
                ("time", [prof["time"]["N"]] * len(prof["time"]["dtau_list"]), prof["time"]["dtau_list"],
                 prof["time"]["tau_final"])):
            series = []
            for N, dt in zip(meshes, dts):
                x = (np.arange(N) + 0.5) / N
                steps = round(tf / dt)
                src = (rate, mms.profile(built["src"]["psi"], x), mms.profile(built["src"]["m"], x),
                       mms.profile(built["src"]["v"], x))
                rid = f"th{th:g}_{bname}_{study}_N{N}_dt{dt:g}"
                r = case.run(rid, model, N, None, None, built["exact"]["psi"](x, 0.0) + 0 * x,
                             built["exact"]["v"](x, 0.0) + 0 * x, dt=dt, steps=steps, snapshot_times=[dt * steps],
                             boundary=bc, sources=src)
                e = errors(r, built, dt * steps)
                if study == "space":
                    # Richardson extrapolation in time: 2 u(dt/2) - u(dt) removes the O(dt) error, so the spatial
                    # study measures the spatial error only (the first production run was limited by a temporal
                    # floor of ~7e-9 at dt = 1e-7; see config.yaml).
                    r2 = case.run(rid + "_half", model, N, None, None, built["exact"]["psi"](x, 0.0) + 0 * x,
                                  built["exact"]["v"](x, 0.0) + 0 * x, dt=dt / 2, steps=2 * steps,
                                  snapshot_times=[dt * steps], boundary=bc, sources=src)
                    pr1, pr2 = r.profiles[0], r2.profiles[0]
                    rich = {f: 2 * pr2[f] - pr1[f] for f in ("psi", "v", "u")}
                    e = {**{f"raw_{k}": v for k, v in e.items()}, **errors(r, built, dt * steps, rich)}
                s = r.summary
                scale = 1.0 + abs(s["boundary_flux_integral"]) + abs(s["source_mass_integral"]) + abs(s["mass0"])
                row = case.row(r, bc=bname, study=study, Mx_west_exact_tau0=dMw, Mx_east_exact_tau0=dMe,
                               mass_balance_residual=s["max_mass_balance_residual"],
                               mass_balance_ok=s["max_mass_balance_residual"] <= (steps + N) * (1 + 4 * dt * N * N) * EPS * scale * 10, **e)
                rows.append(row)
                series.append(row)
            for i, rw in enumerate(series):
                for f in ("psi", "u", "v"):
                    if i:
                        ratio = (series[i - 1]["h"] / rw["h"]) if study == "space" else \
                            (series[i - 1]["dtau_solver"] / rw["dtau_solver"])
                        rw[f"order_{f}"] = math.log(series[i - 1][f"L2_{f}"] / rw[f"L2_{f}"]) / math.log(ratio)
                    else:
                        rw[f"order_{f}"] = float("nan")
            studies[(th, bname, study)] = series
case.dump("mms_boundary_flux", rows)

summary = []
for (th, bname, study), s in studies.items():
    summary.append({"theta": th, "bc": bname, "study": study, "finest_L2_psi": s[-1]["L2_psi"],
                    "order_psi": s[-1]["order_psi"], "order_u": s[-1]["order_u"], "order_v": s[-1]["order_v"],
                    "max_mass_balance_residual": max(r["mass_balance_residual"] for r in s)})
case.table("tab_mms_boundary_flux", "lllcccc", r"$\theta$ & contorno & estudo & $\|e_\Psi\|_{L^2}$ & $p_\Psi$ & $p_U$ & $p_V$",
           [f"{r['theta']:g} & {r['bc']} & {r['study']} & {r['finest_L2_psi']:.3e} & {r['order_psi']:.3f} & "
            f"{r['order_u']:.3f} & {r['order_v']:.3f}" for r in summary], summary,
           caption="Finest-pair observed orders (space: h, time: dtau)")

# Figure: theta = 0.5, three boundary conditions, space and time panels.
P.setup()
fig, axs = P.plt.subplots(1, 2, figsize=(7.2, 3.0))
for j, study in enumerate(("space", "time")):
    ax = axs[j]
    for i, bname in enumerate(cfg["boundaries"]):
        s = studies[(0.5, bname, study)]
        xv = [r["N"] for r in s] if study == "space" else [r["dtau_solver"] for r in s]
        ax.loglog(xv, [r["L2_psi"] for r in s], color=P.CATEGORICAL[i] if i < 2 else "#1baf7a",
                  marker=["o", "s", "^"][i], mfc="white", label=bname)
    xs = np.array([xv[0], xv[-1]], float)
    y0 = s[0]["L2_psi"]
    ax.loglog(xs, y0 * (xs / xs[0]) ** (-2 if study == "space" else 1), color=P.INK2, ls="--", lw=0.8,
              label="slope " + ("-2" if study == "space" else "1"))
    ax.set_xlabel(r"$N$" if study == "space" else r"$\delta\tau_{\mathrm{solver}}$")
    ax.set_ylabel(r"$\|\Psi_h-\Psi_{\mathrm{mms}}\|_{L^2}$")
    ax.legend(fontsize=6.5)
    P.panel_label(ax, f"({'ab'[j]}) {'spatial' if study == 'space' else 'temporal'} convergence, $\\theta=0.5$")
fig.tight_layout()
P.save(fig, case.dir / "figures", f"fig_mms_boundary_flux_{case.profile}")

acc = cfg["acceptance"]
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
          "discrete_mass_balance_closes_with_boundary_fluxes": all(r["mass_balance_ok"] for r in rows)}
for (th, bname, study), s in studies.items():
    lim = acc["min_space_order"] if study == "space" else acc["min_time_order"]
    checks[f"theta={th:g} {bname} {study}: orders > {lim}"] = min(s[-1][f"order_{f}"] for f in ("psi", "u", "v")) > lim
md = "\n".join(["## Finest-pair orders", "",
                md_table(["theta", "bc", "study", "finest_L2_psi", "order_psi", "order_u", "order_v",
                          "max_mass_balance_residual"], summary,
                         {"theta": "{:g}", "finest_L2_psi": "{:.3e}", "order_psi": "{:.3f}", "order_u": "{:.3f}",
                          "order_v": "{:.3f}", "max_mass_balance_residual": "{:.2e}"}),
                "", "Mass balance: mass(tau) - mass(0) = int dt (F_east - F_west) + int dt h sum S_Psi, "
                "checked at every step against (N_steps + N) * cond * eps * scale * 10, with cond = 1 + 4 dtau/h^2 the condition number of the implicit diffusion operator (round-off of the LU solve and of the N-term sums, accumulated over steps). An inconsistent flux closure would leave a residual of truncation size (>= 1e-6)."])
case.finish(checks, None, md)
