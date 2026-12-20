"""V02 — limit D_theta -> small (alpha = 1 - eps, theta = eps or 1 - eps). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                        # noqa: E402
import sympy as sp                                                        # noqa: E402

from tsomc import limits as L, mms                                        # noqa: E402
from tsomc.cases import Case, md_table, sin2                              # noqa: E402
from tsomc.params import Model                                            # noqa: E402

case = Case(__file__)
cfg = case.cfg
mo = cfg["modes"]
rows = []
for br in cfg["branches"]:
    for eps in cfg["eps"]:
        th = eps if br == "theta0" else 1 - eps
        model = Model(1 - eps, cfg["model"]["rho"], th, dtau_micro=cfg["model"]["dtau_micro"])
        base = {"branch": br, "eps": eps, "theta": th, "D_theta": model.D}
        # (a) single modes
        N = mo["N"]
        x = (np.arange(N) + 0.5) / N
        n = round(mo["tau_final"] / mo["dtau_solver"])
        mode_disc, mode_cont = [], []
        for k in mo["k_list"]:
            psi0 = 1 + mo["amplitude"] * np.cos(k * math.pi * x)
            r = case.run(f"{br}_eps{eps:g}_mode{k}", model, N, None, None, psi0, np.zeros(N), dt=mo["dtau_solver"],
                         steps=n, snapshot_times=[mo["dtau_solver"] * n])
            num = L.mode_amplitude(r.profiles[0]["psi"], x, k)
            a0 = mo["amplitude"]
            disc = L.compact_mode_discrete(model, L.laplacian_eigenvalue(k, N), mo["dtau_solver"], n, a0, model.p * a0)[0]
            cont = L.compact_mode_continuum(model, k, mo["dtau_solver"] * n, a0, model.p * a0)[0]
            mode_disc.append(abs(num - disc) / a0)
            mode_cont.append(abs(num - cont) / a0)
            base[f"mode{k}_err_vs_discrete_exact"] = mode_disc[-1]
            base[f"mode{k}_err_vs_continuum"] = mode_cont[-1]
        base["cond_operator_N32"] = L.operator_condition(model, 32, mo["dtau_solver"])
        # (b) smooth MMS
        fpsi = sp.sympify(cfg["mms"]["fields"]["psi"], locals={"x": mms.x})
        fv = sp.sympify(cfg["mms"]["fields"]["v"], locals={"x": mms.x})
        built = mms.build(model, fpsi, fv, rate=cfg["mms"]["time_rate"])
        errs = []
        for Nm in case.p("mms_meshes"):
            xm = (np.arange(Nm) + 0.5) / Nm
            dtm = case.p("mms_dtau")
            nm = round(case.p("mms_tau") / dtm)
            src = (built["rate"], mms.profile(built["src"]["psi"], xm), mms.profile(built["src"]["m"], xm),
                   mms.profile(built["src"]["v"], xm))
            r = case.run(f"{br}_eps{eps:g}_mms_N{Nm}", model, Nm, None, None, built["exact"]["psi"](xm, 0) + 0 * xm,
                         built["exact"]["v"](xm, 0) + 0 * xm, dt=dtm, steps=nm, snapshot_times=[dtm * nm], sources=src)
            e = r.profiles[0]["psi"] - (built["exact"]["psi"](xm, dtm * nm) + 0 * xm)
            errs.append(float(np.sqrt(np.mean(e * e))))
        base["mms_L2_psi_finest"] = errs[-1]
        base["mms_order_finest"] = math.log2(errs[-2] / errs[-1])
        # (c, d) energy and minima
        Ne = case.p("energy_N")
        xe = (np.arange(Ne) + 0.5) / Ne
        dte = cfg["energy"]["dtau_solver"]
        ne = round(case.p("energy_tau") / dte)
        r = case.run(f"{br}_eps{eps:g}_energy", model, Ne, None, None, sin2(xe), np.zeros(Ne), dt=dte, steps=ne)
        en = r.diag["energy"]
        base.update(energy_ratio_final=float(en[-1] / en[0]), energy_ratio_analytic=2 * model.phi / 3,
                    max_energy_increase_over_F0=r.summary["max_energy_increase"] / en[0],
                    completed=r.summary["stop_reason"] == "completed", min_psi=r.summary["global_min_psi"],
                    min_u=r.summary["global_min_u"], min_v=r.summary["global_min_v"])
        rows.append({**case.row(r), **base})
case.dump("limit_D_small", rows)
acc = cfg["acceptance"]
cols = ["branch", "eps", "theta", "D_theta", "mode16_err_vs_discrete_exact", "mode16_err_vs_continuum",
        "mms_order_finest", "energy_ratio_final", "max_energy_increase_over_F0", "min_v", "cond_operator_N32"]
case.table("tab_limit_D_small", "lcccccccc",
           r"branch & $\varepsilon$ & $\mathcal{D}_\theta$ & mode err (disc.) & mode err (cont.) & MMS order & $\mathcal{F}(\tau_f)/\mathcal{F}(0)$ & $\min V$ & cond",
           [f"{r['branch']} & {r['eps']:.0e} & {r['D_theta']:.2e} & {r['mode16_err_vs_discrete_exact']:.1e} & "
            f"{r['mode16_err_vs_continuum']:.2e} & {r['mms_order_finest']:.3f} & {r['energy_ratio_final']:.8f} & "
            f"{r['min_v']:.2e} & {r['cond_operator_N32']:.1f}" for r in rows],
           [{k: r[k] for k in cols} for r in rows], caption="Limit D_theta -> small")
series = {f"{br}: mode k=16 vs continuum": ([r["eps"] for r in rows if r["branch"] == br],
                                            [r["mode16_err_vs_continuum"] for r in rows if r["branch"] == br])
          for br in cfg["branches"]}
series.update({f"{br}: $\\mathcal{{D}}_\\theta$": ([r["eps"] for r in rows if r["branch"] == br],
                                                  [r["D_theta"] for r in rows if r["branch"] == br]) for br in cfg["branches"]})
L.figure_error_vs_eps(case.dir, f"fig_limit_D_small_{case.profile}", series, "value",
                      r"$\mathcal{D}_\theta\to 0$: $\alpha=1-\varepsilon$",
                      note="mode error stays bounded while D -> 0 (slope 1)")
checks = {"all_runs_completed": all(r["completed"] for r in rows),
          "modes match exact implicit-Euler evolution (all k, all eps)": max(
              max(r[f"mode{k}_err_vs_discrete_exact"] for k in mo["k_list"]) for r in rows) < acc["mode_discrete_tol"],
          # Bounded uniformly in eps and saturating: as D -> 0 high modes become oscillatory (telegraph) and the
          # implicit-Euler error depends on dt*omega, not on eps. (A first criterion "<= 2 x value at eps = 1e-2"
          # was ill-posed because the k = 16 mode is almost fully damped there; replaced on 2026-10-10.)
          "continuum mode error bounded uniformly in eps (< 1e-3, all k)": max(
              max(r[f"mode{k}_err_vs_continuum"] for k in mo["k_list"]) for r in rows) < 1e-3,
          "continuum mode error saturates as eps -> small (eps = 1e-6 vs 1e-8 within 2x)": all(
              0.5 <= next(r[f"mode{k}_err_vs_continuum"] for r in rows if r["branch"] == br and r["eps"] == 1e-6) /
              next(r[f"mode{k}_err_vs_continuum"] for r in rows if r["branch"] == br and r["eps"] == 1e-8) <= 2.0
              for br in cfg["branches"] for k in mo["k_list"]),
          f"MMS spatial order > {acc['mms_min_order']} at every eps": min(r["mms_order_finest"] for r in rows) > acc["mms_min_order"]}
if not case.smoke:
    checks["energy -> (2/3) phi at every eps"] = max(abs(r["energy_ratio_final"] - r["energy_ratio_analytic"]) for r in rows) < acc["energy_tol"]
checks["no energy growth beyond round-off"] = max(r["max_energy_increase_over_F0"] for r in rows) < 1e-12
md = "\n".join(["## Results vs epsilon", "", md_table(cols, rows, {c: "{:.3e}" for c in cols if c not in ("branch",)}),
                "", "D_theta = 1 - alpha C_theta is O(eps) in both branches. Minima of V are reported (positivity is not "
                "required by the continuum model)."])
case.finish(checks, None, md)
