"""C05 — stability for theta != 1. See README.md.

    python3 run.py [--profile smoke|production] [--resume]

Parts: (A) spectral analysis of the semi-discrete operators (derived -q vs legacy +q),
(B) revised runs for theta in {0, 1/4, 1/2, 3/4, 1}, (C) legacy +q reproduction of the
reported divergence (independent Python solver), (D) figure.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                       # noqa: E402

from tsomc import plotting as P                                          # noqa: E402
from tsomc import reference                                              # noqa: E402
from tsomc.cases import Case, mass_conserved, md_table, sci_tex, sin2                    # noqa: E402
from tsomc.params import Model, legacy_steps                             # noqa: E402

case = Case(__file__)
cfg, mc = case.cfg, case.cfg["model"]
N, tf, C = case.p("N"), case.p("tau_final"), case.p("C")
h = 1.0 / N
x = (np.arange(N) + 0.5) * h


def symbol_max_re(model, sign, mu):
    """Largest real part of the (Psi,V) semi-discrete symbol over Laplacian eigenvalues mu (>0)."""
    p, q, R, lc, lam = model.p, model.q, model.R, model.Lambda_c, model.Lambda
    worst = -np.inf
    for m in mu:
        A = np.array([[-m * p, -m * sign * q], [lc - m * R * p, -lam + m * R * q]])
        worst = max(worst, np.linalg.eigvals(A).real.max())
    return float(worst)


# ---------------------------------------------------------------- (A) spectral
mu = (4.0 / h ** 2) * np.sin(np.arange(1, N) * np.pi / (2 * N)) ** 2         # Neumann FV Laplacian, m >= 1
spec = []
for th in np.linspace(0, 1, cfg["spectral"]["theta_grid_points"]):
    m_rev = Model(mc["alpha"], mc["rho"], float(th), dtau_micro=mc["dtau_micro"])
    m_leg = Model.from_lambda_c(mc["alpha"], mc["rho"], float(th), mc["lambda_c_legacy"])
    Dp = np.array([[m_leg.p, m_leg.q], [m_leg.R * m_leg.p, -m_leg.R * m_leg.q]])
    spec.append({"theta": float(th), "C_theta": m_rev.C, "D_theta": m_rev.D, "Lambda_theta": m_rev.Lambda,
                 "max_re_derived": symbol_max_re(m_rev, -1, mu),
                 "max_re_derived_fourier_continuum": float(max(reference.fourier_eigenvalues(m_rev, k).real.max()
                                                               for k in np.pi * np.arange(1, N))),
                 "max_re_legacy_plus_q": symbol_max_re(m_leg, +1, mu),
                 "min_eig_D_legacy_plus_q": float(np.linalg.eigvals(Dp).real.min()),
                 "min_eig_D_derived": 0.0})
case.dump("spectral", spec)

# ---------------------------------------------------------------- (B) revised runs
rev = []
results = {}
for th in cfg["thetas"]:
    model = Model(mc["alpha"], mc["rho"], th, dtau_micro=mc["dtau_micro"])
    r = case.run(f"theta{th}", model, N, tf, C, sin2(x), np.zeros(N), diag_log_points=400)
    results[th] = r
    e = r.diag["energy"]
    rev.append(case.row(r, completed=r.summary["stop_reason"] == "completed",
                        energy_ratio_final=float(e[-1] / e[0]), energy_ratio_analytic=2 * model.phi / 3,
                        max_energy_increase=r.summary["max_energy_increase"],
                        max_energy_increase_over_F0=r.summary["max_energy_increase"] / e[0],
                        positive_energy_steps=r.summary["positive_energy_steps"],
                        rel_mass_drift=r.summary["max_abs_mass_drift"] / r.summary["mass0"],
                        min_u_all_steps=r.summary["global_min_u"], min_v_all_steps=r.summary["global_min_v"],
                        centre_ratio_final=float(r.diag["centre_ratio"][-1]), f_eq=1 - model.phi))
case.dump("revised_runs", rev)

# ---------------------------------------------------------------- (C) legacy +q divergence
class Diverged(Exception):
    pass


leg = []
legacy_series = {}
for th in cfg["legacy_run"]["thetas"]:
    model = Model.from_lambda_c(mc["alpha"], mc["rho"], th, mc["lambda_c_legacy"])
    for Cl in cfg["legacy_run"]["C_values"]:
        dt = Cl * h * h
        nmax = int(cfg["legacy_run"]["max_tau"] / dt)
        eta = model.rho / model.alpha
        psi0 = sin2(x)
        F0 = 0.5 * h * np.sum(psi0 ** 2)
        st = {"F": [F0], "tau": [0.0], "first_increase": None, "stop": None, "mass": None}

        def obs(k, t, ps, vv):
            F = 0.5 * h * np.sum((ps - vv) ** 2 + eta * vv ** 2)
            if st["first_increase"] is None and F > st["F"][-1]:
                st["first_increase"] = (k, t)
            st["F"].append(F)
            st["tau"].append(t)
            st["mass"] = h * ps.sum()
            if not np.isfinite(F) or abs(F) > 1e250:
                st["stop"] = (k, t)
                raise Diverged

        with np.errstate(all="ignore"):
            try:
                reference.solve_psi_v(model, N, dt, nmax, psi0, np.zeros(N), sign=+1, observer=obs)
            except Diverged:
                pass
        legacy_series[(th, Cl)] = (np.array(st["tau"]), np.array(st["F"]) / F0)
        leg.append({"variant": "historical_legacy (+q)", "theta": th, "C": Cl, "dtau_solver": dt, "N": N,
                    "alpha": model.alpha, "rho": model.rho, "Lambda_c": model.Lambda_c, "Lambda_r": model.Lambda_r,
                    "first_energy_increase_step": st["first_increase"][0] if st["first_increase"] else None,
                    "first_energy_increase_tau": st["first_increase"][1] if st["first_increase"] else None,
                    "divergence_step": st["stop"][0] if st["stop"] else None,
                    "divergence_tau": st["stop"][1] if st["stop"] else None,
                    "last_finite_mass": st["mass"]})
        print(f"  [C05] legacy +q theta={th} C={Cl}: first increase {st['first_increase']}, stop {st['stop']}", flush=True)
case.dump("legacy_divergence", leg)

# ---------------------------------------------------------------- (D) figure
P.setup()
fig, axes = P.plt.subplots(1, 3, figsize=(10.5, 3.2))
ax = axes[0]
th_grid = [s["theta"] for s in spec]
ax.plot(th_grid, [s["max_re_derived"] for s in spec], color=P.CATEGORICAL[0], label="derived model ($-q$)")
ax.plot(th_grid, [s["max_re_legacy_plus_q"] for s in spec], color=P.CATEGORICAL[1], ls="--", label="legacy code ($+q$)")
ax.set_yscale("symlog", linthresh=1.0)
ax.axhline(0, color=P.INK2, lw=0.8)
ax.set_xlabel(r"ordering parameter $\theta$")
ax.set_ylabel(r"largest Re$\,\lambda$ over resolved modes")
ax.legend(loc="center right")
P.panel_label(ax, f"(a) spectrum, N = {N}")

ax = axes[1]
cols = P.ordinal(len(cfg["thetas"]))
for i, th in enumerate(cfg["thetas"]):
    r = results[th]
    t, e = r.diag["tau"][1:], r.diag["energy"][1:] / r.diag["energy"][0]
    ax.plot(t, e, color=cols[i], ls=P.STYLES[i], label=rf"$\theta={th:g}$")
ax.axhline(2 * Model(mc["alpha"], mc["rho"], 1.0, dtau_micro=0.1).phi / 3, color=P.INK2, lw=0.8, ls=":")
ax.text(t[1], 2 * 0.6 / 3 * 0.93, r"$\frac{2}{3}\phi$", color=P.INK2, fontsize=8)
ax.set_xscale("log")
ax.set_xlabel(r"$\tau$")
ax.set_ylabel(r"$\mathcal{F}^h(\tau)/\mathcal{F}^h(0)$")
ax.legend(loc="lower left")
P.panel_label(ax, "(b) revised model: energy")

ax = axes[2]
for j, ((th, Cl), (t, e)) in enumerate(legacy_series.items()):
    ok = np.isfinite(e) & (e > 0)
    ax.plot(t[ok][1:], e[ok][1:], color=P.CATEGORICAL[1], ls=P.STYLES[j], label=rf"legacy $+q$, $\theta={th:g}$, C={Cl:g}")
r = results[0.5] if 0.5 in results else None
if r is not None:
    ax.plot(r.diag["tau"][1:], r.diag["energy"][1:] / r.diag["energy"][0], color=P.CATEGORICAL[0],
            label=r"derived $-q$, $\theta=0.5$")
ax.set_yscale("log")
ax.set_xscale("log")
ax.set_xlim(1e-5, cfg["legacy_run"]["max_tau"])
ax.set_xlabel(r"$\tau$")
ax.set_ylabel(r"$\mathcal{F}^h(\tau)/\mathcal{F}^h(0)$")
ax.legend(loc="upper left")
P.panel_label(ax, r"(c) $\theta=1/2$: legacy vs derived")
fig.tight_layout()
P.save(fig, case.dir / "figures", f"fig_stability_{case.profile}")

# ---------------------------------------------------------------- table, checks, results
case.table("tab_stability_revised", "cccccccc",
           r"$\theta$ & $C_\theta$ & $\mathcal{D}_\theta$ & $\Lambda_\theta$ & max Re$\lambda$ ($-q$) & "
           r"max Re$\lambda$ ($+q$) & $\mathcal{F}^h(\tau_f)/\mathcal{F}^h(0)$ & $\frac{2}{3}\phi$",
           [f"{r['theta']:g} & {r['C_theta']:.4f} & {r['D_theta']:.4f} & {r['Lambda_theta']:.3f} & "
            f"{sci_tex(next(s['max_re_derived'] for s in spec if abs(s['theta'] - r['theta']) < 1e-12))} & "
            f"{sci_tex(next(s['max_re_legacy_plus_q'] for s in spec if abs(s['theta'] - r['theta']) < 1e-12))} & "
            f"{r['energy_ratio_final']:.8f} & {r['energy_ratio_analytic']:.8f}" for r in rev],
           [{k: r[k] for k in ("theta", "C_theta", "D_theta", "Lambda_theta", "energy_ratio_final",
                               "energy_ratio_analytic", "positive_energy_steps", "max_energy_increase_over_F0")}
            for r in rev], caption="Revised stability study, alpha=0.2, rho=0.3, dtau_micro=0.1")

acc = cfg["acceptance"]
checks = {"revised_all_thetas_completed": all(r["completed"] for r in rev),
          "revised_mass_conserved": all(mass_conserved(results[t].summary, results[t].steps) for t in results),
          "spectral_derived_stable_all_theta": max(s["max_re_derived"] for s in spec) < 0,
          "legacy_plus_q_energy_increases_theta_half": all(l["first_energy_increase_step"] is not None for l in leg)}
if not case.smoke:   # divergence speed scales with k_max^2 (ill-posed), so it is only required at N = 256
    checks["legacy_plus_q_reproduces_divergence_theta_half"] = all(l["divergence_tau"] is not None for l in leg)
if not case.smoke:
    checks["revised_energy_ratio_matches_2phi_over_3"] = max(
        abs(r["energy_ratio_final"] - r["energy_ratio_analytic"]) for r in rev) < acc["energy_ratio_tol"]
claims = {"theta = 1/2 diverges (energy increase, overflow by tau ~ 0.01)": not rev[[r['theta'] for r in rev].index(0.5)]["completed"],
          "theta = 1 is the only stable splitting": all(not r["completed"] for r in rev if r["theta"] != 1.0),
          "reducing dtau by 4 delays (does not prevent) the divergence [legacy +q only]":
              len(leg) == 2 and all(l["divergence_tau"] for l in leg)}
md = "\n".join([
    "## Spectral analysis (semi-discrete, Neumann FV Laplacian)", "",
    "The largest real part over resolved modes m >= 1 is negative for the derived model at every theta, "
    "whereas the legacy +q operator has a positive (exploding) part for theta < 1, because its diffusion "
    "matrix has a negative eigenvalue (det = -2ARq < 0 when q > 0).", "",
    md_table(["theta", "D_theta", "Lambda_theta", "max_re_derived", "max_re_legacy_plus_q", "min_eig_D_legacy_plus_q"],
             spec[::10], {"D_theta": "{:.4f}", "Lambda_theta": "{:.3f}", "max_re_derived": "{:.4e}",
                          "max_re_legacy_plus_q": "{:.4e}", "min_eig_D_legacy_plus_q": "{:.4f}"}),
    "", "## Revised runs (all theta)", "",
    md_table(["theta", "Lambda_theta", "D_theta", "completed", "energy_ratio_final", "energy_ratio_analytic",
              "max_energy_increase_over_F0", "min_u_all_steps"], rev,
             {"Lambda_theta": "{:.3f}", "D_theta": "{:.4f}", "energy_ratio_final": "{:.10f}",
              "energy_ratio_analytic": "{:.10f}", "max_energy_increase_over_F0": "{:.2e}", "min_u_all_steps": "{:.3e}"}),
    "", "## Legacy +q reproduction (historical_legacy)", "",
    md_table(["theta", "C", "first_energy_increase_step", "first_energy_increase_tau", "divergence_step", "divergence_tau"],
             leg, {"first_energy_increase_tau": "{:.3e}", "divergence_tau": "{:.3e}"}),
    "", f"Figure: figures/fig_stability_{case.profile}.pdf (PNG alongside).",
])
case.finish(checks, claims, md)
