"""Shared driver for the compact-model sensitivity studies S01-S04.

All studies share the physical setup: a fully mobile normalised Gaussian pulse
(sigma0 = 0.04, centred), V0 = 0, no-flux M_xi = 0. One parameter is varied with
the others held fixed; alpha = (1-phi) sigma and rho = phi sigma are reconstructed,
and C_theta, D_theta, Lambda_theta = sigma C_theta / dtau_micro are recomputed
jointly (never set independently).

Exact checks used in every run:
* total mass is conserved;
* retained mass: with V0 = 0 and no flux, d(int V)/dtau = Lambda_c - Lambda int V, so
  int V = (1 - phi)(1 - e^{-Lambda tau}); the implicit-Euler discrete version is
  (1 - phi)(1 - (1 + Lambda dt)^{-n}), checked to round-off;
* early second moment vs the unbounded identity F3 (pulse far from the walls).

Positivity criterion (derived 2026-10-10). At tau = 0 the centre of the pulse has
V = 0 and V_tau = Lambda_c Psi + R A Psi_xixi = Psi (Lambda_c - R A / sigma0^2), so V
stays non-negative only if sigma0^2 >= dtau_micro (1 - theta)(1 - alpha theta) / C_theta.
With dtau_micro = (beta/2)(h_micro/L)^2 this says the pulse must be at least of the order
of the microscopic lattice spacing, i.e. the condition for the continuum approximation
itself. Each study is therefore run for a narrow pulse (sigma0 = 0.04, violates the
criterion for most values) and a resolved pulse (sigma0 = 0.12).
"""

from __future__ import annotations

import math

import numpy as np

from . import plotting as P
from . import reference
from .cases import Case, fick_neumann, l2, mass_conserved, md_table
from .params import Model


LABELS = {"phi": r"\phi", "sigma": r"\sigma", "theta": r"\theta", "dtau_micro": r"\Delta\tau_{\mathrm{micro}}"}


def build_model(base, study, value):
    pars = dict(base)
    pars[study] = value
    sigma, phi = pars["sigma"], pars["phi"]
    alpha, rho = (1 - phi) * sigma, phi * sigma
    if not (0 <= alpha <= 1 and 0 <= rho <= 1):
        return None, f"alpha={alpha:.3f}, rho={rho:.3f} outside [0,1]"
    return Model(alpha, rho, pars["theta"], dtau_micro=pars["dtau_micro"], beta=pars.get("beta", 1.0)), ""


def positivity_threshold(model):
    return model.tau_micro * (1 - model.theta) * (1 - model.alpha * model.theta) / model.C


def run_sensitivity(case: Case):
    cfg = case.cfg
    variants = cfg.get("ic_variants") or [{"name": "narrow", "sigma0": cfg["common"]["sigma0"]}]
    all_checks, mds = {}, []
    for var in variants:
        ch, md = run_variant(case, var["name"], var["sigma0"])
        all_checks.update({f"{var['name']}: {k}": v for k, v in ch.items()})
        mds.append(md)
    case.finish(all_checks, None, "\n\n".join(mds),
                extra={"study": cfg["study"], "base": cfg["base"], "values": cfg["values"], "ic_variants": variants})


def run_variant(case: Case, vname: str, s0: float):
    cfg = case.cfg
    study, base, values = cfg["study"], cfg["base"], cfg["values"]
    N, tf, C = case.p("N"), case.p("tau_final"), case.p("C")
    snaps = case.p("snapshots")
    x = (np.arange(N) + 0.5) / N
    h = 1.0 / N
    psi0 = np.exp(-0.5 * ((x - 0.5) / s0) ** 2)
    psi0 /= h * psi0.sum()                         # unit discrete mass
    var0 = float(h * np.sum((x - 0.5) ** 2 * psi0))

    rows, series, profiles, rejected, results = [], [], [], [], {}
    for val in values:
        model, why = build_model(base, study, val)
        if model is None:
            rejected.append({"value": val, "reason": why})
            continue
        rid = f"{study}_{val:g}" if vname == "narrow" else f"{vname}_{study}_{val:g}"
        r = case.run(rid, model, N, tf, C, psi0, np.zeros(N), snapshot_times=snaps,
                     diag_log_points=case.p("diag_log_points"))
        results[val] = (model, r)
        d = r.diag
        n = d["step"]
        massv_exact = (1 - model.phi) * (1 - (1 + model.Lambda * r.dt) ** (-n))
        retained_err = float(np.max(np.abs(d["mass_v"] - massv_exact)))
        t = d["tau"]
        rate = np.gradient(d["second_moment"], t) / 2
        rate_f3 = model.phi + (model.p - model.phi) * np.exp(-model.Lambda * t)
        k_early = int(np.argmin(np.abs(t - snaps[0])))
        var_f3_early = float(reference.second_moment_unbounded(model, var0, t[k_early]))
        relax0 = d["relax_l2"][0]
        thr = positivity_threshold(model)
        row = case.row(r, study=study, value=val, ic_variant=vname, sigma0=s0, retained_mass_max_abs_err=retained_err,
                       positivity_threshold_sigma0sq=thr, predicted_V_negative=s0 ** 2 < thr,
                       observed_V_negative=r.summary["global_min_v"] < 0,
                       rel_mass_drift=r.summary["max_abs_mass_drift"] / r.summary["mass0"],
                       min_psi_all_steps=r.summary["global_min_psi"], min_u_all_steps=r.summary["global_min_u"],
                       min_v_all_steps=r.summary["global_min_v"],
                       early_tau=float(t[k_early]), early_variance=float(d["second_moment"][k_early]),
                       early_variance_F3=var_f3_early,
                       early_rel_dev_F3=abs(d["second_moment"][k_early] - var_f3_early) / var_f3_early,
                       walls_in_sigma_at_check=0.5 / math.sqrt(d["second_moment"][k_early]),
                       tau_ex=1 / model.Lambda, retained_fraction_final=float(d["mass_v"][-1] / d["mass"][-1]))
        for k, ts in enumerate(snaps):
            pr = r.profiles[k]
            row[f"variance_tau_{ts:g}"] = float(h * np.sum((x - 0.5) ** 2 * pr["psi"]))
            row[f"relax_norm_tau_{ts:g}"] = float(np.interp(ts, t, d["relax_l2"]) / relax0)
            row[f"centre_ratio_tau_{ts:g}"] = float(pr["v"][N // 2] / pr["psi"][N // 2])
            row[f"L2_to_fick_phi_tau_{ts:g}"] = l2(pr["psi"], fick_neumann(x, model.phi, ts, s0), h)
            mask = pr["psi"] > 1e-6 * pr["psi"].max()
            frac = np.where(mask, pr["v"] / np.where(mask, pr["psi"], 1.0), np.nan)
            row[f"retained_fraction_min_tau_{ts:g}"] = float(np.nanmin(frac))
            row[f"retained_fraction_max_tau_{ts:g}"] = float(np.nanmax(frac))
            for i in range(N):
                profiles.append({"ic_variant": vname, "value": val, "tau": ts, "x": x[i], "psi": pr["psi"][i], "u": pr["u"][i],
                                 "v": pr["v"][i], "m": pr["m"][i], "retained_fraction": frac[i]})
        rows.append(row)
        for i in range(len(t)):
            series.append({"ic_variant": vname, "value": val, "tau": t[i], "second_moment": d["second_moment"][i],
                           "half_dsigma2_dtau": rate[i], "half_dsigma2_dtau_F3_unbounded": rate_f3[i],
                           "relax_norm": d["relax_l2"][i] / relax0, "retained_fraction_global": d["mass_v"][i] / d["mass"][i],
                           "retained_fraction_exact": massv_exact[i] / d["mass"][i], "centre_ratio": d["centre_ratio"][i],
                           "min_u": d["min_u"][i], "min_v": d["min_v"][i]})

    tag = study if vname == "narrow" else f"{study}_{vname}"
    case.dump(f"{tag}_runs", rows)
    case.dump(f"{tag}_timeseries", series)
    case.dump(f"{tag}_profiles", profiles)
    case.dump(f"{tag}_rejected", rejected)

    # ----------------------------------------------------------- independence
    ind = case.p("independence")
    val = ind["value"]
    model, _ = build_model(base, study, val)
    Nf = ind["N"]
    xf = (np.arange(Nf) + 0.5) / Nf
    pf = np.exp(-0.5 * ((xf - 0.5) / s0) ** 2)
    pf /= pf.sum() / Nf
    rf = case.run(f"{'' if vname == 'narrow' else vname + '_'}{study}_{val:g}_N{Nf}", model, Nf, ind["tau"], C, pf, np.zeros(Nf), snapshot_times=[ind["tau"]])
    k = snaps.index(ind["tau"])
    coarse = results[val][1].profiles[k]
    fine_avg = rf.profiles[0]["psi"].reshape(N, Nf // N).mean(axis=1)
    indep = {"ic_variant": vname, "value": val, "N_coarse": N, "N_fine": Nf, "tau": ind["tau"],
             "rel_L2_diff_psi": l2(coarse["psi"], fine_avg, h) / l2(fine_avg, 0 * fine_avg, h),
             "variance_coarse": float(h * np.sum((x - 0.5) ** 2 * coarse["psi"])),
             "variance_fine": float(np.sum((xf - 0.5) ** 2 * rf.profiles[0]["psi"]) / Nf)}
    indep["rel_diff_variance"] = abs(indep["variance_coarse"] - indep["variance_fine"]) / indep["variance_fine"]
    case.dump(f"{tag}_independence", [indep])

    extra_md, extra_checks = "", {}
    if cfg.get("complementary_pairs"):
        extra_md, extra_checks = complementary(case, results, snaps, h, tag)
    if cfg.get("homogeneous_test") and vname == "narrow":
        md2, ch2 = homogeneous(case, base, study, values)
        extra_md += md2
        extra_checks.update(ch2)

    figure(case, study, results, snaps, x, tag, s0)

    acc = cfg["acceptance"]
    checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
              "mass_conserved": all(mass_conserved(r.summary, r.steps) for r in case.runs),
              "retained_mass_matches_exact_discrete_solution": max(r["retained_mass_max_abs_err"] for r in rows) < 1e-10,
              # F3 holds on an unbounded domain; the wall term -(M(0)+M(1)) is negligible only if the walls are
              # >= 5 sigma away at the check time. Otherwise the deviation is reported but not tested.
              "early_second_moment_matches_identity_F3": all(r["early_rel_dev_F3"] < acc["early_F3_rel"]
                                                             for r in rows if r["walls_in_sigma_at_check"] >= 5),
              "mesh_time_independence": indep["rel_L2_diff_psi"] < acc["independence_rel"]
                                        and indep["rel_diff_variance"] < acc["independence_rel"],
              "positivity_sign_of_V_matches_criterion": all(r["predicted_V_negative"] == r["observed_V_negative"] for r in rows),
              **extra_checks}
    cols = ["value", "alpha", "rho", "C_theta", "D_theta", "Lambda_theta", "dtau_micro", "h_micro_over_L"]
    fmt = {k: "{:.4f}" for k in cols} | {"value": "{:g}"}
    snap_cols = [f"relax_norm_tau_{snaps[1]:g}", f"centre_ratio_tau_{snaps[1]:g}", f"variance_tau_{snaps[-1]:g}",
                 "retained_fraction_final", "min_u_all_steps"]
    pos_cols = ["value", "positivity_threshold_sigma0sq", "predicted_V_negative", "min_v_all_steps"]
    md = "\n".join([
        f"# Initial condition: {vname} pulse (sigma0 = {s0:g}, sigma0^2 = {s0 ** 2:.4g})", "",
        f"## Parameter sweep: {study}", "", "Derived parameters (all recomputed from the discrete rule):", "",
        md_table(cols, rows, fmt), "", "Key outputs:", "",
        md_table(["value"] + snap_cols, rows, {k: "{:.4e}" for k in snap_cols} | {"value": "{:g}"}), "",
        ("Rejected values: " + "; ".join(f"{r['value']}: {r['reason']}" for r in rejected)) if rejected else
        "No value rejected (all alpha, rho in [0, 1]).", "",
        f"Mesh/time independence ({study} = {val:g}, N = {N} vs {Nf}, tau = {ind['tau']}): "
        f"relative L2 difference of Psi = {indep['rel_L2_diff_psi']:.2e}, variance {indep['rel_diff_variance']:.2e}.",
        "", "Positivity of V (criterion sigma0^2 >= dtau_micro (1-theta)(1-alpha theta)/C_theta):", "",
        md_table(pos_cols, rows, {"value": "{:g}", "positivity_threshold_sigma0sq": "{:.5f}", "min_v_all_steps": "{:.3e}"}),
        "", f"Figure: figures/fig_sensitivity_{tag}_{case.profile}.pdf (PNG alongside).", extra_md])
    return checks, md


def complementary(case, results, snaps, h, tag):
    pairs = [(a, b) for a in results for b in results if a < b and abs(a + b - 1) < 1e-12]
    out = []
    for a, b in pairs:
        ma, ra = results[a]
        mb, rb = results[b]
        for k, ts in enumerate(snaps):
            out.append({"theta_a": a, "theta_b": b, "tau": ts, "same_C": abs(ma.C - mb.C) < 1e-14,
                        "same_D": abs(ma.D - mb.D) < 1e-14, "same_Lambda": abs(ma.Lambda - mb.Lambda) < 1e-12,
                        "M0_differs": abs(ma.p - mb.p) > 1e-14,
                        "rel_L2_diff_psi": l2(ra.profiles[k]["psi"], rb.profiles[k]["psi"], h) / l2(rb.profiles[k]["psi"], 0, h),
                        "rel_L2_diff_v": l2(ra.profiles[k]["v"], rb.profiles[k]["v"], h) / max(l2(rb.profiles[k]["v"], 0, h), 1e-300)})
    case.dump(f"{tag}_complementary_pairs", out)
    md = "\n\n## Complementary orderings (theta vs 1 - theta)\n\n" + md_table(
        ["theta_a", "theta_b", "tau", "same_C", "same_D", "same_Lambda", "rel_L2_diff_psi", "rel_L2_diff_v"], out,
        {"rel_L2_diff_psi": "{:.3e}", "rel_L2_diff_v": "{:.3e}", "theta_a": "{:g}", "theta_b": "{:g}", "tau": "{:g}"}) + (
        "\n\nCoefficients coincide for complementary pairs, but M_theta,0 = (1 - alpha theta) Psi0 differs, so the "
        "evolutions differ: the ordering acts through the initial transport-active field.")
    return md, {"complementary_pairs_share_C_D_Lambda": all(o["same_C"] and o["same_D"] and o["same_Lambda"] for o in out)}


def homogeneous(case, base, study, values):
    """Spatially uniform data: M - phi Psi must decay exactly like (1 + Lambda dt)^{-n}."""
    rows = []
    for val in values:
        model, why = build_model(base, study, val)
        if model is None:
            continue
        T = 5.0 / model.Lambda
        dt = T / 2000
        r = case.run(f"homogeneous_{val:g}", model, 16, T, None, np.ones(16), np.zeros(16), dt=dt, steps=2000,
                     diag_points=2000)
        d = r.diag
        fit = np.polyfit(d["tau"][1:], np.log(d["relax_l2"][1:]), 1)[0]
        exact_disc = math.log(1 + model.Lambda * dt) / dt
        rows.append({"value": val, "Lambda_theta": model.Lambda, "fitted_rate": -fit, "discrete_rate": exact_disc,
                     "rel_err_vs_discrete": abs(-fit - exact_disc) / exact_disc,
                     "rel_err_vs_Lambda": abs(-fit - model.Lambda) / model.Lambda})
    case.dump("homogeneous_relaxation", rows)
    md = "\n\n## Homogeneous relaxation test (uniform data)\n\n" + md_table(
        ["value", "Lambda_theta", "fitted_rate", "discrete_rate", "rel_err_vs_discrete", "rel_err_vs_Lambda"], rows,
        {"value": "{:g}", "Lambda_theta": "{:.4f}", "fitted_rate": "{:.6f}", "discrete_rate": "{:.6f}",
         "rel_err_vs_discrete": "{:.2e}", "rel_err_vs_Lambda": "{:.2e}"}) + (
        "\n\nWith uniform data there is no transport, so M - phi Psi decays at exactly Lambda_theta "
        "(up to the O(Lambda dt) implicit-Euler factor): tau_ex = 1/Lambda_theta is the constitutive exchange time.")
    return md, {"homogeneous_decay_rate_equals_Lambda": max(r["rel_err_vs_discrete"] for r in rows) < 1e-8}


def figure(case, study, results, snaps, x, tag, s0):
    P.setup()
    vals = list(results)
    cols = P.ordinal(len(vals))
    lab = LABELS[study]
    fig, axs = P.plt.subplots(2, 2, figsize=(8.6, 6.4))
    ts = snaps[1]
    k = snaps.index(ts)
    for i, v in enumerate(vals):
        model, r = results[v]
        d = r.diag
        t = d["tau"]
        style = dict(color=cols[i], ls=P.STYLES[i])
        name = rf"${lab}={v:g}$"
        axs[0, 0].plot(x, r.profiles[k]["psi"], label=name, **style)
        rate = np.gradient(d["second_moment"], t) / 2
        sel = t > 0
        axs[0, 1].plot(t[sel], rate[sel], label=name, **style)
        axs[0, 1].plot(t[sel], model.phi + (model.p - model.phi) * np.exp(-model.Lambda * t[sel]), color=cols[i],
                       lw=0.8, ls=":")
        axs[1, 0].plot(t[sel], d["relax_l2"][sel] / d["relax_l2"][0], label=name, **style)
        axs[1, 1].plot(t[sel], d["mass_v"][sel] / d["mass"][sel], label=name, **style)
    a = axs[0, 0]
    a.set_xlabel(r"$\xi$"); a.set_ylabel(rf"$\Psi(\xi,\tau={ts:g})$"); a.legend(loc="upper right")
    P.panel_label(a, "(a) total population")
    a = axs[0, 1]
    a.set_xscale("log"); a.set_xlabel(r"$\tau$"); a.set_ylabel(r"$\frac{1}{2}\,d\sigma^2/d\tau$")
    a.text(0.02, 0.04, "dotted: identity F3 (unbounded)", transform=a.transAxes, color=P.INK2, fontsize=7)
    P.panel_label(a, "(b) spreading rate")
    a = axs[1, 0]
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(r"$\tau$")
    a.set_ylabel(r"$\|M_\theta-\phi\Psi\|/\|M_{\theta,0}-\phi\Psi_0\|$")
    P.panel_label(a, "(c) departure from local equilibrium")
    a = axs[1, 1]
    a.set_xscale("log"); a.set_xlabel(r"$\tau$"); a.set_ylabel(r"$\int V\,d\xi\,/\int\Psi\,d\xi$")
    P.panel_label(a, "(d) retained fraction")
    fig.tight_layout()
    fig.suptitle(rf"Gaussian pulse $\sigma_0={s0:g}$, $V_0=0$, no-flux; legend in (a) applies to all panels",
                 fontsize=8, color=P.INK2, y=1.0)
    P.save(fig, case.dir / "figures", f"fig_sensitivity_{tag}_{case.profile}")
