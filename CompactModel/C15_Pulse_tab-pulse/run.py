"""C15 — localised-pulse benchmark (tab:pulse).

    python3 run.py [--profile smoke|production] [--resume]

Variants:
  revised            corrected equations (-q), compact solver, minima over all steps
  historical_legacy  legacy +q equations, independent Python solver (reconciliation only)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import yaml

CASE = Path(__file__).resolve().parent
sys.path.insert(0, str(CASE.parent / "_shared" / "python"))

from tsomc import ROOT, reference                               # noqa: E402
from tsomc.params import Model, legacy_steps                    # noqa: E402
from tsomc.runner import read_csv, read_profile, run, write_manifest  # noqa: E402


def gaussian(x, s, mu):
    return np.exp(-0.5 * ((x - mu) / s) ** 2) / (s * math.sqrt(2 * math.pi))


def fick_neumann(x, D, tau, s0, mu, images=6):
    """Exact Fickian solution on [0,1] with no-flux walls (method of images)."""
    s = math.sqrt(s0 * s0 + 2 * D * tau)
    out = np.zeros_like(x)
    for k in range(-images, images + 1):
        out += gaussian(x, s, mu + 2 * k) + gaussian(x, s, -mu + 2 * k)
    return out


def l2(a, b, h):
    return float(np.sqrt(h * np.sum((np.asarray(a) - np.asarray(b)) ** 2)))


def variance(x, psi, h):
    m = h * psi.sum()
    return float(h * np.sum((x - 0.5) ** 2 * psi) / m)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", default="production", choices=["smoke", "production"])
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    cfg = yaml.safe_load((CASE / "config.yaml").read_text())
    cm = cfg["common"]
    if args.profile == "smoke":
        cm = dict(cm, N=128, independence_N=256)
    for sub in ("data", "tables", "logs", "runs"):
        (CASE / sub).mkdir(exist_ok=True)

    legacy_sum = {}
    p = (ROOT / cfg["historical"]["legacy_summary"]).resolve()
    if p.exists():
        legacy_sum = {r["case"]: r for r in csv.DictReader(open(p))}
    legacy_ref = {}
    p = (ROOT / cfg["historical"]["legacy_fick_reference"]).resolve()
    if p.exists():
        for r in csv.DictReader(open(p)):
            legacy_ref.setdefault(r["case"], []).append(float(r["Psi_tauf"]))

    rows, legacy_rows, indep_rows = [], [], []
    for name, c in cfg["cases"].items():
        model = Model.from_lambda_c(c["alpha"], c["rho"], cm["theta"], c["lambda_c"], beta=cm["beta"])
        results = {}
        for N in (cm["N"], cm["independence_N"]):
            h = 1.0 / N
            x = (np.arange(N) + 0.5) * h
            dt, steps = legacy_steps(N, cm["tau_final"], cm["C"])
            psi0 = gaussian(x, cm["sigma0"], cm["mu0"])
            run_id = f"{args.profile}_{name}_N{N}"
            rdir = CASE / "runs" / run_id
            if not (args.resume and (rdir / "out" / "summary.yaml").exists()):
                run(rdir, model, N, dt, steps, psi0, np.zeros(N), snapshot_times=[cm["tau_final"]],
                    diag_stride=max(1, steps // 400), centre_index=N // 2, log_dir=CASE / "logs", run_id=run_id)
            s = yaml.safe_load((rdir / "out" / "summary.yaml").read_text())
            pr = read_profile(rdir / "out" / "profiles_0.csv")
            tf = dt * steps
            var = variance(x, pr["psi"], h)
            var0 = variance(x, psi0, h)
            ident = float(reference.second_moment_unbounded(model, var0, tf))
            results[N] = {
                "summary": s, "profile": pr, "x": x, "h": h, "dt": dt, "steps": steps,
                "variance": var, "variance_identity": ident,
                "eps_F_1ma": l2(pr["psi"], fick_neumann(x, 1 - model.alpha, tf, cm["sigma0"], cm["mu0"]), h),
                "eps_F_phi": l2(pr["psi"], fick_neumann(x, model.phi, tf, cm["sigma0"], cm["mu0"]), h),
                "centre_ratio": float(pr["v"][N // 2] / pr["psi"][N // 2]),
            }
        r0 = results[cm["N"]]
        s = r0["summary"]
        mass0 = s["mass0"]
        row = {"case_id": cfg["case_id"], "run_id": name, "variant": "revised", **model.columns(),
               "q1": model.q, "dtau_solver": r0["dt"], "steps": r0["steps"], "N": cm["N"], "h": r0["h"],
               "tau_final": r0["dt"] * r0["steps"], "bc": "no-flux M_xi=0", "stop_reason": s["stop_reason"],
               "rel_mass_drift_max": s["max_abs_mass_drift"] / mass0,
               "min_psi_all_steps": s["global_min_psi"], "min_u_all_steps": s["global_min_u"],
               "min_v_all_steps": s["global_min_v"],
               "min_psi_final": float(r0["profile"]["psi"].min()), "min_u_final": float(r0["profile"]["u"].min()),
               "min_v_final": float(r0["profile"]["v"].min()),
               "variance_final": r0["variance"], "variance_identity_F3": r0["variance_identity"],
               "rel_err_variance_vs_F3": abs(r0["variance"] - r0["variance_identity"]) / r0["variance_identity"],
               "variance_fick_1ma": cm["sigma0"] ** 2 + 2 * (1 - model.alpha) * r0["dt"] * r0["steps"],
               "variance_fick_phi": cm["sigma0"] ** 2 + 2 * model.phi * r0["dt"] * r0["steps"],
               "eps_F_vs_fick_1ma": r0["eps_F_1ma"], "eps_F_vs_fick_phi": r0["eps_F_phi"],
               "centre_ratio": r0["centre_ratio"], "f_eq": 1 - model.phi}
        if name in legacy_ref and len(legacy_ref[name]) == cm["N"]:
            row["eps_F_vs_legacy_reference"] = l2(r0["profile"]["psi"], legacy_ref[name], r0["h"])
        rows.append(row)
        r1 = results[cm["independence_N"]]
        indep_rows.append({"case": name, "N_coarse": cm["N"], "N_fine": cm["independence_N"],
                           "variance_coarse": r0["variance"], "variance_fine": r1["variance"],
                           "rel_change_variance": abs(r1["variance"] - r0["variance"]) / r0["variance"],
                           "eps_F_phi_coarse": r0["eps_F_phi"], "eps_F_phi_fine": r1["eps_F_phi"],
                           "rel_change_eps_F_phi": abs(r1["eps_F_phi"] - r0["eps_F_phi"]) / r0["eps_F_phi"],
                           "centre_ratio_coarse": r0["centre_ratio"], "centre_ratio_fine": r1["centre_ratio"]})

        # historical_legacy: +q equations, independent solver, legacy diagnostics (final-time minima).
        x, h = r0["x"], r0["h"]
        psi0 = gaussian(x, cm["sigma0"], cm["mu0"])
        ps, vv = reference.solve_psi_v(model, cm["N"], r0["dt"], r0["steps"], psi0, np.zeros(cm["N"]), sign=+1)
        lrow = {"case": name, "variant": "historical_legacy", "variance_final": variance(x, ps, h),
                "centre_ratio": float(vv[cm["N"] // 2] / ps[cm["N"] // 2]),
                "min_psi_final": float(ps.min()), "min_u_final": float((ps - vv).min()), "min_v_final": float(vv.min())}
        if name in legacy_ref and len(legacy_ref[name]) == cm["N"]:
            lrow["eps_F_vs_legacy_reference"] = l2(ps, legacy_ref[name], h)
        if name in legacy_sum:
            L = legacy_sum[name]
            lrow["legacy_csv_variance"] = float(L["variance_final"])
            lrow["legacy_csv_eps_F"] = float(L["l2_error_fickian"])
            lrow["legacy_csv_centre_ratio"] = float(L["center_ratio"])
            lrow["rel_diff_variance"] = abs(lrow["variance_final"] - lrow["legacy_csv_variance"]) / lrow["legacy_csv_variance"]
            if "eps_F_vs_legacy_reference" in lrow:
                lrow["rel_diff_eps_F"] = abs(lrow["eps_F_vs_legacy_reference"] - lrow["legacy_csv_eps_F"]) / lrow["legacy_csv_eps_F"]
            lrow["rel_diff_centre_ratio"] = abs(lrow["centre_ratio"] - lrow["legacy_csv_centre_ratio"]) / lrow["legacy_csv_centre_ratio"]
        lrow["printed_eps_F"], lrow["printed_centre_ratio"] = cfg["historical"]["printed"][name]
        legacy_rows.append(lrow)
        print(f"{name}: revised var={row['variance_final']:.10f} epsF(1-a)={row['eps_F_vs_fick_1ma']:.3e} "
              f"epsF(phi)={row['eps_F_vs_fick_phi']:.3e} minU={row['min_u_all_steps']:.2e} "
              f"ratio={row['centre_ratio']:.4f} | legacy var={lrow['variance_final']:.10f}", flush=True)

    tag = args.profile

    def dump(path, recs):
        keys = list(dict.fromkeys(k for r in recs for k in r))
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
            w.writeheader()
            w.writerows(recs)

    dump(CASE / "data" / f"pulse_revised_{tag}.csv", rows)
    dump(CASE / "data" / f"pulse_historical_legacy_{tag}.csv", legacy_rows)
    dump(CASE / "data" / f"independence_{tag}.csv", indep_rows)
    for r in rows:
        pr = read_profile(CASE / "runs" / f"{tag}_{r['run_id']}_N{cm['N']}" / "out" / "profiles_0.csv")
        dump(CASE / "data" / f"profile_final_{r['run_id']}_{tag}.csv",
             [dict(zip(pr, vals)) for vals in zip(*pr.values())])

    # Manuscript-style table.
    sci = lambda v: f"${v:.2e}".replace("e-0", r"\times10^{-").replace("e-", r"\times10^{-") + "}$"
    lines = [r"\begin{tabular}{lcccccccccc}", r"\hline",
             r"Case & $\alpha$ & $\rho$ & $q^{(1)}$ & $\phi$ & $\Lambda_c$ & $\Delta\tau_{\mathrm{micro}}$ "
             r"& $\sigma^2(\tau_f)$ & $\varepsilon_F^{(\phi)}$ & $\min U$ & Centre ratio \\", r"\hline"]
    with open(CASE / "tables" / f"tab_pulse_revised_{tag}.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["case", "alpha", "rho", "q1", "phi", "Lambda_c", "dtau_micro", "variance_final",
                    "eps_F_phi", "eps_F_1ma", "min_u_all_steps", "centre_ratio", "f_eq"])
        for r in rows:
            w.writerow([r["run_id"], r["alpha"], r["rho"], r["q1"], r["phi"], r["Lambda_c"], r["dtau_micro"],
                        r["variance_final"], r["eps_F_vs_fick_phi"], r["eps_F_vs_fick_1ma"],
                        r["min_u_all_steps"], r["centre_ratio"], r["f_eq"]])
            lines.append(f"{r['run_id']} & {r['alpha']:.2f} & {r['rho']:.2f} & {r['q1']:.2f} & {r['phi']:.3f} & "
                         f"{r['Lambda_c']:g} & {r['dtau_micro']:.3f} & {r['variance_final']:.5e} & "
                         f"{sci(r['eps_F_vs_fick_phi'])} & {sci(r['min_u_all_steps'])} & {r['centre_ratio']:.3f} \\\\")
    lines += [r"\hline", r"\end{tabular}"]
    (CASE / "tables" / f"tab_pulse_revised_{tag}.tex").write_text(
        f"% Generated by C15_Pulse_tab-pulse/run.py --profile {tag}; do not edit.\n" + "\n".join(lines) + "\n")

    acc = cfg["acceptance"]
    by = {r["run_id"]: r for r in rows}
    lby = {r["case"]: r for r in legacy_rows}
    q0 = [n for n, r in by.items() if abs(r["q1"]) < 1e-12]
    checks = {
        "all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
        "mass_conserved": max(r["rel_mass_drift_max"] for r in rows) < acc["max_rel_mass_drift"],
        "second_moment_matches_identity_F3": max(r["rel_err_variance_vs_F3"] for r in rows) < acc["second_moment_identity_rel"],
        # Independence is judged on physical outputs. eps_F is excluded where q1 = 0: there the exact
        # solution is Fickian, eps_F is itself the discretisation error and must shrink ~4x per refinement.
        "mesh_time_independence": max(max(r["rel_change_variance"],
                                          abs(r["centre_ratio_fine"] - r["centre_ratio_coarse"]) / r["centre_ratio_coarse"],
                                          0.0 if abs(by[r["case"]]["q1"]) < 1e-12 else r["rel_change_eps_F_phi"])
                                      for r in indep_rows) < acc["independence_rel"],
    }
    if args.profile == "production" and legacy_sum:
        checks["historical_legacy_reproduces_legacy_csv"] = max(
            max(r.get("rel_diff_variance", 1), r.get("rel_diff_eps_F", 1), r.get("rel_diff_centre_ratio", 1))
            for r in legacy_rows) < acc["legacy_reproduction_rel"]
        checks["q1_zero_cases_sign_independent"] = max(
            abs(by[n]["variance_final"] - lby[n]["variance_final"]) / lby[n]["variance_final"] for n in q0) < acc["q0_sign_independence_rel"]
    # Manuscript claims, evaluated on the revised results (reported, not forced).
    claims = {
        "P2: eps_F(1-alpha) decreases as q1 decreases": by["P2a"]["eps_F_vs_fick_1ma"] > by["P2b"]["eps_F_vs_fick_1ma"] > by["P2c"]["eps_F_vs_fick_1ma"],
        "positivity min Psi>0, min U>0, min V>=0 over all steps": all(
            r["min_psi_all_steps"] > 0 and r["min_u_all_steps"] > 0 and r["min_v_all_steps"] >= 0 for r in rows),
        "P3: variance identical across Lambda_c": max(by[n]["variance_final"] for n in ("P3a", "P3b", "P3c")) -
            min(by[n]["variance_final"] for n in ("P3a", "P3b", "P3c")) < 1e-12,
        "P3: centre ratio increases with Lambda_c": by["P3a"]["centre_ratio"] < by["P3b"]["centre_ratio"] < by["P3c"]["centre_ratio"],
        "Psi spreads with D_eff = 1-alpha (variance within 0.5% of Fick 1-alpha)": all(
            abs(r["variance_final"] - r["variance_fick_1ma"]) / r["variance_fick_1ma"] < 5e-3 for r in rows),
    }
    verdict = "PASS" if all(checks.values()) else "FAIL"
    write_manifest(CASE, {"case_id": "C15", "latex_label": cfg["latex_label"], "profile": tag, "status": verdict,
                          "checks": checks, "manuscript_claims_revised": claims,
                          "command": f"python3 {CASE.name}/run.py --profile {tag}"})
    md = [f"# C15 — results ({tag} profile)", "", f"Manuscript item: `tab:pulse`. Status: **{verdict}**.", "",
          "## Acceptance checks (numerical correctness)", "", "| Check | Result |", "|---|---|"]
    md += [f"| {k} | {'PASS' if v else 'FAIL'} |" for k, v in checks.items()]
    md += ["", "## Manuscript claims evaluated with the revised model", "", "| Claim | Revised result |", "|---|---|"]
    md += [f"| {k} | {'supported' if v else '**not supported**'} |" for k, v in claims.items()]
    md += ["", "## Revised vs legacy (+q) vs printed", "",
           "| Case | q1 | eps_F printed | eps_F legacy rerun | eps_F revised | variance legacy | variance revised | variance F3 | centre ratio revised |",
           "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L = lby[r["run_id"]]
        md.append(f"| {r['run_id']} | {r['q1']:.2f} | {L['printed_eps_F']:.2e} | {L.get('eps_F_vs_legacy_reference', float('nan')):.3e} | "
                  f"{r.get('eps_F_vs_legacy_reference', float('nan')):.3e} | {L['variance_final']:.8f} | {r['variance_final']:.8f} | "
                  f"{r['variance_identity_F3']:.8f} | {r['centre_ratio']:.4f} |")
    md += ["", "eps_F uses the legacy Fick(1 - alpha) reference profile (as printed). Lambda tau_f <= 0.07: early regime, "
           "so the spreading rate is still close to p = 1 - alpha; Fick(phi) is far (eps_F ~ 0.24), see data CSV."]
    (CASE / f"RESULTS_{tag}.md").write_text("\n".join(md) + "\n")
    print(json.dumps({"case": "C15", "profile": tag, "status": verdict, "checks": checks, "claims": claims}, indent=1))
    sys.exit(0 if verdict == "PASS" else 1)


if __name__ == "__main__":
    main()
