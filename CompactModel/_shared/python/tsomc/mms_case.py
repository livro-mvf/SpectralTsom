"""Shared MMS convergence case (C01, C02, C03, C06, C07).

Manufactured fields Psi = exp(r tau) fPsi(xi), V = exp(r tau) fV(xi); sources from
the corrected equations (tsomc.mms.build, symbolic checks included); legacy
time-step convention dtau = tau_f / ceil(tau_f / (C h^2)); no-flux M_xi = 0.
"""

from __future__ import annotations

import math

import numpy as np
import sympy as sp

from . import mms
from .cases import Case, md_table
from .params import Model, legacy_steps

FIELDS = ("psi", "u", "v")


def run_mms_case(case: Case):
    cfg = case.cfg
    mc = cfg["model"]
    model = Model.from_lambda_c(mc["alpha"], mc["rho"], mc["theta"], mc["lambda_c"], beta=mc.get("beta", 1.0))
    fpsi = sp.sympify(cfg["manufactured"]["psi"], locals={"x": mms.x})
    fv = sp.sympify(cfg["manufactured"]["v"], locals={"x": mms.x})
    built = mms.build(model, fpsi, fv, rate=cfg["manufactured"]["time_rate"])
    prof = cfg["profiles"][case.profile]
    tf = prof["tau_final"]
    ex = built["exact"]

    rows = []
    for N in prof["meshes"]:
        x = (np.arange(N) + 0.5) / N
        dt, steps = legacy_steps(N, tf, prof["C"])
        src = (built["rate"], mms.profile(built["src"]["psi"], x), mms.profile(built["src"]["m"], x),
               mms.profile(built["src"]["v"], x))
        rid = f"N{N}"
        rdir = case.dir / "runs" / f"{case.profile}_{rid}"
        from .runner import run, read_profile  # local import keeps Case.run for physical cases
        import yaml
        if not (case.args.resume and (rdir / "out" / "summary.yaml").exists()):
            run(rdir, model, N, dt, steps, mms.profile(lambda z: ex["psi"](z, 0.0), x),
                mms.profile(lambda z: ex["v"](z, 0.0), x), sources=src, snapshot_times=[tf],
                log_dir=case.dir / "logs", run_id=f"{case.profile}_{rid}")
        summary = yaml.safe_load((rdir / "out" / "summary.yaml").read_text())
        pr = read_profile(rdir / "out" / "profiles_0.csv")
        exact = {"psi": ex["psi"](x, tf) + 0 * x, "v": ex["v"](x, tf) + 0 * x}
        exact["u"] = exact["psi"] - exact["v"]
        row = {"case_id": case.case_id, "run_id": rid, "variant": "revised", **model.columns(), "q1": model.q,
               "N": N, "h": 1.0 / N, "dtau_solver": dt, "steps": steps, "tau_final": tf,
               "bc": "no-flux M_xi=0 (exact for the manufactured fields)", "stop_reason": summary["stop_reason"]}
        for f in FIELDS:
            e = pr[f] - exact[f]
            row[f"L1_{f}"] = float(np.sum(np.abs(e)) / N)
            row[f"L2_{f}"] = float(np.sqrt(np.sum(e * e) / N))
            row[f"Linf_{f}"] = float(np.abs(e).max())
        rows.append(row)
        print(f"  [{case.case_id}] N={N}: {summary['stop_reason']} L2 psi={row['L2_psi']:.3e}", flush=True)

    for i, r in enumerate(rows):
        for f in FIELDS:
            for k in ("L1", "L2", "Linf"):
                r[f"order_{k}_{f}"] = (math.log(rows[i - 1][f"{k}_{f}"] / r[f"{k}_{f}"]) / math.log(2)
                                       if i else float("nan"))
    case.dump("convergence_revised", rows)

    fmt_p = lambda v: "---" if math.isnan(v) else f"{v:.3f}"
    tex = [f"{r['N']:>4} & " + " & ".join(f"{r[f'L2_{f}']:.3e} & {fmt_p(r[f'order_L2_{f}'])}" for f in FIELDS)
           for r in rows]
    case.table(cfg["table_name"], "r S[table-format=1.3e-1] c S[table-format=1.3e-1] c S[table-format=1.3e-1] c",
               r"$N$ & {$\|e_\Psi\|_{L^2}$} & $p$ & {$\|e_U\|_{L^2}$} & $p$ & {$\|e_V\|_{L^2}$} & $p$",
               tex, [{"N": r["N"], **{f"L2_{f}": r[f"L2_{f}"] for f in FIELDS},
                      **{f"p_{f}": r[f"order_L2_{f}"] for f in FIELDS}} for r in rows],
               caption=f"Revised MMS convergence, {cfg['latex_label']}")

    # Reconciliation: printed table and legacy CSV.
    printed = {int(k): v for k, v in cfg["historical"].get("manuscript_table", {}).items()}
    order_in_print = cfg["historical"].get("printed_order", ["psi", "u", "v"])
    legacy = {int(r["n"]): r for r in case.legacy_csv("legacy_csv") if r["case"] == cfg["historical"]["legacy_case"]}
    recon = []
    for r in rows:
        rec = {"N": r["N"]}
        for f in FIELDS:
            rec[f"L2_{f}_revised"] = r[f"L2_{f}"]
            if r["N"] in printed:
                pv = printed[r["N"]][order_in_print.index(f)]
                rec[f"L2_{f}_printed"] = pv
                rec[f"rel_diff_{f}_vs_printed"] = abs(r[f"L2_{f}"] - pv) / pv
            if r["N"] in legacy:
                lv = float(legacy[r["N"]][f"l2_{f}"])
                rec[f"L2_{f}_legacy_csv"] = lv
                rec[f"rel_diff_{f}_vs_legacy"] = abs(r[f"L2_{f}"] - lv) / lv
        recon.append(rec)
    case.dump("reconciliation", recon)

    acc = cfg["acceptance"]
    orders = [r[f"order_L2_{f}"] for r in rows[1:] if r["N"] >= acc["min_order_from_N"] for f in FIELDS]
    checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows),
              f"observed_L2_orders_gt_{acc['min_order']}": bool(orders) and min(orders) > acc["min_order"]}
    max_vs_print = max((v for rec in recon for k, v in rec.items() if k.startswith("rel_diff") and "printed" in k),
                       default=float("nan"))
    max_vs_legacy = max((v for rec in recon for k, v in rec.items() if k.startswith("rel_diff") and "legacy" in k),
                        default=float("nan"))
    claims = {"second-order convergence for Psi, U, V (p ~ 2 from N = 16)": bool(orders) and min(orders) > 1.95}
    if printed and case.profile == "production":
        claims["printed L2 errors reproduced (rel. diff < 1%)"] = max_vs_print < 1e-2
    md = "\n".join([
        "## Revised convergence (L2)", "",
        md_table(["N", "L2_psi", "order_L2_psi", "L2_u", "order_L2_u", "L2_v", "order_L2_v"], rows,
                 {k: "{:.4e}" if k.startswith("L2") else "{:.3f}" for k in
                  ("L2_psi", "L2_u", "L2_v", "order_L2_psi", "order_L2_u", "order_L2_v")}),
        "", f"Max relative difference vs printed table: {max_vs_print:.2e}; vs legacy CSV: {max_vs_legacy:.2e}.",
        f"q1 = {model.q:.3f}; dtau_micro = {model.tau_micro:.4f} (h_micro/L = {model.h_micro_over_L:.3f} for beta = 1).",
        "", "Source terms used (corrected equations):", f"- S_Psi = exp({built['rate']} tau) * ({built['S_psi']})",
        f"- S_V = exp({built['rate']} tau) * ({built['S_v']})", f"- S_M = p S_Psi - q S_V = exp({built['rate']} tau) * ({built['S_m']})",
    ])
    case.finish(checks, claims, md, extra={"model": model.columns()})
