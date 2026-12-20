"""C12 — Group D exchange timescale (tab:groupD). See README.md.

    python3 run.py [--profile smoke|production] [--resume]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_shared" / "python"))
import numpy as np                                                     # noqa: E402

from tsomc.cases import Case, md_table, sin2                           # noqa: E402
from tsomc.params import Model                                         # noqa: E402

case = Case(__file__)
cfg, c = case.cfg, case.cfg["common"]
N, tf, t_text = case.p("N"), case.p("tau_final"), case.p("text_tau_f")
x = (np.arange(N) + 0.5) / N
legacy = {rw["case"]: rw for rw in case.legacy_csv("legacy_csv")}
rows = []
for name, lc in cfg["lambdas"].items():
    model = Model.from_lambda_c(c["alpha"], c["rho"], c["theta"], lc)
    target = c["target_fraction"] * (1 - model.phi)
    r = case.run(name, model, N, tf, c["C"], sin2(x), np.zeros(N), snapshot_times=[t_text, tf],
                 diag_log_points=400, centre_ratio_target=target)
    t95 = r.summary["centre_ratio_first_crossing_tau"]
    pr5, prf = r.profiles
    L = legacy.get(name)
    e = r.diag["energy"]
    rows.append(case.row(r, tau_ex=1 / model.Lambda, t95=t95 if t95 >= 0 else None, t95_times_Lambda=t95 * model.Lambda if t95 >= 0 else None,
                         centre_ratio_at_text_tau_f=float(pr5["v"][N // 2] / pr5["psi"][N // 2]),
                         centre_ratio_final=float(prf["v"][N // 2] / prf["psi"][N // 2]),
                         energy_ratio_final=float(e[-1] / e[0]),
                         legacy_t95=float(L["t95"]) if L else None,
                         legacy_final_ratio=float(L["final_center_ratio"]) if L else None,
                         printed_t95=cfg["historical"]["printed"][name][0],
                         printed_final_ratio=cfg["historical"]["printed"][name][1]))
case.dump("groupD_revised", rows)
fmt = lambda v, f: "---" if v is None else format(v, f)   # t95 not reached within tau_f
case.table("tab_groupD_revised", "lcccccc",
           r"Case & $\Lambda_c$ & $\tau_{\mathrm{ex}}$ & $t_{95}$ & $t_{95}\Lambda$ & Ratio at $\tau=5$ & Ratio at $\tau=10$",
           [f"{r['run_id']} & {r['Lambda_c']:g} & {r['tau_ex']:.3f} & {fmt(r['t95'], '.4g')} & {fmt(r['t95_times_Lambda'], '.3f')} & "
            f"{r['centre_ratio_at_text_tau_f']:.4f} & {r['centre_ratio_final']:.4f}" for r in rows],
           [{k: r[k] for k in ("run_id", "Lambda_c", "Lambda_r", "tau_ex", "t95", "t95_times_Lambda",
                               "centre_ratio_at_text_tau_f", "centre_ratio_final", "legacy_t95", "printed_t95")}
            for r in rows], caption="Group D revised")
ok = [r for r in rows if r["t95"] is not None]
prod = [r["t95_times_Lambda"] for r in ok]
checks = {"all_runs_completed": all(r["stop_reason"] == "completed" for r in rows)}
if not case.smoke:   # the short smoke horizon does not reach t95 for slow exchange
    checks["t95_found_for_all_cases"] = len(ok) == len(rows)
claims = {"t95 decreases monotonically as Lambda increases": all(a["t95"] > b["t95"] for a, b in zip(ok, ok[1:])),
          "t95 proportional to tau_ex (t95*Lambda within +-20% of its mean)": bool(prod) and
              max(abs(p - np.mean(prod)) / np.mean(prod) for p in prod) < 0.2,
          "D1 has not converged by tau = 5 (centre ratio < 0.4995)": rows[0]["centre_ratio_at_text_tau_f"] < 0.4995,
          "printed t95 reproduced within 5%": len(ok) == len(rows) and all(abs(r["t95"] - r["printed_t95"]) / r["printed_t95"] < 0.05 for r in ok)}
md = "\n".join(["## Revised exchange timescale", "",
                md_table(["run_id", "Lambda_c", "tau_ex", "t95", "t95_times_Lambda", "centre_ratio_at_text_tau_f",
                          "centre_ratio_final", "legacy_t95", "printed_t95"], rows,
                         {"tau_ex": "{:.3f}", "t95": "{:.4f}", "t95_times_Lambda": "{:.3f}",
                          "centre_ratio_at_text_tau_f": "{:.5f}", "centre_ratio_final": "{:.6f}", "legacy_t95": "{:.4f}"}),
                "", "t95 * Lambda is not constant: for slow exchange the approach to equilibrium at the centre is "
                "limited by the exchange time, for fast exchange by the spatial redistribution of Psi itself."])
case.finish(checks, claims, md)
