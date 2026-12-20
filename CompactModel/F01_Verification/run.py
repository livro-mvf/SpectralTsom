"""F01 — verification and stability figure (main text). Reads verified C01-C03, C05-C07 outputs only.

    python3 run.py
"""
import csv
import json
import sys
from pathlib import Path

CASE = Path(__file__).resolve().parent
ROOT = CASE.parent
sys.path.insert(0, str(ROOT / "_shared" / "python"))
import numpy as np                                      # noqa: E402
import yaml                                             # noqa: E402

from tsomc import plotting as P                         # noqa: E402
from tsomc.runner import read_csv, sha256, write_manifest  # noqa: E402

cfg = yaml.safe_load((CASE / "config.yaml").read_text())
prof = cfg["profile_source"]
(CASE / "figures").mkdir(exist_ok=True)
(CASE / "data").mkdir(exist_ok=True)
CAT5 = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]     # validated categorical order (light)
MARKERS = ["o", "s", "^", "D", "v"]
sources, checks, plotted = {}, {}, []


def register(case, rel):
    src = ROOT / case / rel
    man = json.loads((ROOT / case / f"manifest_{prof}.json").read_text())
    checks[f"{case} production manifest PASS"] = man["status"] == "PASS"
    sources[str(src.relative_to(ROOT))] = {"sha256": sha256(src), "source_manifest_status": man["status"]}
    return src


P.setup()
fig, (a, b) = P.plt.subplots(1, 2, figsize=(7.2, 3.0))

orders = {}
for i, (name, s) in enumerate(cfg["mms_sets"].items()):
    rows = list(csv.DictReader(open(register(s["case"], s["file"]))))
    N = np.array([float(r["N"]) for r in rows])
    e = np.array([float(r["L2_psi"]) for r in rows])
    q1 = float(rows[0]["q1"])
    orders[name] = float(rows[-1]["order_L2_psi"])
    a.loglog(N, e, color=CAT5[i], marker=MARKERS[i], ms=5, mfc="white", mew=1.2, lw=1.2,
             zorder=10 if name == "P1" else 3, label=rf"{name} ($q^{{(1)}}={q1:.1f}$)")
    plotted += [{"panel": "a", "series": name, "N": n, "L2_psi": v} for n, v in zip(N, e)]
Nref = np.array([16, 512])
a.loglog(Nref, 2.5e-3 * (Nref / 16.0) ** -2, color=P.INK2, lw=0.8, ls="--")
a.text(70, 2.5e-3 * (70 / 16.0) ** -2 * 1.6, "slope $-2$", color=P.INK2, fontsize=7, rotation=-30)
a.set_xlabel(r"$N$")
a.set_ylabel(r"$\|\Psi_h-\Psi_{\mathrm{mms}}\|_{L^2}$ at $\tau=1$")
a.legend(loc="lower left", fontsize=6.5)
P.panel_label(a, "(a) MMS convergence, $\\theta=1$")

en = cfg["energy"]
cols = P.ordinal(len(en["thetas"]))
for i, th in enumerate(en["thetas"]):
    d = read_csv(register(en["case"], en["run_pattern"].format(theta=th)))
    t, F = d["tau"], d["energy"] / d["energy"][0]
    excess = F - 2 * en["phi"] / 3
    sel = (t > 0) & (excess > 1e-9)          # below ~1e-9: discrete-equilibrium offset and round-off
    b.plot(t[sel], excess[sel], color=cols[i], ls=P.STYLES[i], label=rf"$\theta={th:g}$")
    checks[f"theta={th:g}: F(tau_f)/F(0) = (2/3) phi within 1e-8"] = abs(F[-1] - 2 * en["phi"] / 3) < 1e-8
    plotted += [{"panel": "b", "series": f"theta={th:g}", "tau": tt, "energy_ratio": ff} for tt, ff in zip(t[sel], F[sel])]
b.set_xscale("log")
b.set_yscale("log")
b.set_xlabel(r"$\tau$")
b.set_ylabel(r"$[\mathcal{F}^h(\tau)-\mathcal{F}^h_{\mathrm{eq}}]/\mathcal{F}^h(0)$")
b.text(0.03, 0.03, r"$\mathcal{F}^h_{\mathrm{eq}}=\frac{2}{3}\phi\,\mathcal{F}^h(0)$; curves cut at $10^{-9}$ (discretisation floor)",
       transform=b.transAxes, fontsize=6.5, color=P.INK2)
b.legend(loc="lower left", bbox_to_anchor=(0.0, 0.1), fontsize=6.5)
P.panel_label(b, "(b) free energy, all orderings")
fig.tight_layout()
P.save(fig, CASE / "figures", "fig_verification")

keys = sorted({k for r in plotted for k in r}, key=lambda k: ["panel", "series"].index(k) if k in ("panel", "series") else 9)
with open(CASE / "data" / "plotted_values.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
    w.writeheader()
    w.writerows(plotted)
checks["all MMS finest-pair orders > 1.99"] = min(orders.values()) > 1.99
status = "PASS" if all(checks.values()) else "FAIL"
write_manifest(CASE, {"case_id": "F01", "latex_label": cfg["latex_label"], "profile": "production", "status": status,
                      "checks": checks, "finest_orders_L2_psi": orders, "sources": sources,
                      "command": "python3 F01_Verification/run.py"})
print(status, {k: v for k, v in checks.items() if not v} or "all checks pass", orders)
