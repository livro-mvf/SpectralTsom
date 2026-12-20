"""S05 — composite sensitivity figure (main text). Reads verified S01-S04 outputs only.

    python3 run.py
"""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

CASE = Path(__file__).resolve().parent
ROOT = CASE.parent
sys.path.insert(0, str(ROOT / "_shared" / "python"))
import numpy as np                                      # noqa: E402
import yaml                                             # noqa: E402

from tsomc import plotting as P                         # noqa: E402
from tsomc.runner import sha256, write_manifest         # noqa: E402

cfg = yaml.safe_load((CASE / "config.yaml").read_text())
prof = cfg["profile_source"]
(CASE / "figures").mkdir(exist_ok=True)
(CASE / "data").mkdir(exist_ok=True)

sources, checks, plotted = {}, {}, []


def load(panel):
    src = ROOT / panel["case"] / panel["file"]
    man = json.loads((ROOT / panel["case"] / f"manifest_{prof}.json").read_text())
    checks[f"{panel['case']} production manifest PASS"] = man["status"] == "PASS"
    sources[str(src.relative_to(ROOT))] = {"sha256": sha256(src), "source_manifest_status": man["status"]}
    groups = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open(src)):
        for k, v in r.items():
            try:
                groups[float(r["value"])][k].append(float(v))
            except ValueError:
                pass
    return {v: {k: np.array(a) for k, a in d.items()} for v, d in sorted(groups.items())}


P.setup()
fig, axs = P.plt.subplots(2, 2, figsize=(7.2, 5.6))
for (pid, panel), ax in zip(cfg["panels"].items(), axs.flat):
    data = load(panel)
    vals = list(data)
    cols = P.ordinal(len(vals))
    for i, v in enumerate(vals):
        d = data[v]
        st = dict(color=cols[i], ls=P.STYLES[i], label=rf"${panel['key']}={v:g}$")
        if panel["quantity"] == "profile":
            sel = np.isclose(d["tau"], panel["tau"])
            x, y = d["x"][sel], d["psi"][sel]
            ax.plot(x, y, **st)
        else:
            t = d["tau"]
            sel = t > 0
            if panel["quantity"] == "retained_fraction":
                y = d["retained_fraction_global"]
                ax.plot(t[sel], y[sel], **st)
                ax.plot(t[sel], d["retained_fraction_exact"][sel], color=P.INK2, lw=0.6, ls=":")
            elif panel["quantity"] == "spreading_rate":
                y = d["half_dsigma2_dtau"]
                ax.plot(t[sel], y[sel], **st)
                early = sel & (t < 2e-2)
                ax.plot(t[early], d["half_dsigma2_dtau_F3_unbounded"][early], color=P.INK2, lw=0.6, ls=":")
            elif panel["quantity"] == "relaxation":
                y = d["relax_norm"]
                ax.plot(t[sel], y[sel], **st)
            x = t[sel]
            y = y[sel]
        plotted += [{"panel": pid, "case": panel["case"], "value": v, "x": float(a), "y": float(b)}
                    for a, b in zip(x, y)]
    ax.legend(loc="upper right" if pid == "b" else "best", fontsize=6.5, handlelength=2.2)
    P.panel_label(ax, panel["title"])

a, b, c, d = axs.flat
a.set_xscale("log"); a.set_xlabel(r"$\tau$"); a.set_ylabel(r"retained fraction $\int V\,d\xi/\int\Psi\,d\xi$")
a.text(0.03, 0.55, r"dotted: exact $(1-\phi)(1-e^{-\Lambda\tau})$", transform=a.transAxes, fontsize=6.5, color=P.INK2)
b.set_xscale("log"); b.set_xlabel(r"$\tau$"); b.set_ylabel(r"spreading rate $\frac{1}{2}\,d\sigma^2/d\tau$")
b.text(0.03, 0.12, "dotted: identity F3 (unbounded)\nlate decay: finite domain", transform=b.transAxes,
       fontsize=6.5, color=P.INK2)
c.set_xlabel(r"$\xi$"); c.set_ylabel(r"$\Psi(\xi,\,\tau=0.05)$")
d.set_xscale("log"); d.set_yscale("log"); d.set_xlabel(r"$\tau$")
d.set_ylabel(r"$\|M_\theta-\phi\Psi\|\,/\,\|M_{\theta,0}-\phi\Psi_0\|$")
fig.tight_layout()
P.save(fig, CASE / "figures", "fig_sensitivity_composite")

with open(CASE / "data" / "plotted_values.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(plotted[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(plotted)
status = "PASS" if all(checks.values()) else "FAIL"
(CASE / "config.yaml").touch()
write_manifest(CASE, {"case_id": "S05", "latex_label": cfg["latex_label"], "profile": "production", "status": status,
                      "checks": checks, "sources": sources, "command": "python3 S05_Composite_sensitivity/run.py"})
print(status, checks)
