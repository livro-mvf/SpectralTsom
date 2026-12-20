"""Campaign summary: reads every case manifest and writes _reports/campaign_summary.csv.

    python3 CompactModel/_shared/tools/summarize.py [--profile production]

One row per case and per evaluated item (numerical check or manuscript claim), with
status PASS / FAIL / BLOCKED / NOT_RUN, plus a console report with the exact command
that reproduces each case.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", default="production")
    args = ap.parse_args()
    reg = yaml.safe_load((ROOT / "cases_manifest.yaml").read_text())["cases"]
    rows, counts = [], {"planned": 0, "implemented": 0, "executed": 0, "pass": 0, "fail": 0, "blocked": 0,
                        "claims_supported": 0, "claims_not_supported": 0}
    report = []
    for cid, c in reg.items():
        counts["planned"] += 1
        folder = ROOT / c["folder"]
        man = folder / "manifest.json"
        cmd = f"python3 {c['folder']}/run.py --profile {args.profile}"
        if not (folder / "run.py").exists():
            status = "BLOCKED" if c.get("status") == "blocked" else "NOT_RUN"
            counts["blocked"] += status == "BLOCKED"
            rows.append({"case_id": cid, "folder": c["folder"], "latex_label": c["label"], "item": "-",
                         "kind": "case", "status": status, "detail": c.get("reason", ""), "command": cmd})
            report.append(f"{cid:4} {status:8} {c['label']}")
            continue
        counts["implemented"] += 1
        m = json.loads(man.read_text()) if man.exists() else None
        if not m or m.get("profile") != args.profile:
            rows.append({"case_id": cid, "folder": c["folder"], "latex_label": c["label"], "item": "-",
                         "kind": "case", "status": "NOT_RUN", "detail": f"no {args.profile} manifest", "command": cmd})
            report.append(f"{cid:4} NOT_RUN  {c['label']}  ({cmd})")
            continue
        counts["executed"] += 1
        counts["pass" if m["status"] == "PASS" else "fail"] += 1
        rows.append({"case_id": cid, "folder": c["folder"], "latex_label": c["label"], "item": "case verdict",
                     "kind": "case", "status": m["status"], "detail": "", "command": cmd})
        for k, v in m.get("checks", {}).items():
            rows.append({"case_id": cid, "folder": c["folder"], "latex_label": c["label"], "item": k,
                         "kind": "numerical check", "status": "PASS" if v else "FAIL", "detail": "", "command": cmd})
        ns = 0
        for k, v in (m.get("manuscript_claims_revised") or {}).items():
            counts["claims_supported" if v else "claims_not_supported"] += 1
            ns += not v
            rows.append({"case_id": cid, "folder": c["folder"], "latex_label": c["label"], "item": k,
                         "kind": "manuscript claim", "status": "SUPPORTED" if v else "NOT_SUPPORTED",
                         "detail": "evaluated on the revised model", "command": cmd})
        report.append(f"{cid:4} {m['status']:8} {c['label']:34} claims not supported: {ns}   {cmd}")
    out = ROOT / "_reports" / "campaign_summary.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("\n".join(report))
    print(f"\nCases: planned {counts['planned']}, implemented {counts['implemented']}, executed ({args.profile}) "
          f"{counts['executed']}, PASS {counts['pass']}, FAIL {counts['fail']}, blocked {counts['blocked']}.")
    print(f"Manuscript claims evaluated: supported {counts['claims_supported']}, "
          f"not supported {counts['claims_not_supported']}.")
    print(f"-> {out.relative_to(ROOT.parent)}")


if __name__ == "__main__":
    main()
