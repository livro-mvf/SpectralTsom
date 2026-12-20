# C11 — Group C — equilibrium partition (`tab:groupC`)

**Manuscript item.** Text/08 Results §(b). alpha + rho = 0.6, alpha = 0.1..0.5, Lambda_c = 2: centre ratio V/Psi at tau_f = 10 equals alpha/(alpha+rho) to six figures.

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (Group C) | Revised |
|---|---|---|---|
| N, C | 256, 0.1024 | 256, **0.5** | legacy |
| centre | xi = 0.5 | cell N/2 (xi = 0.502) | cell N/2 |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

Equilibrium values are independent of the q-sign; only the transient differs (q1 = 0.4).

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C11 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/groupC_revised_<profile>.csv` | centre ratio, analytical value, legacy |
| `tables/tab_groupC_revised_<profile>.{csv,tex}` | table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete.

## Manuscript claims evaluated (reported, never forced)

six-figure agreement with alpha/(alpha+rho). A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
