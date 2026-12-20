# C07 — MMS convergence, set A2 (`tab:conv_A2`)

**Manuscript item.** Text/08 Code verification §(b) (second copy). Second-order convergence for A2 (alpha=0.3, rho=0.4, Lambda_c=1, Lambda_r=4/3, q1=0.3), N=8..512, tau_f=1.

## Parameters: manuscript vs legacy code vs revised

As C01; legacy NewPaperPsiV Group A (+q). Contrary to A1 (C06), q1 != 0 so the sign is active.

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

As C01.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C07 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/convergence_revised_<profile>.csv` | errors and orders |
| `data/reconciliation_<profile>.csv` | revised vs printed vs legacy |
| `tables/tab_conv_A2_revised_<profile>.{csv,tex}` | table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

as C01.

## Manuscript claims evaluated (reported, never forced)

as C01. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
