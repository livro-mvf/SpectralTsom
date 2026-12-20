# C01 — MMS convergence, set P1 (`tab:mms_P1`)

**Manuscript item.** Text/07 §(c) (first copy of Code verification). Second-order spatial convergence of Psi, V, U for P1 (alpha=0.2, rho=0.3, Lambda_c=5, Lambda_r=7.5), theta=1, N=8..256, tau_f=1, C=0.1024.

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy code (MMSPsiV R1a) | Revised |
|---|---|---|---|
| equation | -q (as written) | **+q** | -q |
| S_V | -1/2 (1+alpha-rho) e^{-tau} g (wrong) | 1/2 (Lambda_r-Lambda_c-1) e^{-tau} g | same as legacy (correct) |
| S_Psi | -e^{-tau}[g + (1-alpha+rho)/2 g''] | built for +q | as manuscript (correct for -q) |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

Printed errors cannot be reproduced: they belong to the +q equation (different operator and source). The convergence *order* is the meaningful comparison.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C01 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/convergence_revised_<profile>.csv` | L1/L2/Linf errors and orders of Psi, U, V |
| `data/reconciliation_<profile>.csv` | Revised vs printed vs legacy CSV |
| `tables/tab_mms_P1_revised_<profile>.{csv,tex}` | Manuscript-style table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete; observed L2 orders of Psi, U, V > 1.9 for N >= 16.

## Manuscript claims evaluated (reported, never forced)

second-order convergence; printed errors reproduced (<1%). A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
