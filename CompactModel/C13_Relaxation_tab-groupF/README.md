# C13 — Group F — relaxation from a fully mobile state (`tab:groupF`)

**Manuscript item.** Text/08 Results §(d). Centre ratio at tau = 0, 1, 2, 5 approaches 0.6 with a transient overshoot (0.631 at tau = 1).

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (Group F) | Revised |
|---|---|---|---|
| alpha, rho, Lambda_c | **not stated** (only f_eq = 0.6) | 0.42, 0.28, 2 | legacy |
| C | 0.1024 | **0.5** | 0.5 |
| initial fractions | 0 | 0, 0.3, 1 | 0, 0.3, 1 |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

The table uses initial fraction 0; the other two legacy partitions are kept as additional runs.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C13 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/groupF_revised_<profile>.csv` | centre ratio at sampled times, maximum and its time |
| `tables/tab_groupF_revised_<profile>.{csv,tex}` | table (revised vs printed) |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete.

## Manuscript claims evaluated (reported, never forced)

overshoot above 0.6 near tau = 1; printed values reproduced to 3 decimals; 0.600 at tau = 5. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
