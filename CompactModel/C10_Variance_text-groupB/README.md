# C10 — Group B — variance (text claim)

**Manuscript item.** Text/08 Results §(a), paragraph 'Group B'. alpha = rho in {0.2,0.3,0.4,0.5}, Lambda_c = Lambda_r = 2, Psi0 = sin^2, V0 = 0: sigma^2(0.1) in {0.0827, 0.0814, 0.0794, 0.0763}; all converge to 1/12.

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (Group B) | Revised |
|---|---|---|---|
| N, C, tau_f | 256, 0.1024, - | 256, **0.5**, 5 | legacy |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

No table in the manuscript; the revised values are a data CSV. 'Second moment at the centre' in the text means the variance of Psi about xi = 0.5.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C10 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/groupB_revised_<profile>.csv` | variance at tau = 0.1, 0.5, 1, 5 (+ legacy, printed) |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete.

## Manuscript claims evaluated (reported, never forced)

sigma^2(0.1) decreasing with alpha; printed values reproduced to 3 decimals; convergence to the discrete uniform variance. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
