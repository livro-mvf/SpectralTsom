# C08 — Discrete mass conservation, Text/08 (`tab:mass_conservation`, second copy)

**Manuscript item.** Text/08 Code verification §(c). Unforced runs for A1 and A2, theta=1, N=8..512, tau_f=1, C=0.1024; per-step drift O(eps).

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (NewPaperPsiV Group A) | Revised |
|---|---|---|---|
| IC | not stated | Psi0 = sin^2, V0 = 0 | legacy IC |
| tau_f | 1 | **5** (CSV steps = 5x printed) | 1 |
| per-step column | |e|/N_steps | — | recomputed |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

The printed per-step column is ~1000x larger than max/N_steps (audit C5); printed A2 rows N=32, 128 are missing.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C08 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/mass_conservation_revised_<profile>.csv` | drifts |
| `data/reconciliation_<profile>.csv` | vs legacy and printed (consistency flags) |
| `tables/tab_mass_conservation_sec8_revised_<profile>.{csv,tex}` | table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete; max drift <= N_steps * eps * M^0 (see C04).

## Manuscript claims evaluated (reported, never forced)

per-step drift O(eps). A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
