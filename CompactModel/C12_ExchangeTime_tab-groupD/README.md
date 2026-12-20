# C12 — Group D — exchange timescale (`tab:groupD`)

**Manuscript item.** Text/08 Results §(c). alpha = rho = 0.3, Lambda_c = Lambda_r in {0.25,1,5,25}: t95 (first time the centre ratio reaches 95% of 0.5) scales with tau_ex = 1/(Lambda_c+Lambda_r); D1 not converged within tau_f = 5 (ratio 0.497).

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (Group D) | Revised |
|---|---|---|---|
| tau_f | **5** | 10 | 10 (+ ratio at tau = 5) |
| C | 0.1024 | **0.5** | 0.5 |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

The printed t95 = 5.97 > 5 is consistent with the legacy run to tau = 10; the manuscript's tau_f is wrong (audit C6). t95 is detected inside the solver at every step.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C12 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/groupD_revised_<profile>.csv` | t95, t95*Lambda, ratios at tau = 5 and 10, legacy, printed |
| `tables/tab_groupD_revised_<profile>.{csv,tex}` | table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete; t95 found for all cases (production).

## Manuscript claims evaluated (reported, never forced)

t95 decreasing with Lambda; t95 proportional to tau_ex (t95 Lambda within 20%); D1 not converged at tau = 5; printed t95 within 5%. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
