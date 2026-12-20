# C14 — Group G — discrete free energy (`tab:groupG`)

**Manuscript item.** Text/08 Results §(e). F^h = (h/2) sum(U^2 + (rho/alpha) V^2) decreases monotonically (0 steps with dF > 0) for G1, G2 at theta = 1 and tends to (2/3) phi F(0); G3 (theta = 1/2) diverges.

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (Group G) | Revised |
|---|---|---|---|
| C | 0.1024 (default) | **0.1** (3,276,800 steps) | 0.1 |
| Lambda_r (G1) | | 2.667 | exact 8/3 |
| equation | | +q | -q |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

Positive increments ~1e-16 F0 are round-off after convergence; both the strict count and the round-off-relative maximum are reported.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C14 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/groupG_revised_<profile>.csv` | energy ratio, increments, legacy |
| `tables/tab_groupG_revised_<profile>.{csv,tex}` | table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete (including G3); mass conserved; energy ratio = (2/3)phi to 1e-8.

## Manuscript claims evaluated (reported, never forced)

zero increase steps; round-off-level increases; G3 diverges. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
