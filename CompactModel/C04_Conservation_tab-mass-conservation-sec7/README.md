# C04 — Discrete mass conservation, Text/07 (`tab:mass_conservation`, first copy)

**Manuscript item.** Text/07 §(d). Unforced run, P1 (alpha=0.2, rho=0.3), theta=1, fast (Lambda_c=20) and slow (0.5) exchange, N=32..512, tau_f=1, C=0.1024; per-step drift |M(tau_f)-M(0)|/N_steps <= 0.3 eps.

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (MMSPsiV R2) | Revised |
|---|---|---|---|
| V0 | alpha/(alpha+rho) Psi0 | **0** | as manuscript |
| Lambda_r | Lambda_c rho/alpha (=30, 0.75) | **= Lambda_c** (20, 0.5) | as manuscript |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

The text says the equilibrium-partition IC 'removes any transient exchange source'; it does not, because M = phi Psi is not invariant when D_theta != phi (review F5) — see relax_l2 columns.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C04 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/mass_conservation_revised_<profile>.csv` | drifts per regime and mesh |
| `data/reconciliation_<profile>.csv` | vs legacy CSV and printed values (incl. per-step consistency flag) |
| `tables/tab_mass_conservation_sec7_revised_<profile>.{csv,tex}` | table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete; max |M^n - M^0| <= N_steps * eps * M^0 (round-off criterion; a fixed 1e-10 tolerance was replaced on 2026-10-10 because it ignores accumulation over 2.56e6 steps — documented in config.yaml).

## Manuscript claims evaluated (reported, never forced)

per-step drift <= 0.3 eps; max drift grows with N. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
