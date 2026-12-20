# C05 — Stability for theta != 1 (text claims)

**Manuscript item.** Text/07 §(e), Text/08 §(d), Group G3. Claim: theta = 1/2 diverges (energy rises from step 544, mass O(1e135) at tau ~ 0.01); therefore only theta = 1 is stable and all physical experiments use theta = 1.

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy | Revised |
|---|---|---|---|
| equation | -q | **+q** | -q |
| Lambda | Lambda_c = 2 fixed | Lambda_c = 2 fixed | dtau_micro = 0.1 fixed (Lambda_theta = sigma C_theta/0.1; equals Lambda_c = 2 at theta = 1) |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

Parts: (A) spectrum of the semi-discrete operators over all resolved modes for theta in [0,1] (derived vs legacy); (B) revised runs theta in {0, 1/4, 1/2, 3/4, 1}, N=256, C=0.1, tau_f=5; (C) independent Python reproduction of the legacy +q divergence at theta = 1/2 for C = 0.1 and 0.025; (D) figure.

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C05 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/spectral_<profile>.csv` | max Re lambda (derived, legacy) and eigenvalues of the legacy diffusion matrix vs theta |
| `data/revised_runs_<profile>.csv` | revised runs: energy ratio vs (2/3)phi, increments, minima |
| `data/legacy_divergence_<profile>.csv` | first energy increase and divergence step/time of the +q system |
| `tables/tab_stability_revised_<profile>.{csv,tex}` | summary table |
| `figures/fig_stability_<profile>.{pdf,png}` | (a) spectrum, (b) revised energy for all theta, (c) legacy vs derived at theta = 1/2 |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

revised runs complete for all theta, mass conserved, energy ratio -> (2/3)phi; spectrum of the derived operator strictly negative for all theta; the +q system reproduces the reported energy increase (and, at N = 256, the divergence).

## Manuscript claims evaluated (reported, never forced)

theta = 1/2 diverges; theta = 1 is the only stable splitting; reducing dtau delays the divergence. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
