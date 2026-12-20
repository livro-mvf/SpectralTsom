# C09 — Group E — second moment (`tab:groupE`)

**Manuscript item.** Text/08 Results §(a). sigma^2(tau_f) of a Gaussian pulse (sigma0=0.04, V0=0, tau_f=1e-2) for alpha in {0.1,0.3,0.5,0.7}, rho=0.3, Lambda_c=2, compared with sigma0^2 + 2(1-alpha)tau_f; claim D_eff = 1-alpha independent of rho and exchange.

## Parameters: manuscript vs legacy code vs revised

| | Manuscript | Legacy (Group E) | Revised |
|---|---|---|---|
| N, C | 256, 0.1024 | **512, 0.5** | 512, 0.5 |
| Lambda_r (E4) | rho/alpha ratio | 0.857 (rounded) | exact 6/7 |
| equation | | +q | -q |

**Revised model (all cases).** Corrected equations (derived sign `-q`), solved in the compact (Psi, M_theta) form with the auxiliary V equation (`_shared/src/tsomc_run.cpp`, bgclib TSOMCompact), implicit Euler, physical no-flux `M_xi = 0`. Lambda_r = Lambda_c rho/alpha, so each historical (alpha, Lambda_c) defines dtau_micro = alpha C_theta / Lambda_c. Infrastructure validation: `_reports/validation_report.md`.

## Notes

References: Fick(1-alpha) (manuscript), Fick(phi) (equilibrium), and the transient identity F3 sigma^2 = sigma0^2 + 2 phi tau + 2(p-phi)(1-e^{-Lambda tau})/Lambda (exact for an unbounded domain; residual wall effects ~1e-4 here).

## Run

```bash
python3 run.py --profile smoke        # quick check (coarse, short)
python3 run.py --profile production   # manuscript settings
python3 run.py --profile production --resume   # re-evaluate without re-running finished runs
```
or from `CompactModel/`: `python3 run_all.py --case C09 --profile production`.

## Outputs

| File | Content |
|---|---|
| `data/groupE_revised_<profile>.csv` | variance and all references, spreading rate at tau_f vs F3 |
| `tables/tab_groupE_revised_<profile>.{csv,tex}` | table |
| `RESULTS_<profile>.md` | Auto-generated summary: checks, manuscript claims evaluated on the revised model, key numbers |
| `manifest.json` | Config/output SHA-256, executable and library hashes, environment, run list, verdict |
| `runs/<profile>_<run_id>/` | Per-run solver input (`run.yaml`, `ic.csv`) and raw output (`out/summary.yaml`, `out/diagnostics.csv`, `out/profiles_k.csv`) |
| `logs/` | stdout/stderr of every solver run and of the driver |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc, stop_reason.

## Acceptance checks (numerical correctness)

all runs complete; variance matches identity F3 within 0.2%.

## Manuscript claims evaluated (reported, never forced)

agreement within 0.5% of Fick(1-alpha); spreading rate equals 1-alpha. A claim marked *not supported* in `RESULTS_<profile>.md` is a finding about the manuscript, not a code failure.
