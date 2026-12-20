# S02 — Sensitivity of the compact model to the total exchange fraction sigma = alpha + rho

**Status.** This is a new study, not a manuscript item. Its provisional label `fig:sens_sigma` is recorded in `config.yaml`.

## Design (registered before production)

- **Varied parameter.** `sigma` takes the values {0.2, 0.6, 1.0, 1.4, 1.8}.
- **Fixed parameters.** phi = 0.5, theta = 0.5, dtau_micro = 0.01. The base point is σ = 0.6, φ = 0.5, θ = 0.5 and Δτ_micro = 0.01, which gives α = ρ = 0.3, C_θ = 0.85, 𝒟_θ = 0.745 and Λ_θ = 51.
- **Derived parameters.** alpha = rho = sigma/2; C_theta = 1 - sigma theta(1-theta), D_theta and Lambda_theta = sigma C_theta/dtau change *jointly* — sigma and Lambda are never varied independently. sigma > 1 is admissible (alpha, rho <= 1) and gives q < 0 at theta = 0.5 when sigma > 2 (not reached).
- **Common physical setup (S01–S04).** A normalised Gaussian pulse (σ₀ = 0.04, centred) with V₀ = 0 (fully mobile), no-flux walls `M_ξ = 0`, N = 512 and δτ_solver = 0.1024 h². Profiles are saved at τ ∈ {0.005, 0.05, 0.5}. Diagnostics are written at 400 log-spaced instants plus a uniform stride.
- **Rejection rule.** A value is rejected, and listed in `data/*_rejected_*.csv`, if it implies α or ρ outside [0, 1].

## Exact checks run in every study

- **Total mass** is conserved to round-off: |M^n − M^0| ≤ N_steps · ε · M^0.
- **Retained mass** satisfies ∫V = (1−φ)(1 − (1 + Λδτ)^{−n}). This is the exact implicit-Euler solution of d∫V/dτ = Λ_c − Λ∫V, which holds with V₀ = 0 and no flux. It is checked to 10⁻¹⁰.
- **Early second moment** (τ = 0.005, pulse far from the walls) matches the unbounded identity F3 to within 0.1%.
- **Mesh and time independence.** The most demanding value is rerun at N = 1024 up to τ = 0.05, and both the relative L2 difference of Ψ and the difference in variance must be below 1%.

## Two initial conditions and the positivity criterion (added after the first production run)

The first production run used a narrow pulse (σ₀ = 0.04). In it, V became negative for every value with θ < 1, apart from Δτ_micro = 0.002, while Ψ and U stayed positive. The sign is explained by a local analysis. At τ = 0 the centre of the pulse has V = 0 and

    V_τ = Λ_c Ψ + R_θ A_θ Ψ_ξξ = Ψ (Λ_c − R_θ A_θ / σ₀²),

so V stays non-negative only if

    σ₀² ≥ Δτ_micro (1 − θ)(1 − αθ) / C_θ .

Because Δτ_micro = (β/2)(h_micro/L)², this means that **the pulse must be at least of the order of the microscopic lattice spacing**, which is the very condition under which the continuum description is meaningful. The criterion predicted the sign of min V correctly in **20 of 20** narrow runs.

Each study is therefore run with two initial conditions:

- **`narrow` (σ₀ = 0.04).** This is the registered design. It violates the criterion for most values and documents the loss of positivity.
- **`resolved` (σ₀ = 0.12).** It satisfies the criterion for every value except S04 at Δτ_micro = 0.05 (threshold 0.025). It is the variant recommended for physical interpretation.

The check `positivity_sign_of_V_matches_criterion` is run in both variants. Data files and figures of the resolved variant carry the suffix `_resolved`. The F3 second-moment check is applied only when the walls are at least 5σ away at the check time; otherwise the deviation is reported but not tested.

## Interpretation notes

Separates the effect of sigma through D_theta (spatial redistribution of M) from its effect through Lambda (exchange speed): panel (c) shows the relaxation speed, panel (b) the spreading rate. Independence run: sigma = 1.8 (largest Lambda) at N = 1024.

## Run

```bash
python3 run.py --profile smoke        # N = 128, tau_f = 0.05
python3 run.py --profile production   # N = 512, tau_f = 0.5 (+ N = 1024 independence run)
```

## Outputs

| File | Content |
|---|---|
| `data/sigma_runs_<profile>.csv` | One row per value: all derived parameters, checks, snapshot metrics (variance, ‖M−φΨ‖, centre ratio, range of V/Ψ where Ψ > 10⁻⁶ max Ψ, L2 distance to Fick(φ), minima over all steps) |
| `data/sigma_timeseries_<profile>.csv` | Time series of σ², ½ dσ²/dτ (computed and F3), ‖M−φΨ‖, global and exact retained fraction, centre ratio, minima |
| `data/sigma_profiles_<profile>.csv` | Profiles of Ψ, U, V, M and V/Ψ at the snapshots |
| `data/sigma_independence_<profile>.csv` | Comparison between N = 512 and N = 1024 |
| `figures/fig_sensitivity_sigma_<profile>.{pdf,png}` | (a) Ψ at τ = 0.05; (b) spreading rate with the F3 prediction dotted; (c) departure from local equilibrium; (d) retained fraction |
| `RESULTS_<profile>.md` | Auto-generated summary of checks and key numbers |
| `manifest.json` | Hashes, environment, run list and verdict |
| `runs/`, `logs/` | Raw solver input and output, and logs |

Every data row carries the standard columns: case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, Lambda_c, Lambda_r, p, q, dtau_micro, h_micro_over_L, N, h, dtau_solver, steps, tau_final, bc and stop_reason.

**Figure colours.** The figures use the validated one-hue ordinal ramp (blue, light to dark) together with distinct line styles, so the series can be told apart without relying on colour.
