# C15 — Localised-pulse benchmark (`tab:pulse`)

**Manuscript item.** Text/08 §(f), Table `tab:pulse`: 9 cases (P1a–P3c), θ = 1, Gaussian Ψ₀ (σ₀ = 0.04, μ = 0.5), V₀ = 0, N = 512, τ_f = 5·10⁻³, δτ_solver = 0.1024 h² (12 800 steps), no-flux walls.

## Variants

- **revised.** Corrected equations (`−q`), compact solver `tsomc_run`. Λ_r = Λ_c ρ/α, which implies Δτ_micro = α/Λ_c. Minima of Ψ, U and V are recorded **at every step**; the legacy code recorded them at the final time only.
- **historical_legacy.** The legacy `+q` equations, solved with the independent Python solver (`_shared/python/tsomc/reference.py`). It is used only to reconcile against the published numbers.
- **independence.** The revised model at N = 1024 with the same C.

## Run

```bash
python3 run.py --profile smoke        # N = 128 / 256, seconds
python3 run.py --profile production   # N = 512 / 1024, about 1 min
```

## Outputs

| File | Content |
|---|---|
| `data/pulse_revised_<profile>.csv` | One row per case, with every parameter column and all diagnostics |
| `data/pulse_historical_legacy_<profile>.csv` | The `+q` rerun against `programs/newpaper/pulse_results/pulse_summary.csv` and the printed values |
| `data/independence_<profile>.csv` | N = 512 vs N = 1024 |
| `data/profile_final_<case>_<profile>.csv` | Final profiles of Ψ, M, V and U |
| `tables/tab_pulse_revised_<profile>.{csv,tex}` | Revised table |
| `manifest.json` | Checks, manuscript-claim evaluation, hashes and environment |

## Fickian references

- **ε_F vs Fick(1 − α)** uses the manuscript's reference. It is computed both with the legacy reference CSV and with an exact image solution.
- **ε_F vs Fick(φ)** uses the equilibrium diffusivity. In this run Λτ_f ≤ 0.07, so the pulse is still in the early, non-equilibrium regime, and Fick(φ) is **not** the relevant reference.
- **Variance vs identity F3** uses `σ² = σ₀² + 2φτ + 2(p−φ)(1−e^{−Λτ})/Λ` (review F3). This is the exact transient reference, and the revised variances match it to ≤ 8·10⁻⁷ relative.
