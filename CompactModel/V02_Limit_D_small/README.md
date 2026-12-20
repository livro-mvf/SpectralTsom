# V02 — Limit 𝒟_θ → small (near-hyperbolic regime)

**Purpose.** With α = 1 − ε and θ = ε (or θ = 1 − ε), C_θ → 1 and 𝒟_θ = 1 − αC_θ = O(ε). Never α = 1, never θ ∈ {0, 1}. As 𝒟 → 0 the compact system tends to the damped telegraph equation Ψ_ττ + ΛΨ_τ = ΛφΨ_ξξ, with Fourier polynomial λ² + (Λ + 𝒟k²)λ + Λφk² = 0.

## Design

- **(a) Single Fourier modes**, k ∈ {1, 4, 16}, with V₀ = 0, N = 64, δτ = 10⁻³, τ = 0.5. Two comparisons:
  - against the **exact implicit-Euler evolution of the mode**, a 2×2 recurrence that tests the implementation to round-off;
  - against the **exact continuum mode** exp(τA), which measures the discretisation error. This error must stay bounded and saturate as ε → small: high modes become oscillatory, so the error depends on δτ·ω and not on ε.
- **(b) Smooth MMS** (no-flux). The spatial order is measured at every ε.
- **(c) Energy.** With Ψ₀ = sin²πξ and V₀ = 0, the energy tends to (2/3)φ F(0), with no growth beyond round-off.
- **(d)** Minima of Ψ, U and V, and the condition number of the operator.

## Acceptance

Modes match the exact implicit-Euler evolution to < 10⁻¹²; the continuum error is < 10⁻³ and saturates; MMS order > 1.9; the energy limit holds to 10⁻⁸; no growth.

## Run

```bash
python3 run.py --profile smoke        # quick
python3 run.py --profile production
python3 run.py --profile production --resume   # re-evaluate without re-running
```

## Outputs

| File | Content |
|---|---|
| `data/*_<profile>.csv` | One row per run, with the standard columns (case_id, run_id, variant, θ, α, ρ, φ, σ, C_θ, 𝒟_θ, Λ_θ, Δτ_micro, δτ_solver, N, h, τ_final, bc, stop_reason) plus `eps` and the test metrics |
| `tables/*_<profile>.{csv,tex}` | Summary table |
| `figures/*_<profile>.{pdf,png}` | Metric vs ε (log-log, with the expected slope) or vs the discretisation parameter |
| `RESULTS_<profile>.md` | Checks and key numbers (generated) |
| `manifest.json`, `manifest_<profile>.json` | Hashes, environment, verdict |
| `runs/`, `logs/` | Raw solver input and output, and logs |

**Rule.** No model parameter is ever exactly 0, and none is exactly 1 when that would zero another coefficient. Limits are approached with ε ∈ {1e−2, 1e−3, 1e−4, 1e−6, 1e−8}. Tolerances were fixed before the production run. Any change made after the smoke run is documented in `config.yaml`.
