# V07 — Continuity at θ → ε and θ → 1 − ε

**Purpose.** α = 0.3, ρ = 0.4, Δτ_micro = 0.02. The references are θ = 10⁻¹² and θ = 1 − 10⁻¹², never exactly 0 or 1.

## Design

- **Setup.** Normalised Gaussian with σ₀ = 0.12, V₀ = 0, N = 256, τ = 0.05.
- **Differences.** The relative L2 differences of Ψ, U and V from the endpoint reference must be O(ε). C_θ, 𝒟_θ and Λ_θ vary continuously, and R_θ → 0 as θ → 1, where V loses its spatial term.
- **No special case.** There is no special-case code path for Model A or Model B; both are reached continuously.

## Acceptance

Difference slope ∈ [0.9, 1.1] for Ψ, U and V at both ends.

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
