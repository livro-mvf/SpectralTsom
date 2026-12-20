# V06 — Fast-exchange limit (Δτ_micro → 10⁻⁶, Λ up to 5·10⁵)

**Purpose.** σ = 0.6, φ = 0.5, θ = 0.5 and Δτ_micro ∈ {10⁻², …, 10⁻⁶}. The implied h_micro/L is reported for each value.

## Design

- **Setup.** Ψ₀ = 1 + 0.1 cos πξ at local equilibrium (V₀ = (1−φ)Ψ₀, so M₀ = φΨ₀), N = 64, δτ = 10⁻⁴, τ = 0.1.
- **Prediction.** Ψ → Fick(φ) with a deviation O(1/Λ) = O(Δτ_micro). Local equilibrium is not invariant because 𝒟_θ ≠ φ (review F5).
- **Reference.** The discrete heat equation with D = φ (same scheme), so there is no discretisation floor.
- **Stiffness.** The cos-mode amplitude must decrease strictly at 10 sampled times (no oscillation), and the operator condition number is reported.

## Acceptance

Deviation slope ∈ [0.9, 1.1] in Δτ_micro; no oscillation; condition number < 10⁸; mass conserved.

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
