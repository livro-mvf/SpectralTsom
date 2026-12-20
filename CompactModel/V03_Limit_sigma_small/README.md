# V03 — Weak-exchange limit σ → ε: the TSOM contains the classical mobile–immobile model

**Purpose.** α = ρ = ε/2 (φ = 0.5) and θ ∈ {ε, 0.5, 1 − ε}. Two protocols are studied.

## Design

- **Protocol A** (Δτ_micro = 0.02 fixed, so Λ = σC/Δτ → 0). The limit is no exchange with 𝒟 → 1 and R → 0: U solves the heat equation with D = 1 and V is frozen.
- **Protocol B** (Λ = 10 fixed, so Δτ_micro ∝ ε). Here p, q → 1, R → 0 and 𝒟 → 1, i.e. the **classical mobile–immobile model (MIM)** with first-order exchange:

      U_τ = U_ξξ − Λ_c U + Λ_r V,  V_τ = Λ_c U − Λ_r V,  Λ_c = (1−φ)Λ,  Λ_r = φΛ.

- **References.** The heat-equation and MIM references (`tsomc/limits.py`) use **the same discretisation** (same N, δτ, implicit Euler and reflecting stencil), so the measured difference contains only the effect of ε.
- **Setup.** Normalised Gaussian with σ₀ = 0.12, V₀ = 0.2Ψ₀, N = 256, τ = 0.05.

## Acceptance

The relative L2 distance of Ψ, U and V to the limit model has slope ∈ [0.9, 1.1] in ε and decreases monotonically, for both protocols and all three θ.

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
