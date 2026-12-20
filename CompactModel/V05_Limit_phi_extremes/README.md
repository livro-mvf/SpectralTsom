# V05 — Limits φ → ε and φ → 1 − ε

**Purpose.** σ = 0.6, θ = 0.5, Δτ_micro = 0.02. With φ = ε almost all the mass is retained at equilibrium; with φ = 1 − ε there is almost no retention.

## Design

- **Setup.** Normalised Gaussian with σ₀ = 0.08, V₀ = 0, N = 512, τ = 0.05.
- **Exact retained mass.** (1−φ)(1 − (1 + Λδτ)^{−n}).
- **Early second moment** against the identity F3 at τ = 5·10⁻⁴, tested only when the walls are at least 5σ away.
- **Positivity criterion.** The sign of min V is compared with the prediction σ₀² ≥ Δτ_micro(1−θ)(1−αθ)/C_θ.
- **φ = 1 − ε.** The distance of Ψ to the heat equation with D = 1 (same scheme) must be O(ε).

## Acceptance

Retained mass exact to 10⁻¹⁰; F3 agreement < 10⁻³; the positivity criterion predicts the sign of min V in every run; heat-equation distance slope ∈ [0.9, 1.1].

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
