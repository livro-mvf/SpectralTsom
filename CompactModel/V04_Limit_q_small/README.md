# V04 — Limit q → ±ε (near-singular map between (Ψ, V) and (Ψ, M))

**Purpose.** σ = 1.25 (α = 0.75, ρ = 0.5) and θ = (1 ± ε)/σ, so q = 1 − σθ = ∓ε. At q = 0, p = φ = 0.4 and M = φΨ identically, so Ψ_τ = φΨ_ξξ holds exactly, with no local-equilibrium assumption.

## Design

- **Setup.** Ψ₀ = 1 + 0.1 cos πξ, V₀ = 0, N = 128, δτ = 10⁻⁴, τ = 0.1.
- **Fickian distance.** The cos-mode amplitude of Ψ is compared with the discrete heat equation with D = φ (same scheme). The distance must be O(ε), since p − φ = ∓0.6ε.
- **Recovering V.** The identity gap |(pΨ − M)/q − V| is reported. It grows like 1/ε, which is why the solver carries V with its own auxiliary equation.
- **Exact quantities.** Mass conservation, the exact retained mass, and the operator condition number.

## Acceptance

The distance to Fick(φ) has slope ∈ [0.9, 1.1] on both sides of q = 0; retained mass exact to 10⁻¹²; mass conserved; no NaN.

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
