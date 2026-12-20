# S05 — Composite sensitivity figure (main text)

**Provisional label:** `fig:sensitivity`.
**Output:** `figures/fig_sensitivity_composite.{pdf,png}` at 7.2 × 5.6 in. The vector PDF is the version for the paper.

This folder runs **no simulation**. `run.py` reads only the verified production outputs of S01–S04, from the resolved pulse variant (σ₀ = 0.12). Before plotting, it checks that each source manifest is PASS. The SHA-256 of every source file is recorded in `manifest.json`, and the exact plotted values are written to `data/plotted_values.csv`.

| Panel | Source | Quantity | Message |
|---|---|---|---|
| (a) | S01 (φ) | retained fraction ∫V/∫Ψ, with the exact (1−φ)(1−e^{−Λτ}) dotted | φ alone sets the long-time partition; the time scale is 1/Λ |
| (b) | S02 (σ) | spreading rate ½ dσ²/dτ, with the F3 identity dotted at early times | the early rate is p = 1 − αθ; σ changes 𝒟_θ and Λ_θ jointly |
| (c) | S03 (θ) | Ψ(ξ, τ = 0.05) | the operator ordering changes the transient through M_θ,0 = (1 − αθ)Ψ₀, while every ordering is stable |
| (d) | S04 (Δτ_micro) | ‖M − φΨ‖ / ‖M₀ − φΨ₀‖ | the departure from local equilibrium decays on τ_ex = 1/Λ_θ |

**Common setup:**
- base point σ = 0.6, φ = 0.5, θ = 0.5, Δτ_micro = 0.01 (α = ρ = 0.3, 𝒟 = 0.745, Λ = 51);
- normalised Gaussian pulse with σ₀ = 0.12 and V₀ = 0;
- no-flux walls `M_ξ = 0`;
- N = 512 and δτ_solver = 0.1024 h².

## Draft caption

> **Sensitivity of the compact TSOM to its parameters.** A fully mobile Gaussian pulse (σ₀ = 0.12, V₀ = 0) evolves on [0, 1] with no-flux walls. One parameter is varied about the base point σ = 0.6, φ = 0.5, θ = 1/2, Δτ_micro = 0.01, and α = (1−φ)σ, ρ = φσ, C_θ, 𝒟_θ and Λ_θ = σC_θ/Δτ_micro are recomputed accordingly. (a) Retained fraction for varying φ; dotted lines show the exact result (1−φ)(1−e^{−Λ_θτ}). (b) Spreading rate ½dσ²/dτ for varying σ; dotted lines show the unbounded-domain identity, which starts at p = 1−αθ and relaxes towards φ. The late decay is caused by the finite domain. (c) Total population at τ = 0.05 for varying θ. (d) Departure from local exchange equilibrium for varying Δτ_micro.

## Run

```bash
python3 run.py      # requires the S01–S04 production outputs
```
