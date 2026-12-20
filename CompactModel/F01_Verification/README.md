# F01 — Verification and stability figure (main text)

**Provisional label:** `fig:verification`.
**Output:** `figures/fig_verification.{pdf,png}` at 7.2 × 3.0 in.

This folder runs **no simulation**. `run.py` reads verified production outputs only: the MMS convergence tables of C01–C03 and C06–C07, and the raw energy diagnostics of the C05 revised runs. Every source must have a PASS manifest, and its SHA-256 is recorded. The plotted values are written to `data/plotted_values.csv`.

## Panel (a): MMS convergence

- **What is plotted.** The L2 error of Ψ at τ = 1 against N for the five manuscript sets, with a slope −2 reference line. The sets are P1–P3 from Text/07 and A1 and A2 from Text/08. The observed orders at the finest pair are 1.99999–2.00000.
- **What it replaces.** The five convergence tables. The tables, including the U and V errors, can go to the ESM.
- **If one verification section is dropped.** Remove the corresponding entries from `config.yaml`.

## Panel (b): free energy for all orderings

- **What is plotted.** [F^h(τ) − F^h_eq]/F^h(0) for θ ∈ {0, ¼, ½, ¾, 1}. The parameters are α = 0.2, ρ = 0.3, Δτ_micro = 0.1 and N = 256, with F^h_eq = (2/3)φ F^h(0).
- **What it shows.** Every ordering decays monotonically to the analytical equilibrium. Curves are cut at 10⁻⁹, the discretisation floor.
- **What it replaces.** The "Stability for θ ≠ 1" section, Table G and case G3.

## Draft caption

> **Verification of the finite-volume scheme.** (a) L2 error of Ψ against N for the manufactured solution Ψ = e^{−τ}ξ²(1−ξ)², V = Ψ/2 at θ = 1 and τ = 1, for the five parameter sets (q^{(1)} = 1 − α − ρ given in the legend). The dashed line has slope −2. (b) Excess discrete free energy above its equilibrium value (2/3)φ𝓕^h(0) for five operator orderings (α = 0.2, ρ = 0.3, Ψ₀ = sin²πξ, V₀ = 0, N = 256). All orderings decay monotonically to the uniform equilibrium.

## Run

```bash
python3 run.py
```
