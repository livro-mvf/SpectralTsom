# Validation report — shared infrastructure (stage iii–iv)

Command: `python3 run_all.py --validate-only`, which runs `_shared/tests/validate_shared.py`.
Result: **33 checks, 0 failed** (`_reports/validation_shared.csv`). Raw data is in `_shared/tests/results/`.

| Test | What is verified | Evidence |
|---|---|---|
| T1 | The lattice rule `E_{1−θ}T_βE_θ` expands to `eq:generic_increment`, and the (U,V) system is equivalent to the canonical (Ψ, M_θ) form | sympy residuals exactly 0 |
| T2 | The assembled operator matches a stencil derived independently in Python, including the quadratic Robin closure eliminated by hand (θ ∈ {0, ½, 1} × {Neumann, Dirichlet, Robin}). The columns of the Ψ rows sum to zero under no-flux, i.e. conservation holds by construction. | max relative entry error 0.0; column sums 0.0 |
| T3 | Revised MMS (sympy sources from the `−q` equations, identity `S_M = pS_Ψ − qS_V`, residuals 0), non-equilibrium manufactured V, no-flux `M_ξ = 0`. Space and time are studied separately. | spatial L2 order 1.989–1.999 (Ψ, U, V) and temporal order 0.994–0.999, for θ = 0, ½, 1 and for σ = 1.5, θ = 0.8 (q < 0) |
| T4 | The C++ (Ψ,M) solver with auxiliary V agrees with an independent Python (Ψ,V) solver using `−q`. The legacy `+q` system gives different results. | agreement 1.5–2.5·10⁻¹³; `+q` diverges at θ = 0 and θ = ½ and differs by 0.26 at θ = 1 |
| T5 | Homogeneous relaxation of `M − φΨ` follows the exact implicit-Euler factor `(1 + Λδτ)^{−n}`, and also `e^{−Λτ}` to O(δτ) | 4·10⁻¹⁴; 3.7·10⁻⁴ |
| T6 | Second-moment identity F3 for an unbounded domain (pulse far from the walls) | error 1.7·10⁻⁸ → 4.2·10⁻⁹ → 1.1·10⁻⁹, order 1.95 |
| T7 | Equilibrium energy ratio `(2/3)φ` for Ψ₀ = sin², V₀ = 0, at θ = ½ and θ = 1 | agreement to 10⁻¹² |
| T8 | The positivity counterexample of review F4 is reproduced: the continuum TSOM produces U < 0 from U₀ = 0 | min U = −2.6·10⁻³ |
| T9 | The lattice rule converges to the derived continuum model (`−q`) as h_micro → 0 at fixed Λ, φ and θ = ½. It does not converge to the legacy `+q` model. | L2 distance 1.3·10⁻³ → 2.3·10⁻⁵ (order 1.88); `+q`: ∞, 7.6·10⁴⁰, 19.6, 0.23 |

## Observations, not acceptance criteria

- **Energy increments (T7).** At θ = ½ there are 2154 steps with ΔF > 0, and at θ = 1 there are 178. The largest increment is 8·10⁻¹⁷, which is round-off near equilibrium. No claim of discrete monotonicity is made from this.
- **Independence of T9.** T9 is the strongest independent evidence for the sign. It uses only the discrete rule of section 3 and no continuum derivation.

## Legacy code correction (authorised by the user on 2026-10-10)

The `+q` sign was corrected to `d12 = −q` in three files:

- `bgclib/src/Models/TSOMPsiV/Coeff.cpp` (header comment updated)
- `programs/newpaper/NewPaperPsiV.cpp`
- `programs/newpaper/pulse_runner/pulse_runner.cpp`

All three targets build. Checks performed:

- **pulse_runner.** It was run once on P1a with a backup and restore of `pulse_results/`. The final variance is now 0.0090751584, equal to the independent `−q` reference to 10 digits; it was 0.0091248305 with `+q`.
- **MMS1TSOMPsiV.** A scratch copy was run, so no historical output was touched.
  - `zero_value` and `constant_gradient` give L2 order 1.97–2.00 for θ = 0, ½ and 1. The θ < 1 cases are now stable.
  - `scaled_psi` diverges for every θ. **This is pre-existing:** the historical `SaidaPsiV` outputs diverge as well. It is a defect of that boundary closure, independent of the sign, and is recorded in `outstanding_issues.md`.
- **Legacy outputs.** The historical output folders (`Saida*`, `pulse_results`) were **not** regenerated. They keep the published `+q` numbers for reconciliation.

## Degenerate-limit and boundary-flux verification (V01–V07, 2026-10-10)

Limits are approached with ε ∈ {1e−2, 1e−3, 1e−4, 1e−6, 1e−8}; no parameter is ever exactly 0. The limit references use the same discretisation as the solver, so the measured error isolates the effect of ε. **All seven tests pass in production.**

| Test | Result |
|---|---|
| V01 boundary flux (Robin, Neumann, Dirichlet on M) | Spatial order 1.98–2.00, Richardson-extrapolated in time. Temporal order 0.999–1.000. The discrete mass balance closes with the boundary fluxes (residual ≤ 9e−12). Three documented protocol revisions: Richardson in time, δτ = 1e−6 to avoid the round-off floor, and a conditioning factor in the mass tolerance. |
| V02 𝒟_θ → ε | Fourier modes match the exact implicit-Euler evolution to about 1e−14. The continuum mode error is bounded and saturates (telegraph regime). MMS order > 1.9 for every ε; energy → (2/3)φ; no growth. |
| V03 σ → ε | Distance to the limit models is O(ε), with slopes 0.963–1.003 (corrected 2026-12-12: the earlier 0.91–1.00 came from the smoke run). **Protocol B: the TSOM tends to the classical mobile–immobile model.** |
| V04 q → ±ε | Distance to the exact Fickian closure is O(ε), with slope ≈ 1.00 on both sides. The (Ψ, M) → V identity loses about 1/ε digits, which justifies the auxiliary V equation. |
| V05 φ → ε, 1−ε | Retained mass exact; F3 holds; the positivity criterion predicts the sign of min V in every run; the φ → 1 distance to the heat equation is O(ε) (slope 1.00). |
| V06 Δτ_micro → 1e−6 | Deviation from Fick(φ) is O(1/Λ): err × Λ → 0.728. No oscillation; condition number ≤ 65 at Λ = 5e5. |
| V07 θ → ε, 1−ε | Continuity at Models A and B: differences O(ε), slopes 0.999–1.002 (corrected 2026-12-12: the earlier 0.998–1.001 came from the smoke run). |
