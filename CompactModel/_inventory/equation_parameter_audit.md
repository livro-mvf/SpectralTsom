# Equation and parameter audit (Stages 0–1)

Status: **gate report, no production run performed.**
Date: 2026-10-10.

## Sources audited

| Item | Location | Identification |
|---|---|---|
| Manuscript LaTeX | `TSOM___Proceedings_of_The_Royal_Society_A.zip` (repo root) | sha256 `2ab60a9a…a7cbe7cb7`, not under git |
| Manuscript PDF (34 pp.) | `TSOM___Proceedings_of_The_Royal_Society_A.pdf` | sha256 `65868cfc…63979ab82dbf5db4b429af6a64`, created 2026-10-09 |
| Compiled sections | `Main.tex` inputs 01, 02, **03**, 05, 06, **07**, **08**, 09, Appendix | `Text/04-FundamentalProperties.tex` is an older copy of section 3 and is **not** compiled |
| Legacy (Psi,V) model | `bgclib/{include,src}/…/Models/TSOMPsiV` | used by `programs/MMS/MMSPsiV` (section 7) |
| Legacy stand-alone solvers | `programs/newpaper/NewPaperPsiV.cpp`, `programs/newpaper/pulse_runner/pulse_runner.cpp` | produced every table of section 8 |
| Compact model (this session) | `bgclib/…/Models/TSOMCompact` + `programs/MMS/TSOMCompact/MMS1TSOMCompact` | verified: MMS order 2, mass, equilibrium, Fickian limit |

The repository is not a git repository, so no commit/revision can be recorded. Checksums are used instead.

## A. Discrete rule → continuum (verified)

`_shared/tests/audit_symbolic_expansion.py` (sympy) expands `W^{m+1} = E_{1-θ} T_β E_θ W^m` and confirms that the residuals are exactly zero for the following:

1. **Increment `eq:generic_increment`:** the expansion gives it with A, B, P, R and C exactly as written in `eq:generic_abprc`.
2. **Sum of the (U,V) equations:** it gives `Ψ_τ = (M_θ)_ξξ`.
3. **Equation for M_θ = A U + B V:** it is `M_τ = 𝒟_θ M_ξξ − Λ_θ (M_θ − φΨ)`, with `𝒟_θ = AP + BR = 1 − αC_θ = 1 − (1−φ)σC_θ`. This requires the exchange to be `Λ_c = (1−φ)Λ_θ`, `Λ_r = φΛ_θ`, i.e. it is only true when `Λ_r/Λ_c = ρ/α`.

The prompt's compact formulas therefore coincide with the manuscript. The prompt states 𝒟 as `1−(1−φ)σC`, and that is identical to `1−αC`.

## B. Critical finding: sign of the V-coupling in the Ψ equation

The derivation (`eq:system_psi_v_nondim`, `eq:system_psi_v_dim`) gives

    Ψ_τ = p Ψ_ξξ − q V_ξξ,   p = 1 − αθ,  q = 1 − σθ.

Every legacy solver uses **`+q`**, because its convention is `Ψ_t = d11 Ψ'' + d12 V''` with `d12 = 1 − (α+ρ)θ`:

- `bgclib/src/Models/TSOMPsiV/Coeff.cpp`: `computeDiffusionCoefficients`, `.d12 = wpsi2`
- `programs/newpaper/NewPaperPsiV.cpp`: `coeffs()`
- `programs/newpaper/pulse_runner/pulse_runner.cpp`: `coeffs()`

`_shared/tests/audit_legacy_sign.py` provides the evidence for two consequences.

1. **Published numbers.** An independent scipy solver reruns the pulse cases P1a and P1b of `tab:pulse`. With `+q` the final variance equals `pulse_summary.csv` to ≈10⁻¹⁰ (0.0091248305 vs 0.00912483050927). With `−q` it differs in the third significant figure (0.0090751584). **The published section 7–8 results come from the `+q` system, which is not the derived TSOM.**
2. **The "instability for θ ≠ 1" is an artefact.** For θ < 1 with q > 0 (σθ < 1, which holds for every published case), `det D₊ = −2ARq < 0`, so the `+q` diffusion matrix has a negative eigenvalue (θ = 1/2, α = 0.2, ρ = 0.3: {−0.140, 0.965}). That is backward diffusion, an ill-posed PDE, and explains the blow-up reported in sections 7(e) and 8(d) and in G3. The derived (`−q`) matrix has rank one with eigenvalues {0, 𝒟_θ}, and 𝒟_θ ≥ 0 for all admissible parameters. The compact solver integrates θ = 0.5 stably and conserves mass to 4×10⁻¹² (MMS1TSOMCompact, group 3). This is also consistent with Theorem `thm:dissipation`, which proves dissipation at **θ = 1/2**. The manuscript reports divergence at exactly that θ.

At θ = 1 both systems have the same eigenvalues, but they differ whenever `q¹ = 1 − σ ≠ 0` and V is non-uniform. The tables unaffected by the sign are the following:

- **q¹ = 0 cases:** A1, P1c, P2c, P3a–c and G2.
- **Pure equilibrium values:** the tab:groupC ratios and the tab:groupG equilibrium energy ratio.

## C. Other inconsistencies in the manuscript

| # | Location | Problem |
|---|---|---|
| C1 | §8 intro, §8(a), §8(f) closing, §6 "fully decoupled" | States `Ψ_τ = (1−α)Ψ_ξξ` "uncoupled" for θ = 1 and `D_eff = 1−α` "regardless of ρ". This contradicts `eq:system_psi_v_nondim`, which has the `−q¹V_ξξ` term, and §8(f) itself. Under local equilibrium the effective diffusivity is `φ = ρ/(α+ρ)` (`eq:effective_fick_nondim`). `1−α` is only the early-time rate while V ≈ 0 (`M_1 = (1−α)U + ρV`). |
| C2 | §7(b) `S_V`, §8(a) `S_V` | Written as `−½(1+α−ρ)e^{−τ}g`. Substituting the manufactured fields gives `½(Λ_r − Λ_c − 1)e^{−τ}g`. The formula confuses the discrete fractions (α, ρ) with the rates (Λ_c, Λ_r). The legacy code uses the rates correctly. |
| C3 | §7(b) `S_Ψ` | `−e^{−τ}[g + ½(1−α+ρ)g'']` corresponds to `−q`, but the code that produced the tables used `+q`, i.e. `(3−3α−ρ)/2`. The text and the code disagree. |
| C4 | §7(d) | States `Λ_r/Λ_c = ρ/α`, but the code uses `Λ_c = Λ_r = 20` (and 0.5). |
| C5 | `tab:mass_conservation` (§8) | The CSV shows 5× the steps listed in the table (τ_f = 5 in code vs 1 in text). The per-step column is not max/N_steps; for example N = 16 gives 6.0e−13/2500 = 2.4e−16, but the table prints 2.40e−13. The A2 rows N = 32 and 128 are missing. |
| C6 | `tab:groupD` | D1 lists `t95 = 5.97 > τ_f = 5`. **Resolved from the code:** `runGroupD` integrates to **τ_f = 10 with C = 0.5** (`makeMesh(256, 10.0, 0.5)`), and t95 is the first time that `V/Ψ(0.5) ≥ 0.95·eq`. The CSV gives a first crossing at τ = 5.977. t95 is therefore consistent with the data, and the "final centre ratio" 0.497 is the value at τ = 10. The manuscript's τ_f = 5 and its default C = 0.1024 are wrong for this group. |
| C7 | `tab:groupF` | α, ρ and Λ_c are not stated. They exist only in the code (α = 0.42, ρ = 0.28, Λ_c = 2). |
| C8 | Exchange parametrisation | All tables give Λ_c and Λ_r as free inputs. In the current formulation `Λ_θ = σC_θ/Δτ_micro`, so each historical (α, ρ, θ, Λ_c) defines `Δτ_micro = αC_θ/Λ_c`. Values range from 0.01 to 0.75, as listed in `code_case_mapping.csv`. 𝒟_θ does not depend on Δτ_micro. |
| C9 | §6 boundary closure | A half-cell (first-order) Robin closure on Ψ is combined with `δ_eV − δ_wV = 0` in the boundary cells. The total flux is `M_ξ = pΨ_ξ − qV_ξ`, so zero total flux is `M_ξ = 0`, not `Ψ_ξ = 0`. Dropping the V-curvature in only the boundary cell makes the interior-face fluxes non-telescoping when q ≠ 0. Conservation must be re-checked, and the closure is not exercised by the MMS because g and g′ vanish at both ends. |
| C10 | §6 | "For θ = 1 … the Ψ-equation is fully decoupled from V" is false when q¹ ≠ 0. |
| C11 | LaTeX | Duplicate labels: `sec:verification`, `tab:mass_conservation`, `eq:mms_fields`. The "Code verification" section is compiled twice (07 and 08). Undefined references: `sec:FV`, `sec:properties`, `sec:thermo`, `sec:NumericalResults`, `sec:numerical_results`, `ssec:continuum_properties_psi_v`, `eq:TSOM_PsiV`, `eq:continuum_mass_conservation_psi_v`, `app:fvm_coefficients`, `tab:fvm_internal_coefficients`, `tab:fvm_boundary_coefficients`. The appendix contains only its heading. |
| C12 | §7 vs §8(f) | The names P1–P3 are used both for the MMS sets (§7) and for the pulse sub-groups (§8(f)). |

## D. Parameter domain

- **Fractions:** `0 ≤ α, ρ, β, θ ≤ 1`, hence `0 ≤ σ ≤ 2`. Nothing restricts σ ≤ 1. The statement "under σ ≤ 1" in §3 is an extra assumption.
- **Ordering factor:** `C_θ ∈ [1 − σ/4, 1] ⊂ [0.5, 1]`.
- **Compact diffusivity:** `𝒟_θ = 1 − αC_θ ∈ [0, 1]`. 𝒟 = 0 only when α = 1 and θ ∈ {0, 1}. That limit is still linearly stable: the Fourier modes satisfy `λ² + Λλ + Λφk² = 0`.
- **Degenerate exchange σ = 0:** φ is undefined and Λ = 0. It is treated separately.
- **Singular map q = 0 (σθ = 1):** (Ψ, M) → V is singular and M ≡ φΨ. A1 (σ = 1, θ = 1) falls exactly here, yet the manuscript reports U and V errors for A1. The revised solver therefore carries V as an auxiliary field, `V_τ = Λ_cΨ − Λ_θV + R_θ M_ξξ`, which is valid for every q.
- **Boundary term of the energy proof:** the term `B = [(PU + ηRV) M_ξ]` vanishes under the physical no-flux condition `M_ξ = 0`. That is weaker than the `U_ξ = V_ξ = 0` assumed in Theorem `thm:dissipation`.

## E. Δτ_micro vs δτ_solver

The legacy codes never use Δτ_micro, because Λ_c and Λ_r are inputs. δτ_solver = C h² is the only time step, so no coupling bug exists there. The revised infrastructure keeps the two separate. Each case carries `dtau_micro`, which together with α, ρ and θ defines (𝒟, Λ, φ), and `dtau_solver`, which is purely numerical and refined in convergence studies.

## F. Second-opinion review (ChatGPT, 2026-10-10)

The external review confirmed I1–I7. The points below were checked here.

| # | Point | Check |
|---|---|---|
| F1 | `det D₊ = −2ARq`. A negative eigenvalue requires q > 0. For σθ > 1 (possible when σ > 1), both eigenvalues of D₊ can be positive. | Agreed. B.2 now carries this qualification. |
| F2 | Fourier polynomial of the correct model: `λ² + (Λ + 𝒟k²)λ + Λφk² = 0`. Re λ < 0 for k ≠ 0 when Λ, φ, 𝒟 > 0. 𝒟 = 0 is a damped-telegraph limit that needs its own well-posedness argument. | Agreed. To be used in C05. |
| F3 | Unbounded domain with V₀ = 0 and unit mass: `σ²(τ) = σ₀² + 2φτ + 2(p−φ)(1−e^{−Λτ})/Λ`. The early rate is p (= 1−α at θ = 1) and the late rate is φ. | Re-derived: `d∫M/dτ = −Λ(∫M − φ)`, `∫M(0) = p`, `dσ²/dτ = 2∫M`. **Correct.** This is the reference for C09 (Group E), valid only while the pulse does not feel the walls. |
| F4 | The continuum TSOM does not preserve positivity, even at θ = 1. Counterexample: periodic domain, α = 0.2, ρ = 0.3, Λ_c = 2, Λ_r = 3, U₀ = 0, V₀ = 1 + ½cos 2πξ gives `U_τ(0,0) = 0.3·(−2π²) + 4.5 ≈ −1.42`. | Re-derived from the θ = 1 row of D^(1) = [[1−α, ρ], [0, 0]]. **Correct.** The lattice rule is positivity-preserving; its continuum approximation is not. The §8(f) positivity claims are case observations only. |
| F5 | `M = φΨ` is invariant only if 𝒟_θ = φ. Otherwise the Fickian reduction is a fast-exchange approximation. | Re-derived. Consistency check: 𝒟 = φ holds exactly when q = 0 (σθ = 1 gives C = θ and 𝒟 = 1 − (1−φ)σθ = φ). This agrees with the O(1/Λ) deviation measured in MMS1TSOMCompact, group 4. |
| F6 | With δτ_solver = C h² and implicit Euler, the temporal error is also O(h²). "Temporal errors negligible" is not justified. | Agreed. The revised MMS will run a separate temporal study at fixed fine h. |
| F7 | `Δτ_micro = (β/2)(h_micro/L)²`. Δτ_micro = 0.75 implies h_micro/L ≥ 1.22. | Agreed. This affects the historical cases (A1: 0.75, P3: 0.15) and the sensitivity design (see Q9). |
| F8 | ChatGPT inferred t95 < 5 for D1. | **Not confirmed.** The run actually went to τ_f = 10 (C6). The error lies in the manuscript's stated τ_f. |
| F9 | ChatGPT says the MMS with q = 0 also needs re-evaluation of S_V. | Partially. The legacy code uses the correct S_V; only the printed formula is wrong. The A1 numbers are expected to survive, and the pilot C06 will decide. |
