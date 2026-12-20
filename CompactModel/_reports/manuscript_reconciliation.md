# Manuscript reconciliation — published values vs the revised campaign

Status: production profile, 2026-10-10. Source of each number: the case folder's `RESULTS_production.md`, `data/` and `manifest.json`. **The manuscript itself has not been edited.**

## 0. Root cause

Every table in sections 7–8 was produced by codes that solve `Ψ_τ = pΨ_ξξ + qV_ξξ`. The derivation (section 3) gives `−q`. There are three independent proofs, all in `_reports/validation_report.md`:

- the symbolic expansion of the lattice rule (T1);
- the direct lattice simulation, which converges to the `−q` model and not to `+q` (T9);
- the eigenvalues of the `+q` diffusion matrix, which become negative for θ < 1 (C05).

Results with q¹ = 1 − (α+ρ) = 0 are unaffected by the sign. Equilibrium values are unaffected as well.

## 1. Code verification

| Item | Printed | Revised | Verdict |
|---|---|---|---|
| `tab:mms_P1` (C01) | L2(Ψ) at N=256: 9.664e−6, p = 2.000 | 5.325e−6, p = 2.000 | Order holds. Errors must be replaced: the printed ones belong to the `+q` operator. |
| `tab:mms_P2` (C02) | 6.772e−6 | 4.844e−6, p = 2.000 | Same |
| `tab:mms_P3` (C03) | 7.093e−6 | 6.290e−6, p = 2.000 | Same |
| `tab:conv_A1` (C06) | 6.097e−7 at N=512 | 6.097e−7 (rel. diff ≤ 2.8e−4, rounding) | **Unchanged** (q¹ = 0) |
| `tab:conv_A2` (C07) | 2.054e−6 at N=512 | 1.331e−6, p = 2.000 | Replace errors |
| MMS sources (text) | S_V = −½(1+α−ρ)e^{−τ}g | S_V = ½(Λ_r − Λ_c − 1)e^{−τ}g | The printed S_V is wrong (it mixes fractions with rates); the printed S_Ψ is correct for `−q` |
| `tab:mass_conservation` §7 (C04) | per-step 6.9e−18 – 3.6e−17 | 1.0e−17 – 3.2e−17 (≤ 0.15 ε) | The claim holds. The text's IC and Λ_r differ from the code that printed the table. |
| `tab:mass_conservation` §8 (C08) | per-step 8.9e−14 – 3.7e−13 | 6.1e−18 – 3.5e−17 | **Printed column wrong by about 1000×.** N_steps is printed for τ_f = 1 but the code ran τ_f = 5. A2 rows N = 32 and 128 are missing. |
| Stability for θ ≠ 1 (C05) | θ = ½ diverges; "θ = 1 is the only stable splitting" | All θ ∈ {0, ¼, ½, ¾, 1} stable; energy → 2φ/3 exactly; semi-discrete spectrum negative for all θ | **Claim must be removed.** The divergence is reproduced only with `+q` (first increase at step 604, overflow at τ ≈ 0.0087, same τ for Δτ/4: the signature of ill-posedness). |
| Duplicated verification section | Text/07 (P1–P3) and Text/08 (A1/A2) both compiled | — | Keep one (Q3) |

## 2. Numerical results (θ = 1 unless stated)

| Item | Printed | Revised | Verdict |
|---|---|---|---|
| `tab:groupE` (C09) | σ²(τ_f) within 0.5% of σ₀² + 2(1−α)τ_f; "D_eff = 1−α independent of ρ and exchange" | E1 1.94587e−2 (Fick 1−α: 1.96e−2, −0.72%); E2 −0.53%; E3 −0.34%; E4 exact (q¹ = 0) | The 0.5% claim fails for E1 and E2. The variance follows the transient identity F3 to ≤ 0.13% (wall effects). **1 − α is only the early-time rate**; the late rate is φ. |
| Group B text (C10) | σ²(0.1) = 0.0827, 0.0814, 0.0794, 0.0763 | 0.0795, 0.0788, 0.0778, 0.0763 | Values change for q¹ ≠ 0. The ordering and the convergence to 1/12 hold. |
| `tab:groupC` (C11) | 6-figure agreement with α/(α+ρ) | C1–C4 agree to 6.6e−9 or better; **C5 (φ = 1/6) only to 1.9e−5 at τ = 10** | The equilibrium value is sign-independent, but with `−q` the late equalisation is governed by φ and is slower for small φ. The claim "six figures for all cases" fails for C5. |
| `tab:groupD` (C12) | t95 = 5.97, 1.48, 0.248, 0.035; "t95 ∝ τ_ex" | 5.928, 1.431, 0.216, 0.0395; t95·Λ = 2.96, 2.86, 2.16, 1.98 | t95 ∝ τ_ex holds only for slow exchange; for fast exchange, transport limits the approach. The **text's τ_f = 5 is wrong** (the code used 10; C = 0.5, not 0.1024). |
| `tab:groupF` (C13) | Centre ratio 0, 0.631, 0.600, 0.600; "overshoot at τ = 1" | 0, **0.585**, 0.600, 0.600 (max 0.6001 at τ = 2.4) | **Printed 0.631 is from the legacy run with initial fraction 1**, not 0; in the legacy CSV the fraction-0 run gives 0.580. There is no overshoot narrative to support. α, ρ and Λ_c are missing from the text. |
| `tab:groupG` (C14) | F(5)/F(0) = 0.38095, 0.33333; 0 steps with ΔF > 0; G3 (θ = ½) diverges | 0.3809523811, 0.3333333334; max ΔF/F₀ ≤ 1.3e−15; **G3 completes** with ratio 0.4000000001 = 2φ/3 | The equilibrium ratio is confirmed. "0 steps" holds only with the undocumented legacy threshold 32ε·max(1, F₀) (strict count: 7.3e5 round-off steps). The G3 claim must be removed. |
| `tab:pulse` (C15) | ε_F: P1a 3.27e−3, P1b/P2b 2.25e−3, P2a 3.67e−3 | 3.46e−3, 2.47e−3, 3.90e−3; q¹ = 0 rows unchanged | Qualitative claims hold (ε_F decreases with q¹; P3 identical; centre ratio grows with Λ_c). Numbers change by 6–10%. Variance follows F3 to 8e−7. "D_eff = 1 − α" is an early-time statement only (Λτ_f ≤ 0.07). Positivity is observed, but it is not a property of the model (validation T8). |

## 3. Text statements that need rewriting

1. **§6 and §8:** "for θ = 1 the Ψ-equation is fully decoupled / Ψ_τ = (1−α)Ψ_ξξ". True only if α + ρ = 1.
2. **§7(e), §8(d), G3:** the stability restriction to θ = 1. Replace it with the Fourier polynomial argument (review F2) and the C05 evidence.
3. **§6 boundary closure:** Robin on Ψ plus zero V-curvature at the boundary. The physical no-flux condition is `M_ξ = 0`, and V needs no boundary condition (rank-one diffusion).
4. **§8 default settings:** "N = 256, Δτ = 0.1024 h²". Groups B–F used C = 0.5, Group G used C = 0.1, and Group E used N = 512.
5. **Exchange parametrisation.** Λ_c and Λ_r are given as free inputs. They define Δτ_micro = αC_θ/Λ_c, which is as large as 0.75 in A1, so that h_micro/L ≥ 1.22 (review F7).
6. **Equilibrium reduction.** `M = φΨ` is not invariant unless 𝒟_θ = φ (review F5). The Fickian limit is a fast-exchange approximation.
7. **LaTeX.** There are duplicate labels and 11 undefined references (audit C11).

## 4. New results available for the revision

- **Transient second-moment identity (F3).** `σ² = σ₀² + 2φτ + 2(p−φ)(1−e^{−Λτ})/Λ`. Verified in T6, C09, C15 and S01–S04.
- **Exact retained mass.** For V₀ = 0, `∫V = (1−φ)(1−e^{−Λτ})`. Verified to round-off in S01–S04.
- **Stability for every ordering θ ∈ [0, 1].** Shown in C05 and S03.
- **Sensitivity studies S01–S04.** See section 5.

## 5. Sensitivity studies (S01–S04) — new results

All four studies pass every numerical check: mass, the exact retained-mass solution, early F3, mesh independence, positivity criterion, complementary pairs and homogeneous decay.

**Positivity criterion (new).** With the resolved pulse V ≥ 0 in 19/20 runs; the single exception (S04, Δτ_micro = 0.05) is the one predicted by the criterion. For θ < 1, V stays non-negative at the centre of a pulse only if σ₀² ≥ Δτ_micro(1−θ)(1−αθ)/C_θ. That is, the initial profile must be resolved by the microscopic lattice. The criterion predicted the sign of min V in 20/20 narrow-pulse runs. At θ = 1, R_θ = 0 and V ≥ 0 always. **For the paper:** the continuum TSOM with θ < 1 is well-posed (C05) but positivity-preserving only for data that are smooth on the lattice scale.

**φ (S01).** φ sets the long-time partition (∫V → 1−φ, exact to round-off) and the late spreading rate. The early rate is p = 1 − αθ. With the narrow pulse, Ψ becomes bimodal at τ ≈ 0.05 for small φ. This is verified with the independent solver and converged in N, but it appears **only for the under-resolved pulse**, in the same regime where V < 0. With the resolved pulse (σ₀ = 0.12) Ψ stays unimodal, so this is not a physical feature to report.

**σ (S02).** Larger σ increases Λ_θ and lowers 𝒟_θ together. Relaxation to local equilibrium becomes faster (‖M−φΨ‖ at τ = 0.05 drops from 0.15 to 0.005 between σ = 0.2 and 1.8), while the early spreading rate decreases from 0.95 to 0.55.

**θ (S03).** Every ordering is stable. Complementary pairs (θ, 1−θ) share C, 𝒟 and Λ but differ by 30% in Ψ at τ = 0.005 and by 17% at τ = 0.05, converging by τ = 0.5. The ordering acts through M_θ,0 = (1−αθ)Ψ₀.

**Δτ_micro (S04).** Homogeneous data relax at exactly Λ_θ, to 1e−12 against the implicit-Euler factor. τ_ex = 1/Λ_θ is the constitutive exchange time, and 𝒟_θ is unchanged.

See each folder's `RESULTS_production.md` and figures (narrow and `_resolved`).
