# Campaign plan (gate — awaiting approval)

## Proposed tree

```
CompactModel/
├── README.md
├── run_all.py                       # --list --case ID --all --resume --dry-run --validate-only --jobs N --profile smoke|production
├── cases_manifest.yaml              # case_id -> folder, latex label, variants, status
├── _shared/
│   ├── src/                         # C++ solver tsomc_run: reads a run YAML, writes CSV; links bgclib TSOMCompact
│   ├── include/
│   ├── python/                      # config/manifest/hash helpers, legacy (+q) reference solver, lattice simulator
│   ├── tests/                       # audit_symbolic_expansion.py, audit_legacy_sign.py, unit + independent tests
│   └── plotting/                    # shared style, no global results
├── _inventory/                      # article_case_inventory.csv, code_case_mapping.csv, equation_parameter_audit.md
├── _reports/                        # campaign_summary.csv, manuscript_reconciliation.md, validation_report.md, outstanding_issues.md
├── _build/
├── C01_MMS_tab-mms-P1/              # each: README.md config.yaml run.py data/ figures/ tables/ logs/ manifest.json
├── C02_MMS_tab-mms-P2/
├── C03_MMS_tab-mms-P3/
├── C04_Conservation_tab-mass-conservation-sec7/
├── C05_Stability_theta/             # text claims §7(e), §8(d), G3 + eigen-analysis
├── C06_MMS_tab-conv-A1/
├── C07_MMS_tab-conv-A2/
├── C08_Conservation_tab-mass-conservation-sec8/
├── C09_SecondMoment_tab-groupE/
├── C10_Variance_text-groupB/
├── C11_Partition_tab-groupC/
├── C12_ExchangeTime_tab-groupD/
├── C13_Relaxation_tab-groupF/
├── C14_Energy_tab-groupG/
├── C15_Pulse_tab-pulse/
├── S01_Sensitivity_phi/
├── S02_Sensitivity_sigma/
├── S03_Sensitivity_theta/
├── S04_Sensitivity_exchange_timescale/
└── S05_Sensitivity_composite/       # optional multipanel, reads only verified S01–S04 outputs
```

If the duplicated verification section is consolidated, see question Q3 in `outstanding_issues.md`. The folders C01–C04 or C06–C08 are then marked `historical_only` rather than deleted.

## Numerical infrastructure

- **Revised solver.** It uses the compact (Ψ, M_θ) form with an auxiliary V equation, `V_τ = Λ_cΨ − Λ_θV + R_θ M_ξξ`. The auxiliary field lets U and V be recovered even when q = 0. As a cross-check, `V = (pΨ − M)/q` is compared whenever q ≠ 0.
  - **Discretisation:** cell-centred finite volumes with implicit Euler. The boundary closure is the second-order Robin closure on M already in `bgclib` TSOMCompact, with physical no-flux `M_ξ = 0`.
  - **Engine:** a C++/PETSc executable built on the verified `bgclib` model, so `bgclib` is a documented dependency. Python `run.py` scripts orchestrate the runs and write manifests.
- **Independent references.** All are implemented in Python/scipy, separately from the C++ solver:
  1. a (Ψ, V) solver with a selectable sign, for the `historical_legacy` reconciliation;
  2. the discrete lattice rule `E_{1−θ} T_β E_θ` on small meshes, as a micro-model reference;
  3. analytical solutions for homogeneous relaxation (`M − φΨ ∝ e^{−Λτ}`), the uniform equilibrium, and the equilibrium energy;
  4. sympy-generated MMS sources, checked by an analytical residual before any mesh run.
- **Variants:**
  - `revised` uses the compact model and physical no-flux.
  - `historical_legacy` re-runs the legacy `+q` equations with the legacy boundary treatment. It is only used to reconcile against the printed numbers and is never presented as a valid TSOM result. This needs your approval; see Q2.
- **CSV columns:** every row carries `case_id, run_id, variant, theta, alpha, rho, beta, phi, sigma, C_theta, D_theta, Lambda_theta, dtau_micro, dtau_solver, N, h, tau_final, bc, stop_reason`.
- **Profiles:** `smoke` uses coarse meshes and a short τ. `production` uses the manuscript meshes. Runs are checkpointed and can be resumed per `run_id`.

## Sensitivity proposal (values must be approved before production)

All four studies share the same physical setup:

- **Initial state:** a fully mobile Gaussian pulse, `Ψ0 = N(0.5, σ0 = 0.04)`, `V0 = 0`, so `M0 = pΨ0`.
- **Boundary and mesh:** `M_ξ = 0`, N = 512, with a mesh/time independence check at N = 1024 and δτ_solver/4.
- **Snapshots:** τ ∈ {5·10⁻³, 5·10⁻², 0.5}.

Base point: σ = 0.6, φ = 0.5, θ = 0.5, Δτ_micro = 0.05, which gives Λ_θ = 10.2 and 𝒟_θ = 0.745.

| Study | Varied | Values | Held fixed | Derived and updated |
|---|---|---|---|---|
| S01 | φ | 0.1, 0.25, 0.5, 0.75, 0.9 | σ, θ, Δτ_micro | α = (1−φ)σ, ρ = φσ, 𝒟_θ (Λ_θ unchanged) |
| S02 | σ | 0.2, 0.6, 1.0, 1.4, 1.8 | φ, θ, Δτ_micro | α, ρ, C_θ, 𝒟_θ, Λ_θ jointly |
| S03 | θ | 0, 0.25, 0.5, 0.75, 1 | σ, φ, Δτ_micro, same (U0, V0) | C_θ, 𝒟_θ, Λ_θ, M_θ,0; pairs θ ↔ 1−θ compared |
| S04 | Δτ_micro | 0.5, 0.1, 0.02, 0.004 | σ, φ, θ | Λ_θ = 1.02 … 127.5 (𝒟_θ unchanged); plus a homogeneous test |

Measured quantities:
- profiles of Ψ, U and V;
- `V/Ψ`, only where `Ψ > 10⁻⁶ max Ψ`;
- `‖M − φΨ‖`;
- the minimum of each field over all steps;
- the second moment of Ψ;
- the distance to the Fickian solution with diffusivity φ.

## Validation before any physical case (added after the second-opinion review)

1. **Representation audit.** Automate the (U,V) ↔ (Ψ,V) ↔ (Ψ,M_θ) equivalence and the matrix signs (done: `audit_symbolic_expansion.py`).
2. **Operator test.** Compare the assembled matrices with analytic stencils on N = 5–8 for θ ∈ {0, ½, 1}, including boundary rows.
3. **Conservation by construction.** Sum the cell balances algebraically, with shared face fluxes and the physical `M_ξ = 0`.
4. **Revised MMS.** Generate sympy sources from the corrected equations and check `S_M = pS_Ψ − qS_V`. Run separate spatial (fixed small δτ) and temporal (fixed fine h) convergence studies.
5. **Analytical references.**
   - Homogeneous relaxation: `M − φΨ ∝ e^{−Λτ}`.
   - Second-moment identity F3 for an unbounded pulse.
   - Equilibrium energy ratio `(2/3)φ`.
   - Fourier polynomial F2 for the stability case.
6. **Positivity.** Record the minima of U and V at every step. The F4 counterexample is included as a test that is expected to report negativity.

## Work order and risks

1. Gate (this report).
2. `_shared` infrastructure plus pilot case **C06** (A1, q = 0, sign-independent, so it should reproduce the legacy numbers in both variants).
3. Validate the pilot.
4. Cases C01–C15.
5. S01–S05.
6. Full production run and audit.
7. `.tex` tables, PDF figures, and the reconciliation report.

Risks:
- Production cost. The manuscript meshes (N = 512, C = 0.1024, τ_f = 5) need about 3·10⁶ steps per run, which is minutes per run in C++ and too slow in Python. Production therefore uses the C++ path, and Python only runs reference checks on small meshes.
- `historical_legacy` reruns of the energy and pulse groups repeat the same cost.
- The t95 definition in tab:groupD and the Group B "second moment at the centre" must be pinned down from the legacy code before they can be reproduced.
