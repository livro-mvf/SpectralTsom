# CompactModel — TSOM re-execution and sensitivity campaign

This folder re-executes every numerical result of the TSOM manuscript (Proceedings A) with the corrected equations. It also adds four sensitivity studies of the compact model. Nothing outside this folder is written by the campaign. Legacy codes and data are read-only, apart from the authorised sign fix described in `_reports/validation_report.md`.

## Quick start

```bash
# 1. build the solver (needs PETSc >= 3.24, MPI, yaml-cpp, CMake >= 3.25)
cmake -S CompactModel/_shared -B CompactModel/_build -DCMAKE_BUILD_TYPE=Release
cmake --build CompactModel/_build -j

# 2. validate the shared infrastructure (33 checks)
python3 CompactModel/run_all.py --validate-only

# 3. list, run, summarise
python3 CompactModel/run_all.py --list
python3 CompactModel/run_all.py --case C15 --profile production
python3 CompactModel/run_all.py --all --profile smoke          # every case, quick
python3 CompactModel/run_all.py --all --profile production --resume
python3 CompactModel/_shared/tools/summarize.py                # -> _reports/campaign_summary.csv
```

Python requirements: numpy, scipy, sympy, matplotlib and pyyaml. No network access is needed.

## Model (revised)

The equations below are the canonical compact form from section 3 of the manuscript, with the **derived sign** (`Ψ_τ = pΨ_ξξ − qV_ξξ` in (Ψ, V) form):

```
Ψ_τ = (M_θ)_ξξ
(M_θ)_τ = 𝒟_θ (M_θ)_ξξ − Λ_θ (M_θ − φΨ)
V_τ = Λ_c Ψ − Λ_θ V + R_θ (M_θ)_ξξ        (auxiliary: gives U and V even when q = 0)
```

- **Coefficients:** σ = α + ρ, φ = ρ/σ, C_θ = 1 − σθ(1−θ), 𝒟_θ = 1 − αC_θ, and Λ_θ = σC_θ/Δτ_micro.
- **Discretisation:** cell-centred finite volumes with implicit Euler.
- **Boundary condition:** physical no-flux, `M_ξ = 0`.
- **Two time steps, kept separate:** Δτ_micro defines the coefficients, while δτ_solver is purely numerical.

## Layout

| Path | Content |
|---|---|
| `_inventory/` | Manuscript inventory, code↔case mapping, equation and parameter audit (with the external second-opinion review) |
| `_reports/` | `validation_report.md`, `manuscript_reconciliation.md`, `campaign_summary.csv`, `outstanding_issues.md`, `campaign_plan.md` |
| `_shared/src/tsomc_run.cpp` | The solver (one YAML per run), built on bgclib TSOMCompact |
| `_shared/python/tsomc/` | Parameters, runner, manufactured sources (sympy), independent references, case framework, MMS and sensitivity drivers, plotting |
| `_shared/tests/` | Symbolic audit, legacy-sign audit, and `validate_shared.py` (T1–T9) |
| `_shared/tools/summarize.py` | Campaign summary |
| `Cxx_*` | One folder per manuscript table or text claim |
| `Sxx_*` | Sensitivity studies |

Each case folder contains the following. Profiles: `smoke` (quick) and `production` (manuscript settings).

| File | Content |
|---|---|
| `README.md` | Item, parameter provenance (text vs legacy code vs revised), checks and claims |
| `config.yaml` | The only source of parameters |
| `run.py` | Single entry point |
| `RESULTS_<profile>.md` | Generated results |
| `data/` | Raw and derived CSV |
| `tables/` | CSV and LaTeX |
| `figures/` | PDF and PNG |
| `logs/` | Run logs |
| `runs/` | Raw solver input and output |
| `manifest.json` | Hashes, environment and verdict |

**How to read a case.** `checks` are acceptance tests of numerical correctness, and a FAIL there is a code problem. `manuscript_claims_revised` are statements of the paper evaluated on the revised model; *not supported* is a finding about the paper.
