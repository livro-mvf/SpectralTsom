# C15 — results (production profile)

Manuscript item: `tab:pulse`. Status: **PASS**.

## Acceptance checks (numerical correctness)

| Check | Result |
|---|---|
| all_runs_completed | PASS |
| mass_conserved | PASS |
| second_moment_matches_identity_F3 | PASS |
| mesh_time_independence | PASS |
| historical_legacy_reproduces_legacy_csv | PASS |
| q1_zero_cases_sign_independent | PASS |

## Manuscript claims evaluated with the revised model

| Claim | Revised result |
|---|---|
| P2: eps_F(1-alpha) decreases as q1 decreases | supported |
| positivity min Psi>0, min U>0, min V>=0 over all steps | supported |
| P3: variance identical across Lambda_c | supported |
| P3: centre ratio increases with Lambda_c | supported |
| Psi spreads with D_eff = 1-alpha (variance within 0.5% of Fick 1-alpha) | supported |

## Revised vs legacy (+q) vs printed

| Case | q1 | eps_F printed | eps_F legacy rerun | eps_F revised | variance legacy | variance revised | variance F3 | centre ratio revised |
|---|---|---|---|---|---|---|---|---|
| P1a | 0.50 | 3.27e-03 | 3.273e-03 | 3.458e-03 | 0.00912483 | 0.00907516 | 0.00907517 | 0.0139 |
| P1b | 0.25 | 2.25e-03 | 2.253e-03 | 2.475e-03 | 0.00661244 | 0.00658756 | 0.00658756 | 0.0133 |
| P1c | 0.00 | 1.47e-04 | 1.466e-04 | 1.466e-04 | 0.00410000 | 0.00410000 | 0.00410000 | 0.0122 |
| P2a | 0.40 | 3.67e-03 | 3.674e-03 | 3.900e-03 | 0.00661992 | 0.00658008 | 0.00658008 | 0.0133 |
| P2b | 0.25 | 2.25e-03 | 2.253e-03 | 2.475e-03 | 0.00661244 | 0.00658756 | 0.00658756 | 0.0133 |
| P2c | 0.00 | 1.14e-04 | 1.139e-04 | 1.139e-04 | 0.00660000 | 0.00660000 | 0.00660000 | 0.0133 |
| P3a | 0.00 | 1.47e-04 | 1.466e-04 | 1.466e-04 | 0.00410000 | 0.00410000 | 0.00410000 | 0.0031 |
| P3b | 0.00 | 1.47e-04 | 1.466e-04 | 1.466e-04 | 0.00410000 | 0.00410000 | 0.00410000 | 0.0122 |
| P3c | 0.00 | 1.47e-04 | 1.466e-04 | 1.466e-04 | 0.00410000 | 0.00410000 | 0.00410000 | 0.0594 |

eps_F uses the legacy Fick(1 - alpha) reference profile (as printed). Lambda tau_f <= 0.07: early regime, so the spreading rate is still close to p = 1 - alpha; Fick(phi) is far (eps_F ~ 0.24), see data CSV.
