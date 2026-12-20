# MMS1TSOMCompact

Verification of the compact TSOM model `bgc::models::tsomcompact`
(`bgclib/include/bgclib/Models/TSOMCompact`), canonical (Psi, M) form:

```text
Psi_t = M_xx
M_t   = D M_xx - Lambda (M - phi Psi)

D      = 1 - alpha C_theta,  C_theta = 1 - (alpha + rho) theta (1 - theta)
Lambda = (alpha + rho) C_theta / dtau      (or supplied directly)
phi    = rho / (alpha + rho)
M      = (1 - alpha theta) U + rho theta V = p Psi - q V
```

Only one boundary condition per side is needed, on M
(`alpha_b M + beta_b M_x = gamma(t)`, read from `west[0]` / `east[0]`).
No-flux of the total population is `M_x = 0`.

```bash
NP=1 make run_MMS1TSOMCompact
```

All parameters live in `config.yaml` next to the source: MMS meshes and
models, the conservation run, the Fickian-limit run, and every pass/fail
tolerance. Another file can be given as the first argument; `output_dir` is
resolved relative to that file:

```bash
MMS1TSOMCompact /path/to/other.yaml
```

Each model entry takes `alpha`, `rho`, `theta` and exactly one of `lambda` or
`dtau` (`bgc::models::tsomcompact::ModelConstants`). The program exits with
code 1 if any check fails.

## Checks

1. **Constants**: closed-form endpoint values of (D, Lambda, phi), the ordering
   symmetry theta <-> 1 - theta, and the (Psi, V) <-> (Psi, M) round trip.
2. **MMS**: `Psi = exp(-t) gPsi(x)`, `M = exp(-t) gM(x)` for the boundary
   conditions dirichlet_zero, neumann_zero, dirichlet_time, and robin_time and
   the models listed in `config.yaml`. With `dt = cdt h^2` the observed L2
   orders of Psi and M must exceed `min_order`.
3. **Conservation**: a fully mobile Gaussian pulse with no-flux walls keeps its
   total mass (relative drift < `mass_tolerance`) and relaxes to `Psi = mean`, `M = phi mean`.
4. **Fickian limit**: starting from local equilibrium, Psi approaches
   `1 + eps cos(pi x) exp(-phi pi^2 t)`, with an O(1/Lambda) deviation.

## Output (`Saida/`)

- `mms1tsomcompact_convergence.csv`: errors and observed orders per case.
- `mms1tsomcompact_fickian_limit.csv`: deviation from Fick versus Lambda.
