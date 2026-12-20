"""Independent references, deliberately not sharing code with tsomc_run.

* solve_psi_v: implicit-Euler FV solver of the (Psi, V) system with a
  selectable sign of the q-coupling (sign=-1: derived TSOM; +1: legacy codes)
  and zero total flux at both walls (reflecting stencil on every field, which
  is M_xi = 0 for the revised model).
* lattice_run: the discrete rule W^{m+1} = E_{1-theta} T_beta E_theta W^m with
  reflecting walls.
* Analytical results: homogeneous relaxation, unbounded second moment,
  equilibrium energy ratio, Fourier polynomial.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def neumann_laplacian(N, h):
    L = sp.diags([np.ones(N - 1), -2.0 * np.ones(N), np.ones(N - 1)], [-1, 0, 1]).tolil()
    L[0, 0] = -1.0
    L[-1, -1] = -1.0
    return sp.csr_matrix(L) / (h * h)


def solve_psi_v(model, N, dt, steps, psi0, v0, sign=-1, sources=None, observer=None):
    """sources: (rate, S_psi(x), S_v(x)) with S(x,t) = exp(rate t) S(x)."""
    h = 1.0 / N
    a, r, th = model.alpha, model.rho, model.theta
    p, q, R = 1 - a * th, 1 - (a + r) * th, a * (1 - th)
    d11, d12, d21, d22 = p, sign * q, R * p, -R * q
    lc, lam = model.Lambda_c, model.Lambda
    L = neumann_laplacian(N, h)
    I = sp.identity(N)
    A = sp.bmat([[I - dt * d11 * L, -dt * d12 * L],
                 [-dt * (d21 * L + lc * I), I - dt * (d22 * L - lam * I)]]).tocsc()
    lu = spla.splu(A)
    w = np.concatenate([psi0, v0]).astype(float)
    for k in range(1, steps + 1):
        rhs = w.copy()
        if sources is not None:
            rate, sp_, sv_ = sources
            f = np.exp(rate * k * dt)
            rhs[:N] += dt * f * sp_
            rhs[N:] += dt * f * sv_
        w = lu.solve(rhs)
        if observer is not None:
            observer(k, k * dt, w[:N], w[N:])
    return w[:N], w[N:]


def lattice_run(alpha, rho, theta, beta, n_cells, steps, u0, v0):
    """Discrete rule with reflecting walls (mass hopping out of the domain is returned)."""
    u = np.asarray(u0, float).copy()
    v = np.asarray(v0, float).copy()

    def exchange(s, u, v):
        return (1 - s * alpha) * u + s * rho * v, s * alpha * u + (1 - s * rho) * v

    for _ in range(steps):
        u, v = exchange(theta, u, v)
        left = np.concatenate([[u[0]], u[:-1]])
        right = np.concatenate([u[1:], [u[-1]]])
        u = (1 - beta) * u + 0.5 * beta * (left + right)
        u, v = exchange(1 - theta, u, v)
    return u, v


def relaxation_discrete(lam, dt, steps):
    """Implicit Euler amplification of M - phi Psi for spatially uniform data."""
    return (1.0 + lam * dt) ** (-steps)


def second_moment_unbounded(model, sigma0_sq, tau):
    """sigma^2(tau) for V0 = 0, unit mass, unbounded domain (review item F3)."""
    lam, phi, p = model.Lambda, model.phi, model.p
    return sigma0_sq + 2 * phi * tau + 2 * (p - phi) * (1 - np.exp(-lam * tau)) / lam


def equilibrium_energy_ratio_sin2(model):
    """F(inf)/F(0) for Psi0 = sin^2(pi xi), V0 = 0 on [0,1]: (2/3) phi."""
    return 2.0 * model.phi / 3.0


def fourier_eigenvalues(model, k):
    """Roots of lambda^2 + (Lambda + D k^2) lambda + Lambda phi k^2 = 0."""
    b = model.Lambda + model.D * k * k
    c = model.Lambda * model.phi * k * k
    return np.roots([1.0, b, c])
