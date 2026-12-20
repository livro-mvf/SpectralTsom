"""Helpers for the limit studies V02-V07 (parameters approach a degenerate value as epsilon -> small, never 0).

Reference solutions use the *same* discretisation as tsomc_run (cell-centred FV, reflecting no-flux
stencil, implicit Euler, same N and dtau), so that the measured error isolates the effect of epsilon and
contains no discretisation error of the limit model.
"""

from __future__ import annotations

import math
import shutil
import tempfile
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import plotting as P
from .reference import neumann_laplacian
from .runner import read_csv, run


EPS_LIST = [1e-2, 1e-3, 1e-4, 1e-6, 1e-8]


def laplacian_eigenvalue(k, N):
    """Eigenvalue (positive) of the reflecting FV Laplacian for cos(k pi x_i), x_i cell centres."""
    h = 1.0 / N
    return (2.0 - 2.0 * math.cos(k * math.pi * h)) / (h * h)


def mode_amplitude(f, x, k):
    """Projection of a cell-centred profile on cos(k pi x) (exact discrete orthogonality)."""
    N = len(x)
    return float(2.0 / N * np.sum(np.asarray(f) * np.cos(k * math.pi * x))) if k else float(np.mean(f))


def compact_mode_discrete(model, mu, dt, steps, psi_hat, m_hat):
    """Exact implicit-Euler evolution of one Fourier mode of the compact (Psi, M) system."""
    A = np.array([[0.0, -mu], [model.Lambda * model.phi, -model.Lambda - model.D * mu]])
    B = np.linalg.inv(np.eye(2) - dt * A)
    return np.linalg.matrix_power(B, steps) @ np.array([psi_hat, m_hat])


def compact_mode_continuum(model, k, tau, psi_hat, m_hat):
    """Exact continuum evolution exp(tau A) of one Fourier mode (wavenumber k pi)."""
    from scipy.linalg import expm
    kk = (k * math.pi) ** 2
    A = np.array([[0.0, -kk], [model.Lambda * model.phi, -model.Lambda - model.D * kk]])
    return expm(tau * A) @ np.array([psi_hat, m_hat])


def heat_mode_discrete(D, mu, dt, steps, amp):
    return amp * (1.0 + dt * D * mu) ** (-steps)


def solve_heat(N, dt, steps, u0, D):
    h = 1.0 / N
    lu = spla.splu((sp.identity(N) - dt * D * neumann_laplacian(N, h)).tocsc())
    u = np.asarray(u0, float).copy()
    for _ in range(steps):
        u = lu.solve(u)
    return u


def solve_mim(N, dt, steps, u0, v0, lam_c, lam_r):
    """Classical mobile-immobile model: U_t = U_xx - Lc U + Lr V, V_t = Lc U - Lr V (same scheme)."""
    h = 1.0 / N
    L = neumann_laplacian(N, h)
    I = sp.identity(N)
    A = sp.bmat([[I - dt * (L - lam_c * I), -dt * lam_r * I], [-dt * lam_c * I, I + dt * lam_r * I]]).tocsc()
    lu = spla.splu(A)
    w = np.concatenate([u0, v0]).astype(float)
    for _ in range(steps):
        w = lu.solve(w)
    return w[:N], w[N:]


def operator_condition(model, N, dt, boundary=None):
    """2-norm condition number of the assembled (Psi, M) operator (dense, small N)."""
    tmp = Path(tempfile.mkdtemp(prefix="tsomc_cond_"))
    try:
        run(tmp, model, N, dt, 1, np.ones(N), np.zeros(N), boundary=boundary, dump_operator=True, run_id="cond")
        d = read_csv(tmp / "out" / "operator.csv")
        A = np.zeros((2 * N, 2 * N))
        for r, c, v in zip(d["row"].astype(int), d["col"].astype(int), d["value"]):
            A[r, c] += v
        return float(np.linalg.cond(A))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def fit_slope(eps, err, use=3):
    """Least-squares slope of log(err) vs log(eps) on the `use` largest eps (pre-asymptotic floor excluded)."""
    e = np.asarray(eps, float)
    r = np.asarray(err, float)
    order = np.argsort(-e)[:use]
    ok = r[order] > 0
    if ok.sum() < 2:
        return float("nan")
    return float(np.polyfit(np.log(e[order][ok]), np.log(r[order][ok]), 1)[0])


def figure_error_vs_eps(case_dir, stem, series, ylabel, title, slope=1.0, note="", styles=None):
    """series: {label: (eps_list, err_list)}. Log-log with a reference slope.
    styles: optional {label: matplotlib kwargs}; required beyond 5 series (colours are never cycled)."""
    if styles is None and len(series) > 5:
        raise ValueError("more than 5 series: pass explicit styles (encode a second factor by line style)")
    P.setup()
    fig, ax = P.plt.subplots(figsize=(4.4, 3.4))
    cols = P.CATEGORICAL + ["#1baf7a", "#eda100", "#e87ba4"]
    marks = ["o", "s", "^", "D", "v"]
    allv = []
    for i, (lab, (e, r)) in enumerate(series.items()):
        e, r = np.asarray(e, float), np.asarray(r, float)
        ok = r > 0
        st = dict(mfc="white", ms=5, lw=1.2)
        if styles and lab in styles:
            st.update(styles[lab])
        else:
            st.update(color=cols[i], marker=marks[i])
        ax.loglog(e[ok], r[ok], label=lab, **st)
        allv += list(r[ok])
    if allv:
        e0 = 1e-2
        ref = max(allv)
        es = np.array([1e-8, 1e-2])
        ax.loglog(es, ref * (es / e0) ** slope, color=P.INK2, ls="--", lw=0.8, label=f"slope {slope:g}")
    ax.set_xlabel(r"$\varepsilon$")
    ax.set_ylabel(ylabel)
    if note:
        ax.text(0.03, 0.03, note, transform=ax.transAxes, fontsize=6.5, color=P.INK2)
    ax.legend(fontsize=6.5, loc="upper left")
    P.panel_label(ax, title)
    fig.tight_layout()
    P.save(fig, Path(case_dir) / "figures", stem)
