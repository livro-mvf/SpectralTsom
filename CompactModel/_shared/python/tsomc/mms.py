"""Manufactured sources generated symbolically from the corrected equations.

Fields are given as Psi(x,t) = exp(r t) fPsi(x), V(x,t) = exp(r t) fV(x). Sources
come from the (Psi, V) system with the derived sign (-q); S_M = p S_Psi - q S_V
is checked against an independent derivation from the canonical equation.
"""

from __future__ import annotations

import numpy as np
import sympy as sp

x, t = sp.symbols("x t", real=True)


def build(model, f_psi, f_v, rate=-1):
    a, r, th = (sp.nsimplify(v) for v in (model.alpha, model.rho, model.theta))
    lam = sp.nsimplify(model.Lambda)
    phi = r / (a + r)
    lc = (1 - phi) * lam
    C = 1 - (a + r) * th * (1 - th)
    D = 1 - a * C
    p, q, R = 1 - a * th, 1 - (a + r) * th, a * (1 - th)
    e = sp.exp(rate * t)
    Psi, V = e * f_psi, e * f_v
    M = p * Psi - q * V

    S_psi = sp.diff(Psi, t) - (p * sp.diff(Psi, x, 2) - q * sp.diff(V, x, 2))
    S_v = sp.diff(V, t) - (lc * Psi - lam * V + R * p * sp.diff(Psi, x, 2) - R * q * sp.diff(V, x, 2))
    S_m_canonical = sp.diff(M, t) - (D * sp.diff(M, x, 2) - lam * (M - phi * Psi))
    S_m = p * S_psi - q * S_v

    checks = {
        "S_M_identity": sp.simplify(S_m - S_m_canonical),
        "psi_residual": sp.simplify(sp.diff(Psi, t) - sp.diff(M, x, 2) - S_psi),
        # V equation written with R*M_xx (as in tsomc_run) must give the same S_V.
        "v_residual_RM": sp.simplify(sp.diff(V, t) - (lc * Psi - lam * V + R * sp.diff(M, x, 2)) - S_v),
    }
    for k, val in checks.items():
        if val != 0:
            raise AssertionError(f"MMS symbolic check {k} failed: {val}")

    strip = lambda s: sp.simplify(s / e)
    fn = {k: sp.lambdify(x, strip(s), "numpy") for k, s in
          (("psi", S_psi), ("m", S_m), ("v", S_v))}
    exact = {k: sp.lambdify((x, t), s, "numpy") for k, s in (("psi", Psi), ("v", V), ("m", M))}
    return {"rate": rate, "src": fn, "exact": exact,
            "S_psi": strip(S_psi), "S_v": strip(S_v), "S_m": strip(S_m)}


def profile(fn, xs):
    return np.broadcast_to(np.asarray(fn(xs), float), xs.shape).copy()
