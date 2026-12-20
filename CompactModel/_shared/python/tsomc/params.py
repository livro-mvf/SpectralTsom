"""Independent and derived parameters of the compact TSOM.

Independent: alpha, rho, theta, beta and exactly one of lambda / dtau_micro.
Everything else is derived here and written to every CSV row.
"""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Model:
    alpha: float
    rho: float
    theta: float
    lam: float | None = None          # Lambda_theta given directly
    dtau_micro: float | None = None   # or the lattice step
    beta: float = 1.0                 # only enters h_micro/L

    def __post_init__(self):
        if (self.lam is None) == (self.dtau_micro is None):
            raise ValueError("give exactly one of lam / dtau_micro")
        for name in ("alpha", "rho", "theta", "beta"):
            v = getattr(self, name)
            if not 0.0 <= v <= 1.0:
                raise ValueError(f"{name}={v} outside [0, 1]")
        if self.sigma <= 0.0:
            raise ValueError("sigma = alpha + rho must be positive (degenerate case handled separately)")

    @classmethod
    def from_lambda_c(cls, alpha, rho, theta, lambda_c, beta=1.0):
        """Historical tables give Lambda_c; Lambda_r = Lambda_c rho/alpha is implied."""
        return cls(alpha, rho, theta, lam=lambda_c * (alpha + rho) / alpha, beta=beta)

    @property
    def sigma(self): return self.alpha + self.rho
    @property
    def phi(self): return self.rho / self.sigma
    @property
    def C(self): return 1.0 - self.sigma * self.theta * (1.0 - self.theta)
    @property
    def D(self): return 1.0 - self.alpha * self.C
    @property
    def Lambda(self): return self.lam if self.lam is not None else self.sigma * self.C / self.dtau_micro
    @property
    def tau_micro(self): return self.dtau_micro if self.dtau_micro is not None else self.sigma * self.C / self.lam
    @property
    def Lambda_c(self): return (1.0 - self.phi) * self.Lambda
    @property
    def Lambda_r(self): return self.phi * self.Lambda
    @property
    def p(self): return 1.0 - self.alpha * self.theta
    @property
    def q(self): return 1.0 - self.sigma * self.theta
    @property
    def R(self): return self.alpha * (1.0 - self.theta)
    @property
    def h_micro_over_L(self):
        """From dtau_micro = (beta/2)(h_micro/L)^2."""
        return math.sqrt(2.0 * self.tau_micro / self.beta)

    def yaml_block(self):
        d = {"alpha": self.alpha, "rho": self.rho, "theta": self.theta}
        if self.lam is not None:
            d["lambda"] = self.lam
        else:
            d["dtau_micro"] = self.dtau_micro
        return d

    def columns(self):
        return {
            "theta": self.theta, "alpha": self.alpha, "rho": self.rho, "beta": self.beta,
            "phi": self.phi, "sigma": self.sigma, "C_theta": self.C, "D_theta": self.D,
            "Lambda_theta": self.Lambda, "Lambda_c": self.Lambda_c, "Lambda_r": self.Lambda_r,
            "p": self.p, "q": self.q, "dtau_micro": self.tau_micro, "h_micro_over_L": self.h_micro_over_L,
        }


def legacy_steps(N: int, tau_final: float, C: float):
    """Legacy convention: steps = ceil(tau_f / (C h^2)), dt = tau_f / steps."""
    h = 1.0 / N
    steps = math.ceil(tau_final / (C * h * h) - 1e-9)
    return tau_final / steps, steps
