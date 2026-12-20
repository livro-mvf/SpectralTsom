// Exact single-mode solutions of the fractional model (Phase C), by numerical Laplace inversion,
// and the closed form of the classical mobile-immobile model (gamma = 1).
#pragma once

#include <cmath>
#include <complex>
#include <numbers>
#include <utility>

namespace frac {

using cplx = std::complex<double>;

// Inverse Laplace transform f(t) = (1/2 pi i) int e^(st) F(s) ds on the Talbot contour of
// Eq. (3.3) of Trefethen, Weideman & Schmelzer, BIT 46, 653-670 (2006):
//   s(theta) = (M/t) (-0.6122 + 0.5017 theta cot(0.6407 theta) + 0.2645 i theta),  theta in (-pi, pi),
// midpoint rule with M nodes; F must be analytic off the negative real axis and F(conj s) = conj F(s).
template <class F>
double talbot_inverse(const F& transform, double t, int M) {
    constexpr double a = -0.6122, b = 0.5017, c = 0.6407, d = 0.2645;
    const double scale = static_cast<double>(M) / t;
    double sum = 0.0;
    for (int k = M / 2; k < M; ++k) {  // nodes with theta > 0; the others are their conjugates
        const double theta = -std::numbers::pi + (2.0 * k + 1.0) * std::numbers::pi / M;
        const double ct = std::cos(c * theta) / std::sin(c * theta);
        const cplx s = scale * cplx(a + b * theta * ct, d * theta);
        const cplx ds = scale * cplx(b * ct - b * c * theta / std::pow(std::sin(c * theta), 2), d);
        sum += (std::exp(s * t) * transform(s) * ds).imag();
    }
    return 2.0 * sum / M;
}

// Laplace transforms of one mode with decay rate lambda = D Q^2 (Q^2 possibly the discrete one),
// from (1)-(2) with S1 = S2 = 0 and initial amplitudes u0, v0 (L[D^(1-gamma) v] = s^(1-gamma) v^):
//   u^ = (u0 + v0 kb/(s^gamma + kb)) / (s + lambda + ka s^gamma/(s^gamma + kb))
//   v^ = s^(gamma-1) (v0 + ka u^) / (s^gamma + kb)
// For u0 = 1, v0 = 0 these are the Phase C formulas.
struct ModeTransform {
    double lambda, ka, kb, gamma, u0, v0;

    [[nodiscard]] cplx u(cplx s) const {
        const cplx sg = std::pow(s, gamma);
        return (u0 + v0 * kb / (sg + kb)) / (s + lambda + ka * sg / (sg + kb));
    }
    [[nodiscard]] cplx v(cplx s) const {
        const cplx sg = std::pow(s, gamma);
        return sg / s * (v0 + ka * u(s)) / (sg + kb);
    }
};

// Classical mobile-immobile model (gamma = 1) for one mode:
//   u' = -(lambda + ka) u + kb v,  v' = ka u - kb v,
// solved through the two real eigenvalues r1, r2 of the matrix. Returns {u(t), v(t)}.
inline std::pair<double, double> mim_mode(double lambda, double ka, double kb, double u0, double v0, double t) {
    const double tr = -(lambda + ka + kb);
    const double det = lambda * kb;
    const double root = std::sqrt(tr * tr - 4.0 * det);
    const double r1 = 0.5 * (tr + root), r2 = 0.5 * (tr - root);
    // u = c1 e^(r1 t) + c2 e^(r2 t); v = (u' + (lambda + ka) u) / kb
    const double du0 = -(lambda + ka) * u0 + kb * v0;
    const double c1 = (du0 - r2 * u0) / (r1 - r2), c2 = u0 - c1;
    const double e1 = std::exp(r1 * t), e2 = std::exp(r2 * t);
    const double u = c1 * e1 + c2 * e2;
    const double v = (c1 * (r1 + lambda + ka) * e1 + c2 * (r2 + lambda + ka) * e2) / kb;
    return {u, v};
}

}  // namespace frac
