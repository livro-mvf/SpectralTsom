// Mobile-immobile model with N exchange rates (Phase E):
//   (9)  u_t + sum_i (v_i)_t = D u_xx,  (v_i)_t = a_i u - b_i v_i,  v = sum_i v_i
// Same cells, walls (Eq. 6) and tridiagonal solver as the fractional model; no history sum.
#pragma once

#include "fractional/solver.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace frac {

// Neumaier compensated summation: the sums over the rates in Eq. (10) are accumulated with it so that
// round-off does not build up in the mass when there are many rates and many steps.
struct CompensatedSum {
    double sum = 0.0, compensation = 0.0;
    void add(double x) {
        const double t = sum + x;
        compensation += std::fabs(sum) >= std::fabs(x) ? (sum - t) + x : (x - t) + sum;
        sum = t;
    }
    [[nodiscard]] double value() const { return sum + compensation; }
};

class MultiRateSolver {
public:
    MultiRateSolver(double D, std::vector<double> a, std::vector<double> b, const Wall& west, const Wall& east,
                    std::size_t N, double dt, const std::vector<double>& u0, const std::vector<std::vector<double>>& v0)
        : D_(D), a_(std::move(a)), b_(std::move(b)), west_(west), east_(east), N_(N),
          h_(1.0 / static_cast<double>(N)), dt_(dt), u_(u0), v_(v0), westDen_(3.0 * west.a * h_ - 8.0 * west.b),
          eastDen_(3.0 * east.a * h_ + 8.0 * east.b) {
        if (a_.size() != b_.size() || v_.size() != a_.size()) throw std::invalid_argument("MultiRateSolver: rates");
        if (N < 2 || u0.size() != N) throw std::invalid_argument("MultiRateSolver: bad sizes");
        for (const auto& vi : v_) {
            if (vi.size() != N) throw std::invalid_argument("MultiRateSolver: bad sizes");
        }
        if (westDen_ == 0.0 || eastDen_ == 0.0) throw std::invalid_argument("MultiRateSolver: degenerate wall");
    }

    // Eq. (10):
    //   [1 + sum_i dt a_i/(1 + b_i dt)] u^n - dt D L u^n = u^(n-1) + sum_i v_i^(n-1) b_i dt/(1 + b_i dt)
    //   v_i^n = (v_i^(n-1) + dt a_i u^n)/(1 + b_i dt)
    // with L and the wall gradients of Eqs. (5)-(6). Returns the mass-balance residual of the step:
    //   h sum (u^n + v^n - u^(n-1) - v^(n-1)) - dt D (u_x(1) - u_x(0)).
    double step(double gWest, double gEast) {
        CompensatedSum cSum;
        cSum.add(1.0);
        for (std::size_t k = 0; k < a_.size(); ++k) cSum.add(dt_ * a_[k] / (1.0 + b_[k] * dt_));
        const double cDiag = cSum.value();
        const double r = dt_ * D_ / h_;
        std::vector<CompensatedSum> rhsSum(N_);
        for (std::size_t i = 0; i < N_; ++i) rhsSum[i].add(u_[i]);
        for (std::size_t k = 0; k < a_.size(); ++k) {
            const double f = b_[k] * dt_ / (1.0 + b_[k] * dt_);
            for (std::size_t i = 0; i < N_; ++i) rhsSum[i].add(f * v_[k][i]);
        }
        std::vector<double> lower(N_, -r / h_), diag(N_, cDiag + 2.0 * r / h_), upper(N_, -r / h_), rhs(N_);
        for (std::size_t i = 0; i < N_; ++i) rhs[i] = rhsSum[i].value();
        diag[0] = cDiag + r / h_ + 9.0 * r * west_.a / westDen_;
        upper[0] = -r / h_ - r * west_.a / westDen_;
        rhs[0] += 8.0 * r * gWest / westDen_;
        diag[N_ - 1] = cDiag + r / h_ + 9.0 * r * east_.a / eastDen_;
        lower[N_ - 1] = -r / h_ - r * east_.a / eastDen_;
        rhs[N_ - 1] += 8.0 * r * gEast / eastDen_;
        const std::vector<double> uNew = thomas(lower, diag, upper, rhs);

        double change = 0.0;
        for (std::size_t i = 0; i < N_; ++i) change += uNew[i] - u_[i];
        for (std::size_t k = 0; k < a_.size(); ++k) {
            for (std::size_t i = 0; i < N_; ++i) {
                const double vNew = (v_[k][i] + dt_ * a_[k] * uNew[i]) / (1.0 + b_[k] * dt_);
                change += vNew - v_[k][i];
                v_[k][i] = vNew;
            }
        }
        // Eq. (6) wall gradients
        const double gradWest = (9.0 * west_.a * uNew[0] - west_.a * uNew[1] - 8.0 * gWest) / westDen_;
        const double gradEast = (east_.a * uNew[N_ - 2] - 9.0 * east_.a * uNew[N_ - 1] + 8.0 * gEast) / eastDen_;
        u_ = uNew;
        return h_ * change - dt_ * D_ * (gradEast - gradWest);
    }

    [[nodiscard]] const std::vector<double>& u() const { return u_; }
    [[nodiscard]] const std::vector<std::vector<double>>& v_rates() const { return v_; }
    [[nodiscard]] std::vector<double> v() const {
        std::vector<double> s(N_, 0.0);
        for (const auto& vi : v_) {
            for (std::size_t i = 0; i < N_; ++i) s[i] += vi[i];
        }
        return s;
    }

private:
    double D_;
    std::vector<double> a_, b_;
    Wall west_, east_;
    std::size_t N_;
    double h_, dt_;
    std::vector<double> u_;
    std::vector<std::vector<double>> v_;
    double westDen_, eastDen_;
};

// Eq. (11): Laplace transform of the mobile fraction, everything mobile at t = 0:
//   m^(s) = 1 / (s [1 + sum_i a_i/(s + b_i)]).
struct MobileFractionTransform {
    std::vector<double> a, b;
    [[nodiscard]] std::complex<double> operator()(std::complex<double> s) const {
        std::complex<double> sum = 1.0;
        for (std::size_t i = 0; i < a.size(); ++i) sum += a[i] / (s + b[i]);
        return 1.0 / (s * sum);
    }
};

// exp(A t) x for a small dense matrix A (row-major n x n): Taylor series of degree 30 after scaling
// A t by 2^-s to 1-norm <= 0.5, then s squarings. Used as the exact reference of Phase E3.
inline std::vector<double> expm_apply(const std::vector<double>& A, std::size_t n, double t,
                                      const std::vector<double>& x) {
    double norm = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        double col = 0.0;
        for (std::size_t i = 0; i < n; ++i) col += std::fabs(A[i * n + j] * t);
        norm = std::max(norm, col);
    }
    int s = 0;
    while (norm > 0.5) {
        norm *= 0.5;
        ++s;
    }
    const double scale = t * std::ldexp(1.0, -s);
    std::vector<double> B(n * n), E(n * n, 0.0), term(n * n, 0.0), tmp(n * n);
    for (std::size_t i = 0; i < n * n; ++i) B[i] = A[i] * scale;
    for (std::size_t i = 0; i < n; ++i) {
        E[i * n + i] = 1.0;
        term[i * n + i] = 1.0;
    }
    const auto multiply = [n](const std::vector<double>& X, const std::vector<double>& Y, std::vector<double>& Z) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (std::size_t k = 0; k < n; ++k) sum += X[i * n + k] * Y[k * n + j];
                Z[i * n + j] = sum;
            }
        }
    };
    for (int k = 1; k <= 30; ++k) {
        multiply(term, B, tmp);
        for (std::size_t i = 0; i < n * n; ++i) {
            term[i] = tmp[i] / k;
            E[i] += term[i];
        }
    }
    for (int k = 0; k < s; ++k) {
        multiply(E, E, tmp);
        E = tmp;
    }
    std::vector<double> y(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) y[i] += E[i * n + j] * x[j];
    }
    return y;
}

}  // namespace frac
