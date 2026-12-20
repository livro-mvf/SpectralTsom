// Cell-centred finite volumes + implicit Euler for the fractional mobile-immobile model
//   (1) u_t + v_t = D u_xx + S1
//   (2) v_t = ka u - kb D_t^(1-gamma) v + S2
// on x in [0, 1], uniform cells h = 1/N, walls a u + b u_x = g(t). One tridiagonal system per step.
#pragma once

#include "fractional/derivative.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace frac {

// Thomas algorithm for a tridiagonal system (lower[0] and upper[N-1] unused).
inline std::vector<double> thomas(const std::vector<double>& a, std::vector<double> b,
                                  const std::vector<double>& c, std::vector<double> d) {
    const std::size_t n = b.size();
    for (std::size_t i = 1; i < n; ++i) {
        const double m = a[i] / b[i - 1];
        b[i] -= m * c[i - 1];
        d[i] -= m * d[i - 1];
    }
    std::vector<double> x(n);
    x[n - 1] = d[n - 1] / b[n - 1];
    for (std::size_t i = n - 1; i-- > 0;) x[i] = (d[i] - c[i] * x[i + 1]) / b[i];
    return x;
}

struct Coefficients {
    double D, ka, kb, gamma;
};

struct Wall {
    double a, b;  // a u + b u_x = g(t)
};

// Errors planted on purpose (Phase C6); none in every other use.
enum class Fault {
    none,
    weights_gamma,       // weights of order gamma instead of 1 - gamma
    swap_ka_kb,          // ka and kb exchanged
    dt_for_dt_gamma,     // q = kb dt instead of kb dt^gamma
    omit_D,              // D left out of the transport term
    truncate_history,    // only the most recent half of the history
    no_v_in_balance,     // v^(n-1) missing from the right side of Eq. (5)
    correction_history_only,  // C3: v^0/(1+q) in the history sum but original v^0 as v^(n-1) of Eq. (4)
};

struct Options {
    bool correctInitialV = false;  // Phase C3: v^0 -> v^0/(1+q) in Eq. (4), original v^0 kept in Eq. (5)
    Fault fault = Fault::none;
};

class Solver {
public:
    Solver(const Coefficients& c, const Wall& west, const Wall& east, std::size_t N, double dt, std::size_t steps,
           const std::vector<double>& u0, const std::vector<double>& v0, const Options& options = {})
        : c_(planted(c, options.fault)), west_(west), east_(east), N_(N), h_(1.0 / static_cast<double>(N)),
          dt_(dt), q_(c_.kb * (options.fault == Fault::dt_for_dt_gamma ? dt : std::pow(dt, c_.gamma))),
          w_(gl_weights(options.fault == Fault::weights_gamma ? 1.0 - c_.gamma : c_.gamma, steps)), u_(u0),
          v0_(v0), vHistory_((steps + 1) * N), westDen_(3.0 * west.a * h_ - 8.0 * west.b),
          eastDen_(3.0 * east.a * h_ + 8.0 * east.b), fault_(options.fault) {
        if (N < 2 || u0.size() != N || v0.size() != N) throw std::invalid_argument("Solver: bad sizes");
        if (westDen_ == 0.0 || eastDen_ == 0.0) throw std::invalid_argument("Solver: degenerate wall condition");
        const double scale = options.correctInitialV ? 1.0 / (1.0 + q_) : 1.0;
        for (std::size_t i = 0; i < N; ++i) vHistory_[i] = scale * v0[i];
    }

    // Eq. (6), west wall: u_x(0) = (9a u_1 - a u_2 - 8g) / (3ah - 8b).
    [[nodiscard]] double west_gradient(const std::vector<double>& u, double g) const {
        return (9.0 * west_.a * u[0] - west_.a * u[1] - 8.0 * g) / westDen_;
    }

    // Eq. (6), east wall: u_x(1) = (a u_(N-1) - 9a u_N + 8g) / (3ah + 8b).
    [[nodiscard]] double east_gradient(const std::vector<double>& u, double g) const {
        return (east_.a * u[N_ - 2] - 9.0 * east_.a * u[N_ - 1] + 8.0 * g) / eastDen_;
    }

    // Eqs. (4)-(6): advance from t_(n-1) to t_n. S1, S2 at the cell centres at t_n; gWest, gEast = g(t_n).
    // Returns the mass-balance residual of the step:
    //   h sum (u^n + v^n - u^(n-1) - v^(n-1)) - dt [D (u_x(1) - u_x(0)) + h sum S1^n].
    double step(const std::vector<double>& S1, const std::vector<double>& S2, double gWest, double gEast) {
        ++n_;
        if ((n_ + 1) * N_ > vHistory_.size()) throw std::runtime_error("Solver: more steps than allocated");
        const double* vPrev = &vHistory_[(n_ - 1) * N_];
        // Eq. (5) uses the original v^0 even when Eq. (4) uses the corrected one.
        const double* vPrevBalance = n_ == 1 ? v0_.data() : vPrev;
        const double* vPrevG = (fault_ == Fault::correction_history_only && n_ == 1) ? v0_.data() : vPrev;

        // Eq. (4): G = (v^(n-1) - q sum_{j=1..n} w_j v^(n-j) + dt S2^n) / (1 + q).
        std::vector<double> history(N_, 0.0);
        const std::size_t jMax = fault_ == Fault::truncate_history ? (n_ + 1) / 2 : n_;
        for (std::size_t j = 1; j <= jMax; ++j) {
            const double wj = w_[j];
            const double* vj = &vHistory_[(n_ - j) * N_];
            for (std::size_t i = 0; i < N_; ++i) history[i] += wj * vj[i];
            historyOps_ += N_;
        }
        std::vector<double> G(N_);
        for (std::size_t i = 0; i < N_; ++i) G[i] = (vPrevG[i] - q_ * history[i] + dt_ * S2[i]) / (1.0 + q_);

        // Eq. (5): (1 + dt ka/(1+q)) u^n - dt D L u^n = u^(n-1) + v^(n-1) - G + dt S1^n,
        // L u_i = (F_(i+1/2) - F_(i-1/2)) / h, interior F = (u_(i+1) - u_i)/h, wall F from Eq. (6).
        const double cDiag = 1.0 + dt_ * c_.ka / (1.0 + q_);
        const double r = dt_ * (fault_ == Fault::omit_D ? 1.0 : c_.D) / h_;
        std::vector<double> lower(N_, -r / h_), diag(N_, cDiag + 2.0 * r / h_), upper(N_, -r / h_), rhs(N_);
        const double vWeight = fault_ == Fault::no_v_in_balance ? 0.0 : 1.0;
        for (std::size_t i = 0; i < N_; ++i) rhs[i] = u_[i] + vWeight * vPrevBalance[i] - G[i] + dt_ * S1[i];
        diag[0] = cDiag + r / h_ + 9.0 * r * west_.a / westDen_;
        upper[0] = -r / h_ - r * west_.a / westDen_;
        rhs[0] += 8.0 * r * gWest / westDen_;
        diag[N_ - 1] = cDiag + r / h_ + 9.0 * r * east_.a / eastDen_;
        lower[N_ - 1] = -r / h_ - r * east_.a / eastDen_;
        rhs[N_ - 1] += 8.0 * r * gEast / eastDen_;
        const std::vector<double> uNew = thomas(lower, diag, upper, rhs);

        // Eq. (4): v^n = G + dt ka u^n / (1 + q).
        double* vNew = &vHistory_[n_ * N_];
        for (std::size_t i = 0; i < N_; ++i) vNew[i] = G[i] + dt_ * c_.ka * uNew[i] / (1.0 + q_);

        double change = 0.0, source = 0.0;
        for (std::size_t i = 0; i < N_; ++i) {
            change += (uNew[i] + vNew[i]) - (u_[i] + vPrevBalance[i]);
            source += S1[i];
        }
        const double flux = c_.D * (east_gradient(uNew, gEast) - west_gradient(uNew, gWest));
        u_ = uNew;
        return h_ * change - dt_ * (flux + h_ * source);
    }

    [[nodiscard]] const std::vector<double>& u() const { return u_; }
    // Multiply-adds performed by the history sum of Eq. (4) so far (Phase C5).
    [[nodiscard]] unsigned long long history_operations() const { return historyOps_; }
    [[nodiscard]] std::vector<double> v() const {
        return {vHistory_.begin() + static_cast<std::ptrdiff_t>(n_ * N_),
                vHistory_.begin() + static_cast<std::ptrdiff_t>((n_ + 1) * N_)};
    }

private:
    static Coefficients planted(Coefficients c, Fault fault) {
        if (fault == Fault::swap_ka_kb) std::swap(c.ka, c.kb);
        return c;
    }

    Coefficients c_;
    Wall west_, east_;
    std::size_t N_;
    double h_, dt_, q_;
    std::vector<double> w_;
    std::vector<double> u_;
    std::vector<double> v0_;        // original v^0, used by Eq. (5) at the first step
    std::vector<double> vHistory_;  // v^0, ..., v^n, N values each
    double westDen_, eastDen_;
    Fault fault_;
    std::size_t n_ = 0;
    unsigned long long historyOps_ = 0;
};

}  // namespace frac
