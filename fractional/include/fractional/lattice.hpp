// Phase J: TSOM lattice with one mobile state u and N retained states v_1..v_N per node.
// Item 1 (one step Dt): (a) exchange with weight p = theta, all terms with the values before the exchange,
//     u   <- u   - p sum_i(alpha_i) u + p sum_i(rho_i v_i)
//     v_i <- v_i + p alpha_i u - p rho_i v_i
//   (b) jump: the mobile part goes half to each neighbour; the retained parts do not move;
//   (c) exchange as (a) with p = 1 - theta.
//   Required: max(theta, 1 - theta) sum_i alpha_i <= 1 and max(theta, 1 - theta) rho_i <= 1.
// Item 2: observed retained time (steps in a row without a jump), between retained states, per step,
//     G_(j,i) = [1 - (1 - theta) rho_i](1 - theta rho_i) delta_ij + theta (1 - theta) rho_i alpha_j,
//     S(k) = sum_j (G^k w)_j, w_i = alpha_i / sum(alpha); observed times -Dt/ln(eigenvalue of G).
#pragma once

#include "fractional/particles.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace frac::lattice {

using Vec = std::vector<double>;

struct Rule {
    Vec alpha, rho;
    double theta = 0.0;

    [[nodiscard]] std::size_t size() const { return alpha.size(); }
    [[nodiscard]] double alpha_sum() const {
        double s = 0.0;
        for (const double a : alpha) s += a;
        return s;
    }
    // Item 1: the conditions on alpha and rho.
    void validate() const {
        if (alpha.size() != rho.size() || alpha.empty()) throw std::invalid_argument("lattice: alpha and rho sizes");
        if (theta < 0.0 || theta > 1.0) throw std::invalid_argument("lattice: theta outside [0, 1]");
        const double pm = std::max(theta, 1.0 - theta);
        if (pm * alpha_sum() > 1.0) throw std::invalid_argument("lattice: max(theta, 1 - theta) sum(alpha) > 1");
        for (std::size_t i = 0; i < size(); ++i) {
            if (alpha[i] < 0.0 || rho[i] < 0.0) throw std::invalid_argument("lattice: negative alpha or rho");
            if (pm * rho[i] > 1.0) throw std::invalid_argument("lattice: max(theta, 1 - theta) rho_i > 1");
        }
    }
};

// Item 1 (a)/(c): exchange with weight p at one node; v has stride `stride` between the retained states.
inline void exchange(const Rule& R, double p, double& u, double* v, std::size_t stride) {
    const double u0 = u;
    double back = 0.0;
    for (std::size_t i = 0; i < R.size(); ++i) back += R.rho[i] * v[i * stride];
    u = u0 - p * R.alpha_sum() * u0 + p * back;
    for (std::size_t i = 0; i < R.size(); ++i) {
        double& vi = v[i * stride];
        vi = vi + p * R.alpha[i] * u0 - p * R.rho[i] * vi;
    }
}

// The lattice in space: nodes 0..n-1, everything mobile at the centre node at the start.
struct Field {
    std::size_t nodes = 0;
    Vec u, v;  // v[i * nodes + x]
    Field(std::size_t n, std::size_t states) : nodes(n), u(n, 0.0), v(n * states, 0.0) { u[n / 2] = 1.0; }
};

// Item 1: one step (a), (b), (c). The edges must not be reached (the caller sizes the lattice).
inline void step(const Rule& R, Field& F) {
    for (std::size_t x = 0; x < F.nodes; ++x) exchange(R, R.theta, F.u[x], &F.v[x], F.nodes);
    Vec un(F.nodes, 0.0);
    for (std::size_t x = 1; x + 1 < F.nodes; ++x) un[x] = 0.5 * (F.u[x - 1] + F.u[x + 1]);
    F.u.swap(un);
    for (std::size_t x = 0; x < F.nodes; ++x) exchange(R, 1.0 - R.theta, F.u[x], &F.v[x], F.nodes);
}

// Totals over the nodes (u, v_i) and the mean squared displacement M2 (units Dx^2): the jump adds u.
struct Totals {
    double u = 1.0;
    Vec v;
    double M2 = 0.0;
    double uJump = 1.0;  // mobile total at the jump of the last step
    explicit Totals(std::size_t states) : v(states, 0.0) {}
};

// Item 1 on the totals: the jump moves the mobile part (variance + u Dx^2) and keeps the totals.
inline void step(const Rule& R, Totals& T) {
    exchange(R, R.theta, T.u, T.v.data(), 1);
    T.uJump = T.u;
    T.M2 += T.u;
    exchange(R, 1.0 - R.theta, T.u, T.v.data(), 1);
}

// Item 2: G_(j,i), stored G[j][i].
inline std::vector<Vec> retained_matrix(const Rule& R) {
    const std::size_t n = R.size();
    const double t = R.theta;
    std::vector<Vec> G(n, Vec(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) G[j][i] = t * (1.0 - t) * R.rho[i] * R.alpha[j];
        G[i][i] += (1.0 - (1.0 - t) * R.rho[i]) * (1.0 - t * R.rho[i]);
    }
    return G;
}

// Item 2: S(k) = sum_j (G^k w)_j, w_i = alpha_i / sum(alpha), for k = 0..kmax.
inline Vec survival(const Rule& R, std::size_t kmax) {
    const auto G = retained_matrix(R);
    const std::size_t n = R.size();
    Vec w(n);
    for (std::size_t i = 0; i < n; ++i) w[i] = R.alpha[i] / R.alpha_sum();
    Vec S{1.0};
    for (std::size_t k = 1; k <= kmax; ++k) {
        Vec y(n, 0.0);
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i) y[j] += G[j][i] * w[i];
        w = y;
        double s = 0.0;
        for (const double x : w) s += x;
        S.push_back(s);
    }
    return S;
}

// Item 2: eigenvalues of G = diag(d) + c alpha rho', c = theta (1 - theta), d_i = [1 - (1 - theta) rho_i](1 - theta rho_i),
// from the secular equation 1 + c sum_i alpha_i rho_i / (d_i - lambda) = 0 (bisection; distinct d_i), descending.
inline Vec retained_eigenvalues(const Rule& R) {
    const std::size_t n = R.size();
    const double t = R.theta, c = t * (1.0 - t);
    Vec d(n), z(n);
    for (std::size_t i = 0; i < n; ++i) {
        d[i] = (1.0 - (1.0 - t) * R.rho[i]) * (1.0 - t * R.rho[i]);
        z[i] = c * R.alpha[i] * R.rho[i];
    }
    if (c == 0.0) {
        std::sort(d.begin(), d.end(), std::greater<>());
        return d;
    }
    std::vector<std::size_t> idx(n);
    for (std::size_t i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return d[a] < d[b]; });
    const auto f = [&](double l) {
        double s = 1.0;
        for (std::size_t i = 0; i < n; ++i) s += z[i] / (d[i] - l);
        return s;
    };
    double zsum = 0.0;
    for (const double x : z) zsum += x;
    Vec lam;
    for (std::size_t k = 0; k < n; ++k) {
        // f increases from -inf (at d_(k)+) to +inf (at d_(k+1)-); the last root lies in (d_max, d_max + sum z]
        double lo = d[idx[k]], hi = k + 1 < n ? d[idx[k + 1]] : d[idx[k]] + zsum;
        for (int it = 0; it < 200; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (mid <= lo || mid >= hi) break;
            (f(mid) > 0.0 ? hi : lo) = mid;
        }
        lam.push_back(0.5 * (lo + hi));
    }
    std::sort(lam.begin(), lam.end(), std::greater<>());
    return lam;
}

// Item 2 by particles: each particle starts retained in state i (probability w_i) at the jump of a step;
// per step: exchange with 1 - theta, exchange with theta of the next step, jump if mobile (end). Returns
// count[k] = number of particles with no jump in the next k steps, k = 0..kmax.
inline std::vector<std::uint64_t> survival_particles(const Rule& R, std::size_t kmax, std::uint64_t particles,
                                                     frac::particles::Random& r) {
    const std::size_t n = R.size();
    const double A = R.alpha_sum();
    std::vector<std::uint64_t> count(kmax + 1, 0);
    const auto exchange_particle = [&](int& state, double p) {
        const double x = r.open_unit();
        if (state >= 0) {
            if (x < p * R.rho[static_cast<std::size_t>(state)]) state = -1;
            return;
        }
        double c = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            c += p * R.alpha[j];
            if (x < c) {
                state = static_cast<int>(j);
                return;
            }
        }
    };
    for (std::uint64_t q = 0; q < particles; ++q) {
        int state = static_cast<int>(n - 1);
        const double x = r.open_unit() * A;
        double c = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            c += R.alpha[i];
            if (x < c) {
                state = static_cast<int>(i);
                break;
            }
        }
        ++count[0];
        for (std::size_t k = 1; k <= kmax; ++k) {
            exchange_particle(state, 1.0 - R.theta);
            exchange_particle(state, R.theta);
            if (state < 0) break;  // mobile at the jump: jumps
            ++count[k];
        }
    }
    return count;
}

}  // namespace frac::lattice
