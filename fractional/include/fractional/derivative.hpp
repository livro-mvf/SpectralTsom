// Discrete Riemann-Liouville derivative of order 1 - gamma, its exact value on powers of t,
// and the Mittag-Leffler function used as reference in Phase A.
#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace frac {

// Eq. (3): Grunwald-Letnikov weights w_0 = 1, w_j = (1 - (2 - gamma)/j) w_{j-1}, j = 0..n.
inline std::vector<double> gl_weights(double gamma, std::size_t n) {
    std::vector<double> w(n + 1);
    w[0] = 1.0;
    for (std::size_t j = 1; j <= n; ++j) w[j] = (1.0 - (2.0 - gamma) / static_cast<double>(j)) * w[j - 1];
    return w;
}

// Eq. (3): D_t^(1-gamma) y(t_n) ~ dt^(gamma-1) sum_{j=0..n} w_j y^(n-j), with y = {y^0, ..., y^n}.
inline double gl_derivative(const std::vector<double>& y, const std::vector<double>& w, double dt, double gamma) {
    const std::size_t n = y.size() - 1;
    if (w.size() < n + 1) throw std::invalid_argument("gl_derivative: too few weights");
    double sum = 0.0;
    for (std::size_t j = 0; j <= n; ++j) sum += w[j] * y[n - j];
    return std::pow(dt, gamma - 1.0) * sum;
}

// Phase A2, L1 formula:
// dt^(gamma-1)/Gamma(1+gamma) * sum_{j=0..n-1} [(j+1)^gamma - j^gamma] (y^(n-j) - y^(n-j-1)).
inline double l1_derivative(const std::vector<double>& y, double dt, double gamma) {
    const std::size_t n = y.size() - 1;
    double sum = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        const double jd = static_cast<double>(j);
        sum += (std::pow(jd + 1.0, gamma) - std::pow(jd, gamma)) * (y[n - j] - y[n - j - 1]);
    }
    return std::pow(dt, gamma - 1.0) / std::tgamma(1.0 + gamma) * sum;
}

// Eq. (7): D_t^(1-gamma) t^p = Gamma(p+1)/Gamma(p+gamma) * t^(p+gamma-1).
inline double rl_power(double p, double gamma, double t) {
    return std::tgamma(p + 1.0) / std::tgamma(p + gamma) * std::pow(t, p + gamma - 1.0);
}

// Phase A3 reference: E_gamma(z) = sum_k z^k / Gamma(gamma k + 1), summed until |term| < tolerance.
inline double mittag_leffler(double gamma, double z, double tolerance) {
    long double sum = 0.0L;
    for (int k = 0; k < 100000; ++k) {
        const double kd = static_cast<double>(k);
        const double logMagnitude = (k == 0 ? 0.0 : kd * std::log(std::fabs(z))) - std::lgamma(gamma * kd + 1.0);
        const double term = std::exp(logMagnitude) * ((z < 0.0 && k % 2 == 1) ? -1.0 : 1.0);
        sum += static_cast<long double>(term);
        if (k > 2 && std::fabs(term) < tolerance) return static_cast<double>(sum);
    }
    throw std::runtime_error("mittag_leffler: series did not converge");
}

}  // namespace frac
