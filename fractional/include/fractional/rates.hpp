// Discrete distribution of exchange rates from a truncated power law p(b) ~ b^exponent on [lo, hi]
// (Phase E5, reused by the truncated model of Phase F).
#pragma once

#include <cmath>
#include <vector>

namespace frac {

// Integral of b^k on [lo, hi], without cancellation when k + 1 is near zero; logarithm when k = -1.
inline double power_integral(double k, double lo, double hi) {
    if (k == -1.0) return std::log(hi / lo);
    return std::pow(lo, k + 1.0) * std::expm1((k + 1.0) * std::log(hi / lo)) / (k + 1.0);
}

struct Rates {
    std::vector<double> a, b, w, c;
};

// Equal intervals in log b (`bins` of them); with p ~ b^exponent normalised on [lo, hi]:
// w_j = int p, c_j = int p/b, a_j = ka w_j, b_j = w_j / c_j.
inline Rates bin_rates(double exponent, double lo, double hi, int bins, double ka) {
    const double Z = power_integral(exponent, lo, hi);
    Rates r;
    for (int j = 0; j < bins; ++j) {
        const double b0 = lo * std::pow(hi / lo, static_cast<double>(j) / bins);
        const double b1 = lo * std::pow(hi / lo, static_cast<double>(j + 1) / bins);
        const double w = power_integral(exponent, b0, b1) / Z;
        const double c = power_integral(exponent - 1.0, b0, b1) / Z;
        r.w.push_back(w);
        r.c.push_back(c);
        r.a.push_back(ka * w);
        r.b.push_back(w / c);
    }
    return r;
}

}  // namespace frac
