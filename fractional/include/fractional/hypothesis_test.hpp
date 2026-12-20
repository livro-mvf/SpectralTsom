// Test of a null hypothesis H0 against the generator H1 with particle data (Phases G and H).
// The only noise is the finite number of particles (particles.hpp). Quantities: X = mean of x^2,
// m = fraction of mobile particles, and both together (Xm). Means of the models from Eq. (12) (fit.hpp).
//   Sg from a bank of the generator; theta0 = argmin (mu_H0 - mu_g)' Sg^-1 (mu_H0 - mu_g);
//   bank of H0 at theta0 -> S0, the weight of every later fit;
//   Q(model) = min n (mu - y)' S0^-1 (mu - y), T = Q(H0) - Q(H1); critical value = 95% quantile of T on
//   sets drawn from the H0 bank; power on sets from the generator bank; false rejections on other sets
//   from the H0 bank. Each set: y = set mean - bank mean + exact mean (12) of the bank's model.
//   (14) d2 = min over H0 of (mu_H0 - mu_g)' S0^-1 (mu_H0 - mu_g); predicted power = Phi(sqrt(n d2) - 1.645)
#pragma once

#include "fractional/fit.hpp"
#include "fractional/particles.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <functional>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

namespace frac::ht {

using frac::fit::Kind;
using frac::fit::Model;
using frac::fit::Quantity;
using frac::fit::Vec;
using frac::particles::Process;
using frac::particles::Random;

enum class Obs { X, m, Xm };

inline std::string obs_name(Obs o) { return o == Obs::X ? "X" : (o == Obs::m ? "m" : "X+m"); }

inline std::string fmt(double x, int digits = 17) {
    std::ostringstream s;
    s << std::setprecision(digits) << x;
    return s.str();
}

// FNV-1a of a label: stable stream number for derive_seed.
inline std::uint64_t label_hash(const std::string& s) {
    std::uint64_t h = 1469598103934665603ULL;
    for (const unsigned char c : s) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    return h;
}

inline unsigned g_threads = 1;

// f(i) for i in [0, count), on g_threads threads; each i must be independent of the others.
inline void parallel_for(std::size_t count, const std::function<void(std::size_t)>& f) {
    std::atomic<std::size_t> next{0};
    const auto worker = [&]() {
        for (std::size_t i = next++; i < count; i = next++) f(i);
    };
    std::vector<std::thread> pool;
    for (unsigned k = 1; k < g_threads; ++k) pool.emplace_back(worker);
    worker();
    for (auto& t : pool) t.join();
}

// Model of a hypothesis. Parameters: those of fit.hpp for the mobile fraction (core), followed by
// ln D for X and X+m (m does not depend on D).
struct Hyp {
    Kind kind = Kind::rates;
    int rates = 1;
    [[nodiscard]] std::string name() const { return kind == Kind::fractional ? "fractional" : "N=" + std::to_string(rates); }
    [[nodiscard]] Model model(Quantity q) const { return {kind, rates, q, 0}; }
    [[nodiscard]] std::size_t size(Obs o) const { return model(o == Obs::m ? Quantity::mobile : Quantity::msd).size(); }
};

inline Hyp parse_hyp(const std::string& s) {
    if (s == "fractional") return {Kind::fractional, 0};
    if (s.rfind("rates", 0) == 0) return {Kind::rates, std::stoi(s.substr(5))};
    throw std::invalid_argument("unknown hypothesis " + s);
}

// Means of Eq. (12) at the grid instants: X, m, or X followed by m.
inline Vec means(const Hyp& h, Obs o, const Vec& p, const frac::fit::TalbotGrid& grid) {
    if (o == Obs::m) return frac::fit::values(h.model(Quantity::mobile), p, grid);
    Vec X = frac::fit::values(h.model(Quantity::msd), p, grid);
    if (o == Obs::X) return X;
    const Vec core(p.begin(), p.end() - 1);
    const Vec m = frac::fit::values(h.model(Quantity::mobile), core, grid);
    X.insert(X.end(), m.begin(), m.end());
    return X;
}

// Particle process of a hypothesis with parameters p (layout of means()); D = 1 when o = m.
inline Process process_of(const Hyp& h, Obs o, const Vec& p) {
    const double D = o == Obs::m ? 1.0 : std::exp(p.back());
    if (h.kind == Kind::fractional) return Process::mittag_leffler(std::exp(p[0]), std::exp(p[1]), p[2], D);
    std::vector<double> a, b;
    for (int i = 0; i < h.rates; ++i) {
        a.push_back(std::exp(p[2 * i]));
        b.push_back(std::exp(p[2 * i + 1]));
    }
    return Process::rates(a, b, D);
}

inline std::string params_text(const Hyp& h, Obs o, const Vec& p) {
    const Model m = h.model(o == Obs::m ? Quantity::mobile : Quantity::msd);
    const auto names = m.names();
    std::ostringstream s;
    s << std::setprecision(17);
    for (std::size_t i = 0; i < names.size(); ++i) s << (i ? ";" : "") << names[i] << '=' << m.natural(p, i);
    return s.str();
}

// x^2 and state of every particle at the K instants.
struct Bank {
    std::size_t n = 0, K = 0;
    std::vector<double> x2;
    std::vector<unsigned char> mobile;
    std::uint64_t periods = 0;

    // Observation vector of particle i.
    void obs(std::size_t i, Obs o, double* out) const {
        std::size_t k = 0;
        if (o != Obs::m)
            for (std::size_t j = 0; j < K; ++j) out[k++] = x2[i * K + j];
        if (o != Obs::X)
            for (std::size_t j = 0; j < K; ++j) out[k++] = mobile[i * K + j];
    }
};

inline std::size_t obs_size(Obs o, std::size_t K) { return o == Obs::Xm ? 2 * K : K; }

inline Bank simulate(const Process& proc, const Vec& times, std::size_t n, std::size_t chunk, std::uint64_t seed,
              const std::string& label) {
    Bank b;
    b.n = n;
    b.K = times.size();
    b.x2.assign(n * b.K, 0.0);
    b.mobile.assign(n * b.K, 0);
    const std::size_t chunks = (n + chunk - 1) / chunk;
    std::vector<std::uint64_t> periods(chunks, 0);
    const std::uint64_t stream = label_hash(label);
    parallel_for(chunks, [&](std::size_t c) {
        Random r(frac::particles::derive_seed(seed, stream, c));
        for (std::size_t i = c * chunk; i < std::min(n, (c + 1) * chunk); ++i)
            periods[c] += proc.simulate(times, r, &b.x2[i * b.K], &b.mobile[i * b.K]);
    });
    for (const auto p : periods) b.periods += p;
    return b;
}

// Mean and covariance (divisor n - 1) of the observation vectors of a bank.
inline void moments(const Bank& b, Obs o, Vec& mean, std::vector<Vec>& cov) {
    const std::size_t d = obs_size(o, b.K);
    mean.assign(d, 0.0);
    Vec v(d);
    for (std::size_t i = 0; i < b.n; ++i) {
        b.obs(i, o, v.data());
        for (std::size_t k = 0; k < d; ++k) mean[k] += v[k];
    }
    for (double& x : mean) x /= static_cast<double>(b.n);
    cov.assign(d, Vec(d, 0.0));
    for (std::size_t i = 0; i < b.n; ++i) {
        b.obs(i, o, v.data());
        for (std::size_t k = 0; k < d; ++k) v[k] -= mean[k];
        for (std::size_t k = 0; k < d; ++k)
            for (std::size_t l = 0; l <= k; ++l) cov[k][l] += v[k] * v[l];
    }
    for (std::size_t k = 0; k < d; ++k)
        for (std::size_t l = 0; l <= k; ++l) {
            cov[k][l] /= static_cast<double>(b.n - 1);
            cov[l][k] = cov[k][l];
        }
}

// Cholesky factor (lower) of a symmetric positive definite matrix.
inline std::vector<Vec> cholesky(const std::vector<Vec>& S) {
    const std::size_t d = S.size();
    std::vector<Vec> L(d, Vec(d, 0.0));
    for (std::size_t j = 0; j < d; ++j) {
        double s = S[j][j];
        for (std::size_t k = 0; k < j; ++k) s -= L[j][k] * L[j][k];
        if (!(s > 0.0)) throw std::runtime_error("covariance not positive definite");
        L[j][j] = std::sqrt(s);
        for (std::size_t i = j + 1; i < d; ++i) {
            double t = S[i][j];
            for (std::size_t k = 0; k < j; ++k) t -= L[i][k] * L[j][k];
            L[i][j] = t / L[j][j];
        }
    }
    return L;
}

// L^-1 v.
inline Vec forward(const std::vector<Vec>& L, const Vec& v) {
    Vec z(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        double s = v[i];
        for (std::size_t k = 0; k < i; ++k) s -= L[i][k] * z[k];
        z[i] = s / L[i][i];
    }
    return z;
}

struct FitSettings {
    int iterations = 100;
    double step = 1e-6, minGain = 1e-10;
};

// min over p of scale (mu(p) - y)' S^-1 (mu(p) - y), S = L L', by LM from each start; returns {p, Q}.
inline std::pair<Vec, double> fit_quadratic(const Hyp& h, Obs o, const frac::fit::TalbotGrid& grid, const Vec& y,
                                     const std::vector<Vec>& L, double scale, const std::vector<Vec>& starts,
                                     const frac::fit::BoundSet& bounds, const FitSettings& S) {
    frac::fit::Problem P;
    frac::fit::bounds(h.model(o == Obs::m ? Quantity::mobile : Quantity::msd), bounds, P.lo, P.hi);
    const double root = std::sqrt(scale);
    P.residual = [&](const Vec& p) {
        Vec r = means(h, o, p, grid);
        for (std::size_t k = 0; k < r.size(); ++k) r[k] -= y[k];
        r = forward(L, r);
        for (double& x : r) x *= root;
        return r;
    };
    const Vec w(y.size(), 1.0);
    Vec best;
    double Qbest = std::numeric_limits<double>::infinity();
    for (const Vec& p0 : starts) {
        const Vec p = frac::fit::levenberg_marquardt(P, p0, w, S.iterations, S.step, S.minGain);
        double Q = 0.0;
        for (const double r : P.residual(p)) Q += r * r;
        if (Q < Qbest) {
            Qbest = Q;
            best = p;
        }
    }
    return {best, Qbest};
}

inline std::vector<Vec> random_starts(const Hyp& h, Obs o, const frac::fit::BoundSet& bounds, int count, Random& r) {
    Vec lo, hi;
    frac::fit::bounds(h.model(o == Obs::m ? Quantity::mobile : Quantity::msd), bounds, lo, hi);
    std::vector<Vec> s;
    for (int k = 0; k < count; ++k) {
        Vec p(lo.size());
        for (std::size_t i = 0; i < p.size(); ++i) p[i] = lo[i] + (hi[i] - lo[i]) * r.open_unit();
        s.push_back(p);
    }
    return s;
}

// Means of a set of n particles drawn with replacement from a bank.
inline Vec resample_means(const Bank& b, Obs o, std::size_t n, Random& r) {
    const std::size_t d = obs_size(o, b.K);
    Vec y(d, 0.0), v(d);
    for (std::size_t k = 0; k < n; ++k) {
        const auto i = static_cast<std::size_t>(r.open_unit() * static_cast<double>(b.n));
        b.obs(std::min(i, b.n - 1), o, v.data());
        for (std::size_t j = 0; j < d; ++j) y[j] += v[j];
    }
    for (double& x : y) x /= static_cast<double>(n);
    return y;
}

inline double normal_cdf(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }

struct Generator {
    std::string id;
    Hyp hyp;
    Vec core;  // parameters of the mobile fraction (fit.hpp layout)
    double D = 1.0;
    std::vector<Hyp> H0;
    [[nodiscard]] Vec params(Obs o) const {
        Vec p = core;
        if (o != Obs::m) p.push_back(std::log(D));
        return p;
    }
};

inline Generator parse_generator(const std::string& id, const YAML::Node& n) {
    Generator g;
    g.id = id;
    g.D = n["D"].as<double>();
    if (n["kind"].as<std::string>() == "fractional") {
        g.hyp = {Kind::fractional, 0};
        g.core = {std::log(n["ka"].as<double>()), std::log(n["kb"].as<double>()), n["gamma"].as<double>()};
    } else {
        const Vec a = n["a"].as<Vec>(), b = n["b"].as<Vec>();
        g.hyp = {Kind::rates, static_cast<int>(a.size())};
        for (std::size_t i = 0; i < a.size(); ++i) {
            g.core.push_back(std::log(a[i]));
            g.core.push_back(std::log(b[i]));
        }
    }
    if (n["H0"])
        for (const auto& s : n["H0"].as<std::vector<std::string>>()) g.H0.push_back(parse_hyp(s));
    return g;
}

inline std::string generator_label(const Generator& g) {
    return g.id + ": " + g.hyp.name() + " " + params_text(g.hyp, Obs::X, g.params(Obs::X));
}

struct TestSettings {
    frac::fit::BoundSet bounds{};
    FitSettings fit;
    int randomStarts = 12;
    std::size_t bankSize = 200000, chunk = 1000, nCal = 1000, nPow = 500, nFalse = 500, bootstrap = 200;
    double level = 0.95;
    // Economy (Phase H; off by default): no simulation when indistinguishableN dg2 < indistinguishableBelow,
    // dg2 the minimum of step 2 (weight Sg); no simulation of the larger n once the power reaches saturation.
    double indistinguishableN = 0.0, indistinguishableBelow = 0.0, saturation = 2.0;
};

enum class Status { simulated, saturated, indistinguishable };

inline std::string status_name(Status s) {
    return s == Status::simulated ? "simulado" : (s == Status::saturated ? "saturado" : "indistinguivel");
}

struct PointResult {
    Status status = Status::simulated;
    double power = 0.0, powerSd = 0.0, falseRate = 0.0, critical = 0.0;
};

struct Analysis {
    Vec theta0;
    double dg2 = 0.0;  // minimum of step 2 (weight Sg)
    bool indistinguishable = false;
    double d2 = 0.0;
    std::uint64_t periods = 0;
    std::vector<std::vector<PointResult>> result;  // [correction mode][n]
};

// Order statistic used as the critical value: the ceil(level count)-th smallest T.
inline double critical_value(Vec cal, double level) {
    std::sort(cal.begin(), cal.end());
    return cal[static_cast<std::size_t>(std::ceil(level * static_cast<double>(cal.size()))) - 1];
}

// fit_quadratic with the starts spread over g_threads threads, one LM per start; the same result as
// fit_quadratic (the first start with the smallest Q wins).
inline std::pair<Vec, double> fit_quadratic_parallel(const Hyp& h, Obs o, const frac::fit::TalbotGrid& grid, const Vec& y,
                                                     const std::vector<Vec>& L, double scale, const std::vector<Vec>& starts,
                                                     const frac::fit::BoundSet& bounds, const FitSettings& S) {
    std::vector<std::pair<Vec, double>> r(starts.size());
    parallel_for(starts.size(), [&](std::size_t k) { r[k] = fit_quadratic(h, o, grid, y, L, scale, {starts[k]}, bounds, S); });
    std::size_t best = 0;
    for (std::size_t k = 1; k < r.size(); ++k)
        if (r[k].second < r[best].second) best = k;
    return r[best];
}

// Test of one generator, H0, L and quantity (steps 2-7 and Eq. (14)); genBank already drawn.
// corrections[i] = true: each set uses y = set mean - bank mean + exact mean (12) of the model that
// generated the bank; false: y = set mean (the uncorrected procedure, kept for the planted error of G1).
// step2Starts (Phase H, refined step 2): when given, step 2 starts from these instead of the T.randomStarts
// random starts, and d2 starts from theta0, these and its T.randomStarts random starts. The random stream
// is drawn as without them, so the starts of H1 do not change.
inline Analysis analyse(const Generator& g, const Hyp& h0, Obs o, const Bank& genBank, const Vec& times,
                 const frac::fit::TalbotGrid& grid, std::uint64_t seed, const std::string& tag,
                 const std::vector<bool>& corrections, const std::vector<std::size_t>& ns, const TestSettings& T,
                 const std::vector<Vec>* step2Starts = nullptr) {
    Analysis A;
    Random r(frac::particles::derive_seed(seed, label_hash("starts " + tag), 0));
    const Vec mug = means(g.hyp, o, g.params(o), grid);
    // 1. Sg; 2. theta0
    Vec genMean, h0Mean;
    std::vector<Vec> Sg, S0;
    moments(genBank, o, genMean, Sg);
    const auto Lg = cholesky(Sg);
    const std::vector<Vec> random2 = random_starts(h0, o, T.bounds, T.randomStarts, r);
    std::tie(A.theta0, A.dg2) = step2Starts
                                    ? fit_quadratic_parallel(h0, o, grid, mug, Lg, 1.0, *step2Starts, T.bounds, T.fit)
                                    : fit_quadratic(h0, o, grid, mug, Lg, 1.0, random2, T.bounds, T.fit);
    if (T.indistinguishableBelow > 0.0 && T.indistinguishableN * A.dg2 < T.indistinguishableBelow) {
        A.indistinguishable = true;
        PointResult R;
        R.status = Status::indistinguishable;
        A.result.assign(corrections.size(), std::vector<PointResult>(ns.size(), R));
        return A;
    }
    // 3. bank of H0 at theta0, S0
    const Bank h0Bank = simulate(process_of(h0, o, A.theta0), times, T.bankSize, T.chunk, seed, "bank H0 " + tag);
    A.periods = h0Bank.periods;
    moments(h0Bank, o, h0Mean, S0);
    const auto L0 = cholesky(S0);
    // (14) d2 with the weight S0
    std::vector<Vec> starts{A.theta0};
    if (step2Starts) starts.insert(starts.end(), step2Starts->begin(), step2Starts->end());
    for (const auto& p : random_starts(h0, o, T.bounds, T.randomStarts, r)) starts.push_back(p);
    A.d2 = step2Starts ? fit_quadratic_parallel(h0, o, grid, mug, L0, 1.0, starts, T.bounds, T.fit).second
                       : fit_quadratic(h0, o, grid, mug, L0, 1.0, starts, T.bounds, T.fit).second;
    // starting point of H1: best fit to the exact means of H0 at theta0
    const Vec mu0 = means(h0, o, A.theta0, grid);
    std::vector<Vec> s1{g.params(o)};
    for (const auto& p : random_starts(g.hyp, o, T.bounds, T.randomStarts, r)) s1.push_back(p);
    const Vec theta1 = fit_quadratic(g.hyp, o, grid, mu0, L0, 1.0, s1, T.bounds, T.fit).first;
    const std::vector<Vec> startsH0{A.theta0}, startsH1{theta1, g.params(o)};
    // bank mean -> exact mean shift, per bank
    Vec shiftGen(mug.size()), shiftH0(mu0.size());
    for (std::size_t k = 0; k < mug.size(); ++k) {
        shiftGen[k] = mug[k] - genMean[k];
        shiftH0[k] = mu0[k] - h0Mean[k];
    }

    for (const bool correct : corrections) {
        std::vector<PointResult> row;
        bool saturated = false;
        for (const std::size_t n : ns) {
            if (saturated) {
                PointResult R;
                R.status = Status::saturated;
                R.power = 1.0;
                row.push_back(R);
                continue;
            }
            const std::string id = tag + " n=" + std::to_string(n);
            const std::size_t total = T.nCal + T.nPow + T.nFalse;
            Vec stat(total);
            const std::uint64_t stream = label_hash("sets " + id);  // the same sets with and without correction
            parallel_for(total, [&](std::size_t k) {
                Random rs(frac::particles::derive_seed(seed, stream, k));
                const bool fromGen = k >= T.nCal && k < T.nCal + T.nPow;
                Vec y = resample_means(fromGen ? genBank : h0Bank, o, n, rs);
                if (correct) {
                    const Vec& shift = fromGen ? shiftGen : shiftH0;
                    for (std::size_t j = 0; j < y.size(); ++j) y[j] += shift[j];
                }
                const double scale = static_cast<double>(n);
                const double Q0 = fit_quadratic(h0, o, grid, y, L0, scale, startsH0, T.bounds, T.fit).second;
                const double Q1 = fit_quadratic(g.hyp, o, grid, y, L0, scale, startsH1, T.bounds, T.fit).second;
                stat[k] = Q0 - Q1;
            });
            const Vec cal(stat.begin(), stat.begin() + static_cast<std::ptrdiff_t>(T.nCal));
            const Vec powT(stat.begin() + static_cast<std::ptrdiff_t>(T.nCal),
                          stat.begin() + static_cast<std::ptrdiff_t>(T.nCal + T.nPow));
            PointResult R;
            R.critical = critical_value(cal, T.level);
            std::size_t above = 0, falseAbove = 0;
            for (const double t : powT) above += t > R.critical;
            for (std::size_t k = T.nCal + T.nPow; k < total; ++k) falseAbove += stat[k] > R.critical;
            R.power = static_cast<double>(above) / static_cast<double>(T.nPow);
            R.falseRate = static_cast<double>(falseAbove) / static_cast<double>(T.nFalse);
            // uncertainty of the power, including that of the critical value: the calibration T and the
            // power T resampled with replacement, T.bootstrap times; standard deviation of the power
            Random rb(frac::particles::derive_seed(seed, label_hash("bootstrap " + id), correct ? 1 : 0));
            Vec powers;
            for (std::size_t b = 0; b < T.bootstrap; ++b) {
                Vec c(cal.size());
                for (double& x : c) x = cal[std::min(cal.size() - 1, static_cast<std::size_t>(rb.open_unit() * cal.size()))];
                const double crit = critical_value(c, T.level);
                std::size_t a = 0;
                for (std::size_t k = 0; k < powT.size(); ++k)
                    a += powT[std::min(powT.size() - 1, static_cast<std::size_t>(rb.open_unit() * powT.size()))] > crit;
                powers.push_back(static_cast<double>(a) / static_cast<double>(powT.size()));
            }
            double m = 0.0, v = 0.0;
            for (const double x : powers) m += x;
            m /= static_cast<double>(powers.size());
            for (const double x : powers) v += (x - m) * (x - m);
            R.powerSd = std::sqrt(v / static_cast<double>(powers.size() - 1));
            row.push_back(R);
            saturated = R.power >= T.saturation;
        }
        A.result.push_back(row);
    }
    return A;
}


}  // namespace frac::ht
