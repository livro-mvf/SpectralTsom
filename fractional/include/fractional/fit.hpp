// Phase F: quantities of Eq. (12), models, Talbot grid, fit of the maximum relative error and
// certificate of the optimum.
//
// (12) mobile fraction m^(s) = 1/(s H(s)); mean squared displacement X^(s) = 2 D m^(s)/s
//      fractional: H = 1 + ka s^(gamma-1)/(s^gamma + kb); N rates: H = 1 + sum_i a_i/(s + b_i); Fick: H = 1;
//      truncated: N-rate H with the rates of a truncated power law (rates.hpp).
#pragma once

#include "fractional/rates.hpp"

#include <nlopt.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <limits>
#include <numbers>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace frac::fit {

using cplx = std::complex<double>;
using Vec = std::vector<double>;

// Talbot nodes (the contour of talbot_inverse in laplace.hpp) for a set of instants:
//   f(t_k) = (2/M) sum_j Im(w_kj F(s_kj)),  w = e^(s t) ds/dtheta.
class TalbotGrid {
public:
    TalbotGrid(Vec times, int M) : t_(std::move(times)), M_(M) {
        constexpr double a = -0.6122, b = 0.5017, c = 0.6407, d = 0.2645;
        for (const double t : t_) {
            const double scale = static_cast<double>(M) / t;
            for (int k = M / 2; k < M; ++k) {
                const double theta = -std::numbers::pi + (2.0 * k + 1.0) * std::numbers::pi / M;
                const double ct = std::cos(c * theta) / std::sin(c * theta);
                const cplx s = scale * cplx(a + b * theta * ct, d * theta);
                const cplx ds = scale * cplx(b * ct - b * c * theta / std::pow(std::sin(c * theta), 2), d);
                s_.push_back(s);
                w_.push_back(std::exp(s * t) * ds);
            }
        }
    }
    [[nodiscard]] const Vec& times() const { return t_; }
    [[nodiscard]] const std::vector<cplx>& nodes() const { return s_; }
    // F holds the transform at nodes(), in order.
    [[nodiscard]] Vec invert(const std::vector<cplx>& F) const {
        const std::size_t per = static_cast<std::size_t>(M_ / 2);
        Vec f(t_.size(), 0.0);
        for (std::size_t k = 0; k < t_.size(); ++k) {
            double sum = 0.0;
            for (std::size_t j = 0; j < per; ++j) sum += (w_[k * per + j] * F[k * per + j]).imag();
            f[k] = 2.0 * sum / M_;
        }
        return f;
    }

private:
    Vec t_;
    int M_;
    std::vector<cplx> s_, w_;
};

enum class Kind { fick, rates, fractional, truncated };
enum class Quantity { mobile, msd };

// Parameters (natural logarithms of positive constants):
//   rates:      ln a_1, ln b_1, ..., ln a_N, ln b_N
//   fractional: ln ka, ln kb, gamma
//   truncated:  ln ka, nu, ln b_min, ln b_max
// followed by ln D when the quantity is the mean squared displacement.
struct Model {
    Kind kind = Kind::fick;
    int rates = 0;
    Quantity quantity = Quantity::mobile;
    int bins = 256;

    [[nodiscard]] std::string name() const {
        switch (kind) {
            case Kind::fick: return "Fick";
            case Kind::rates: return "N=" + std::to_string(rates);
            case Kind::fractional: return "fractional";
            case Kind::truncated: return "truncated";
        }
        return "";
    }
    [[nodiscard]] std::size_t core_size() const {
        switch (kind) {
            case Kind::fick: return 0;
            case Kind::rates: return static_cast<std::size_t>(2 * rates);
            case Kind::fractional: return 3;
            case Kind::truncated: return 4;
        }
        return 0;
    }
    [[nodiscard]] std::size_t size() const { return core_size() + (quantity == Quantity::msd ? 1 : 0); }
    // Names of the constants as reported (natural values, not logarithms, except gamma and nu).
    [[nodiscard]] std::vector<std::string> names() const {
        std::vector<std::string> n;
        if (kind == Kind::rates) {
            for (int i = 1; i <= rates; ++i) {
                n.push_back("a" + std::to_string(i));
                n.push_back("b" + std::to_string(i));
            }
        } else if (kind == Kind::fractional) {
            n = {"ka", "kb", "gamma"};
        } else if (kind == Kind::truncated) {
            n = {"ka", "nu", "bmin", "bmax"};
        }
        if (quantity == Quantity::msd) n.push_back("D");
        return n;
    }
    // Natural value of parameter i.
    [[nodiscard]] double natural(const Vec& p, std::size_t i) const {
        const bool linear = (kind == Kind::fractional && i == 2) || (kind == Kind::truncated && i == 1);
        return linear ? p[i] : std::exp(p[i]);
    }
};

struct BoundSet {
    double rateLo, rateHi, dLo, dHi, fracLo, fracHi, gammaLo, gammaHi;
    double truncKaLo, truncKaHi, nuLo, nuHi, bminLo, bminHi, bmaxLo, bmaxHi;
};

inline void bounds(const Model& m, const BoundSet& B, Vec& lo, Vec& hi) {
    lo.clear();
    hi.clear();
    const auto add = [&](double l, double h) {
        lo.push_back(l);
        hi.push_back(h);
    };
    if (m.kind == Kind::rates) {
        for (int i = 0; i < 2 * m.rates; ++i) add(B.rateLo, B.rateHi);
    } else if (m.kind == Kind::fractional) {
        add(B.fracLo, B.fracHi);
        add(B.fracLo, B.fracHi);
        add(B.gammaLo, B.gammaHi);
    } else if (m.kind == Kind::truncated) {
        add(B.truncKaLo, B.truncKaHi);
        add(B.nuLo, B.nuHi);
        add(B.bminLo, B.bminHi);
        add(B.bmaxLo, B.bmaxHi);
    }
    if (m.quantity == Quantity::msd) add(B.dLo, B.dHi);
}

// Eq. (12): transform of m or X at the nodes s.
inline std::vector<cplx> transform(const Model& m, const Vec& p, const std::vector<cplx>& s) {
    std::vector<cplx> F(s.size());
    Rates trunc;
    if (m.kind == Kind::truncated) {
        trunc = bin_rates(p[1] - 1.0, std::exp(p[2]), std::exp(p[3]), m.bins, std::exp(p[0]));
    }
    const double D = m.quantity == Quantity::msd ? std::exp(p.back()) : 0.0;
    for (std::size_t k = 0; k < s.size(); ++k) {
        cplx H = 1.0;
        if (m.kind == Kind::rates) {
            for (int i = 0; i < m.rates; ++i) H += std::exp(p[2 * i]) / (s[k] + std::exp(p[2 * i + 1]));
        } else if (m.kind == Kind::fractional) {
            const cplx sg = std::pow(s[k], p[2]);
            H += std::exp(p[0]) * (sg / s[k]) / (sg + std::exp(p[1]));
        } else if (m.kind == Kind::truncated) {
            for (std::size_t j = 0; j < trunc.a.size(); ++j) H += trunc.a[j] / (s[k] + trunc.b[j]);
        }
        F[k] = m.quantity == Quantity::msd ? 2.0 * D / (s[k] * s[k] * H) : 1.0 / (s[k] * H);
    }
    return F;
}

inline Vec values(const Model& m, const Vec& p, const TalbotGrid& g) { return g.invert(transform(m, p, g.nodes())); }

// ------------------------------------------------------------------------------------ optimisation

struct Problem {
    std::function<Vec(const Vec&)> residual;  // r_k(p) = model_k/generator_k - 1
    Vec lo, hi;
    std::vector<std::pair<std::size_t, std::size_t>> ordered;  // p[first] < p[second]
    double gap = 1e-6;                                        // minimum p[second] - p[first]
};

struct Settings {
    int startsBatch = 20, maxStarts = 100, lmIterations = 200, lawsonIterations = 40, lawsonLmIterations = 50;
    int slsqpRepeats = 4, slsqpMaxEval = 200;
    double lawsonFloor = 1e-3, certifyAbove = 1e-4, extremeFraction = 0.98, fdStep = 1e-6;
    // SLSQP: tolerance of the constraints (in units of the rescaled e), xtol_rel, ftol_rel, upper
    // bound of e, central-difference step of the constraint gradients.
    double slsqpConstraintTol = 1e-9, slsqpXtolRel = 1e-9, slsqpFtolRel = 1e-9, slsqpEMax = 10.0,
           slsqpFdStep = 1e-5;
};

inline double max_abs(const Vec& r) {
    double m = 0.0;
    for (const double x : r) m = std::max(m, std::fabs(x));
    return m;
}

inline Vec project(const Problem& P, Vec p) {
    for (std::size_t i = 0; i < p.size(); ++i) p[i] = std::clamp(p[i], P.lo[i], P.hi[i]);
    for (const auto& [i, j] : P.ordered) {
        if (p[j] - p[i] < P.gap) {
            const double mid = 0.5 * (p[i] + p[j]);
            p[i] = std::clamp(mid - 0.5 * P.gap, P.lo[i], P.hi[i]);
            p[j] = std::clamp(p[i] + P.gap, P.lo[j], P.hi[j]);
            p[i] = std::min(p[i], p[j] - P.gap);
        }
    }
    return p;
}

// Central differences, J[k][i] = d r_k / d p_i.
inline std::vector<Vec> jacobian(const Problem& P, const Vec& p, double step) {
    std::vector<Vec> J;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const double h = step * std::max(1.0, std::fabs(p[i]));
        Vec a = p, b = p;
        a[i] += h;
        b[i] -= h;
        const Vec ra = P.residual(a), rb = P.residual(b);
        if (J.empty()) J.assign(ra.size(), Vec(p.size()));
        for (std::size_t k = 0; k < ra.size(); ++k) J[k][i] = (ra[k] - rb[k]) / (2.0 * h);
    }
    return J;
}

// Gaussian elimination with partial pivoting; A is n x n (row-major vectors). Returns false if singular.
inline bool solve_linear(std::vector<Vec> A, Vec b, Vec& x) {
    const std::size_t n = b.size();
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t piv = c;
        for (std::size_t r = c + 1; r < n; ++r)
            if (std::fabs(A[r][c]) > std::fabs(A[piv][c])) piv = r;
        if (!(std::fabs(A[piv][c]) > 0.0)) return false;
        std::swap(A[c], A[piv]);
        std::swap(b[c], b[piv]);
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = A[r][c] / A[c][c];
            for (std::size_t k = c; k < n; ++k) A[r][k] -= f * A[c][k];
            b[r] -= f * b[c];
        }
    }
    x.assign(n, 0.0);
    for (std::size_t r = n; r-- > 0;) {
        double s = b[r];
        for (std::size_t k = r + 1; k < n; ++k) s -= A[r][k] * x[k];
        x[r] = s / A[r][r];
    }
    return true;
}

// Weighted least squares sum_k w_k r_k^2 by Levenberg-Marquardt, iterates projected on the bounds.
// Stops when the relative decrease of the cost in an accepted step is below minGain (or the step is
// below 1e-15), or after maxIter iterations.
inline Vec levenberg_marquardt(const Problem& P, Vec p, const Vec& w, int maxIter, double step,
                               double minGain = 1e-15) {
    p = project(P, p);
    const std::size_t n = p.size();
    Vec r = P.residual(p);
    const auto cost = [&w](const Vec& res) {
        double c = 0.0;
        for (std::size_t k = 0; k < res.size(); ++k) c += w[k] * res[k] * res[k];
        return c;
    };
    double c = cost(r);
    double mu = -1.0;
    for (int it = 0; it < maxIter && std::isfinite(c); ++it) {
        const std::vector<Vec> J = jacobian(P, p, step);
        std::vector<Vec> A(n, Vec(n, 0.0));
        Vec g(n, 0.0);
        for (std::size_t k = 0; k < r.size(); ++k) {
            for (std::size_t i = 0; i < n; ++i) {
                g[i] += w[k] * J[k][i] * r[k];
                for (std::size_t j = 0; j < n; ++j) A[i][j] += w[k] * J[k][i] * J[k][j];
            }
        }
        if (mu < 0.0) {
            double dmax = 0.0;
            for (std::size_t i = 0; i < n; ++i) dmax = std::max(dmax, A[i][i]);
            mu = 1e-3 * std::max(dmax, 1e-300);
        }
        bool accepted = false;
        while (!accepted && mu < 1e300) {
            std::vector<Vec> Am = A;
            for (std::size_t i = 0; i < n; ++i) Am[i][i] += mu * std::max(A[i][i], 1e-300) + 1e-300;
            Vec dx;
            Vec minusG(n);
            for (std::size_t i = 0; i < n; ++i) minusG[i] = -g[i];
            if (!solve_linear(Am, minusG, dx)) {
                mu *= 4.0;
                continue;
            }
            Vec pn(n);
            for (std::size_t i = 0; i < n; ++i) pn[i] = p[i] + dx[i];
            pn = project(P, pn);
            const Vec rn = P.residual(pn);
            const double cn = cost(rn);
            if (std::isfinite(cn) && cn < c) {
                double move = 0.0;
                for (std::size_t i = 0; i < n; ++i) move = std::max(move, std::fabs(pn[i] - p[i]));
                const double gain = (c - cn) / c;
                p = pn;
                r = rn;
                c = cn;
                mu = std::max(mu / 3.0, 1e-300);
                accepted = true;
                if (gain < minGain || move < 1e-15) return p;
            } else {
                mu *= 4.0;
            }
        }
        if (!accepted) break;
    }
    return p;
}

struct SlsqpData {
    const Problem* P;
    double E0;
    double step;
    // Every point SLSQP evaluates is judged by E = max |r_k| recomputed there; the best one inside
    // the bounds is kept. The point NLopt returns is not enough: after FTOL_REACHED or XTOL_REACHED it
    // may be the starting point although a feasible point with smaller E was evaluated.
    Vec bestP;
    double bestE;
};

inline void slsqp_constraints(unsigned m, double* result, unsigned n1, const double* x, double* grad, void* data) {
    auto* d = static_cast<SlsqpData*>(data);
    const std::size_t n = n1 - 1;
    const Vec p(x, x + n);
    const double e = x[n];
    const Vec r = d->P->residual(p);
    const std::size_t K = r.size();
    const double E = max_abs(r);
    if (E < d->bestE && p == project(*d->P, p)) {
        d->bestE = E;
        d->bestP = p;
    }
    for (std::size_t k = 0; k < K; ++k) {
        result[2 * k] = r[k] / d->E0 - e;
        result[2 * k + 1] = -r[k] / d->E0 - e;
    }
    for (std::size_t q = 0; q < d->P->ordered.size(); ++q) {
        const auto [i, j] = d->P->ordered[q];
        result[2 * K + q] = p[i] - p[j] + d->P->gap;
    }
    if (grad != nullptr) {
        const std::vector<Vec> J = jacobian(*d->P, p, d->step);
        for (std::size_t k = 0; k < K; ++k) {
            for (std::size_t i = 0; i < n; ++i) {
                grad[(2 * k) * n1 + i] = J[k][i] / d->E0;
                grad[(2 * k + 1) * n1 + i] = -J[k][i] / d->E0;
            }
            grad[(2 * k) * n1 + n] = -1.0;
            grad[(2 * k + 1) * n1 + n] = -1.0;
        }
        for (std::size_t q = 0; q < d->P->ordered.size(); ++q) {
            const auto [i, j] = d->P->ordered[q];
            for (std::size_t c = 0; c < n1; ++c) grad[(2 * K + q) * n1 + c] = 0.0;
            grad[(2 * K + q) * n1 + i] = 1.0;
            grad[(2 * K + q) * n1 + j] = -1.0;
        }
    }
    (void)m;
}

// SLSQP (NLopt): minimise e subject to r_k(p)/E0 - e <= 0 and -r_k(p)/E0 - e <= 0, E0 the current
// maximum error, e starting at 1 in [0, slsqpEMax]; repeated while it improves, at most `repeats`
// times. The new point (the best evaluated one, or the one NLopt returns) is accepted only if
// E = max |r_k| recomputed there is smaller than E0; the value of e returned is not used.
inline Vec slsqp_minimax(const Problem& P, Vec p, const Settings& S) {
    p = project(P, p);
    double E = max_abs(P.residual(p));
    const std::size_t n = p.size();
    for (int rep = 0; rep < S.slsqpRepeats && E > 0.0; ++rep) {
        SlsqpData data{&P, E, S.slsqpFdStep, p, E};
        nlopt::opt opt(nlopt::LD_SLSQP, static_cast<unsigned>(n + 1));
        Vec lo = P.lo, hi = P.hi;
        lo.push_back(0.0);
        hi.push_back(S.slsqpEMax);
        opt.set_lower_bounds(lo);
        opt.set_upper_bounds(hi);
        opt.set_min_objective(
            [](const Vec& x, Vec& grad, void*) {
                if (!grad.empty()) {
                    std::fill(grad.begin(), grad.end(), 0.0);
                    grad.back() = 1.0;
                }
                return x.back();
            },
            nullptr);
        const std::size_t m = 2 * P.residual(p).size() + P.ordered.size();
        opt.add_inequality_mconstraint(slsqp_constraints, &data, Vec(m, S.slsqpConstraintTol));
        opt.set_xtol_rel(S.slsqpXtolRel);
        opt.set_ftol_rel(S.slsqpFtolRel);
        opt.set_maxeval(S.slsqpMaxEval);
        Vec x = p;
        x.push_back(1.0);
        double f = 0.0;
        try {
            opt.optimize(x, f);
        } catch (const std::exception&) {
            // roundoff_limited and similar: x holds NLopt's best point, judged below like any other
        }
        Vec pn = project(P, Vec(x.begin(), x.begin() + static_cast<std::ptrdiff_t>(n)));
        double En = max_abs(P.residual(pn));
        if (data.bestE < En) {
            pn = data.bestP;
            En = data.bestE;
        }
        if (!(En < E)) break;
        p = pn;
        E = En;
    }
    return p;
}

// Uniform number in [0, 1) from the 53 high bits of a 64-bit draw.
inline double unit_draw(std::mt19937_64& rng) { return static_cast<double>(rng() >> 11) * 0x1.0p-53; }

// Longest sequence of points with |r_k| > fraction E whose signs alternate (in the order of t).
inline int alternations(const Vec& r, double E, double fraction) {
    int count = 0, lastSign = 0;
    for (const double x : r) {
        if (std::fabs(x) <= fraction * E) continue;
        const int sign = x > 0.0 ? 1 : -1;
        if (sign != lastSign) {
            ++count;
            lastSign = sign;
        }
    }
    return count;
}

// Parameters away from their bounds (and from active ordering constraints).
inline int free_parameters(const Problem& P, const Vec& p) {
    int free = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const double tol = 1e-6 * (P.hi[i] - P.lo[i]);
        if (p[i] - P.lo[i] > tol && P.hi[i] - p[i] > tol) ++free;
    }
    for (const auto& [i, j] : P.ordered) {
        if (p[j] - p[i] <= 2.0 * P.gap) --free;
    }
    return std::max(free, 0);
}

struct FitResult {
    Vec p;
    double E = std::numeric_limits<double>::infinity();
    double stageE[3] = {0.0, 0.0, 0.0};  // best start: E after LM, after Lawson, after SLSQP
    int alternations = 0, required = 1, startsUsed = 0, startsNearBest = 0;
    bool certified = false;
};

struct StartResult {
    Vec p;
    double stageE[3];  // E after each stage; stageE[2] is the final E of the start
};

// One start: LM, then Lawson reweighting (best E kept), then SLSQP on the minimax form.
inline StartResult one_start(const Problem& P, Vec p, const Settings& S) {
    const std::size_t K = P.residual(project(P, p)).size();
    Vec w(K, 1.0 / static_cast<double>(K));
    p = levenberg_marquardt(P, p, w, S.lmIterations, S.fdStep);
    Vec best = p;
    double Ebest = max_abs(P.residual(p));
    const double E1 = Ebest;
    for (int it = 0; it < S.lawsonIterations; ++it) {
        p = levenberg_marquardt(P, p, w, S.lawsonLmIterations, S.fdStep);
        const Vec r = P.residual(p);
        const double E = max_abs(r);
        if (E < Ebest) {
            Ebest = E;
            best = p;
        }
        double sum = 0.0;
        for (std::size_t k = 0; k < K; ++k) {
            w[k] *= std::fabs(r[k]) / E + S.lawsonFloor;
            sum += w[k];
        }
        for (double& x : w) x /= sum;
    }
    const Vec q = slsqp_minimax(P, best, S);
    const double Eq = max_abs(P.residual(q));
    if (Eq < Ebest) return {q, {E1, Ebest, Eq}};
    return {best, {E1, Ebest, Ebest}};
}

inline void certify(const Problem& P, FitResult& R, const Settings& S) {
    const Vec r = P.residual(R.p);
    R.alternations = alternations(r, R.E, S.extremeFraction);
    R.required = free_parameters(P, R.p) + 1;
    R.certified = R.alternations >= R.required;
}

// Starts drawn uniformly in the bounds, in batches; more batches while E > certifyAbove and the
// certificate fails, up to maxStarts.
inline FitResult fit(const Problem& P, std::uint64_t seed, const Settings& S) {
    FitResult R;
    const std::size_t n = P.lo.size();
    if (n == 0) {
        R.E = max_abs(P.residual({}));
        R.stageE[0] = R.stageE[1] = R.stageE[2] = R.E;
        R.startsUsed = 1;
        R.startsNearBest = 1;
        certify(P, R, S);
        return R;
    }
    std::mt19937_64 rng(seed);
    Vec finals;
    while (R.startsUsed < S.maxStarts) {
        for (int k = 0; k < S.startsBatch && R.startsUsed < S.maxStarts; ++k) {
            Vec p0(n);
            for (std::size_t i = 0; i < n; ++i) p0[i] = P.lo[i] + (P.hi[i] - P.lo[i]) * unit_draw(rng);
            const StartResult s = one_start(P, p0, S);
            const double E = s.stageE[2];
            finals.push_back(E);
            ++R.startsUsed;
            if (E < R.E) {
                R.E = E;
                R.p = s.p;
                for (int j = 0; j < 3; ++j) R.stageE[j] = s.stageE[j];
            }
        }
        certify(P, R, S);
        if (R.E <= S.certifyAbove || R.certified) break;
    }
    R.startsNearBest = 0;
    for (const double E : finals)
        if (E <= 1.01 * R.E) ++R.startsNearBest;
    return R;
}

}  // namespace frac::fit
