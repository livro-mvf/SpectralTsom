// Phase B: manufactured solution u = U(t) X(x), v = W(t) X(x), with sources from Eq. (8):
//   S1 = (U' + W') X - D U X''
//   S2 = (W' - ka U + kb D_t^(1-gamma) W) X
// Time study (fixed N, steps doubled) and space study (N doubled, steps = N^exponent).
//
//   frac_phase_b <config.yaml> <output_dir>
#include "fractional/derivative.hpp"
#include "fractional/record.hpp"
#include "fractional/solver.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

// T(t) = sum_k c_k t^(p_k).
struct TimeFunction {
    std::vector<double> coef, power;

    TimeFunction(const YAML::Node& node, double gamma) {
        for (const YAML::Node& term : node) {
            coef.push_back(term["coef"].as<double>());
            power.push_back(frac::affine(term["power"], gamma));
        }
    }
    [[nodiscard]] double value(double t) const {
        double s = 0.0;
        for (std::size_t k = 0; k < coef.size(); ++k) s += coef[k] * std::pow(t, power[k]);
        return s;
    }
    [[nodiscard]] double derivative(double t) const {
        double s = 0.0;
        for (std::size_t k = 0; k < coef.size(); ++k) {
            if (power[k] != 0.0) s += coef[k] * power[k] * std::pow(t, power[k] - 1.0);
        }
        return s;
    }
    // Eq. (7) term by term.
    [[nodiscard]] double rl(double t, double gamma) const {
        double s = 0.0;
        for (std::size_t k = 0; k < coef.size(); ++k) s += coef[k] * frac::rl_power(power[k], gamma, t);
        return s;
    }
};

// X(x) = c0 + c1 cos(m pi x)  or  X(x) = exp(x).
struct SpaceFunction {
    bool cosine;
    double c0 = 0.0, c1 = 0.0, k = 0.0;

    explicit SpaceFunction(const YAML::Node& node) : cosine(node["kind"].as<std::string>() == "cosine") {
        if (cosine) {
            c0 = node["c0"].as<double>();
            c1 = node["c1"].as<double>();
            k = node["m"].as<double>() * std::numbers::pi;
        } else if (node["kind"].as<std::string>() != "exp") {
            throw std::invalid_argument("X kind must be cosine or exp");
        }
    }
    [[nodiscard]] double value(double x) const { return cosine ? c0 + c1 * std::cos(k * x) : std::exp(x); }
    [[nodiscard]] double dx(double x) const { return cosine ? -c1 * k * std::sin(k * x) : std::exp(x); }
    [[nodiscard]] double dxx(double x) const { return cosine ? -c1 * k * k * std::cos(k * x) : std::exp(x); }
};

struct Outcome {
    double errorU, errorV, maxResidual;
};

Outcome manufactured(const frac::Coefficients& c, const TimeFunction& U, const TimeFunction& W,
                     const SpaceFunction& X, const frac::Wall& west, const frac::Wall& east, std::size_t N,
                     std::size_t steps, double tEnd) {
    const double h = 1.0 / static_cast<double>(N), dt = tEnd / static_cast<double>(steps);
    std::vector<double> x(N), Xc(N), Xxx(N), u0(N), v0(N);
    for (std::size_t i = 0; i < N; ++i) {
        x[i] = (static_cast<double>(i) + 0.5) * h;
        Xc[i] = X.value(x[i]);
        Xxx[i] = X.dxx(x[i]);
        u0[i] = U.value(0.0) * Xc[i];
        v0[i] = W.value(0.0) * Xc[i];
    }
    const double wallWest = west.a * X.value(0.0) + west.b * X.dx(0.0);  // g(t) = U(t) (a X + b X') at the wall
    const double wallEast = east.a * X.value(1.0) + east.b * X.dx(1.0);

    frac::Solver solver(c, west, east, N, dt, steps, u0, v0);
    std::vector<double> S1(N), S2(N);
    double maxResidual = 0.0;
    for (std::size_t n = 1; n <= steps; ++n) {
        const double t = dt * static_cast<double>(n);
        const double Ut = U.value(t), dU = U.derivative(t), dW = W.derivative(t), rlW = W.rl(t, c.gamma);
        for (std::size_t i = 0; i < N; ++i) {  // Eq. (8)
            S1[i] = (dU + dW) * Xc[i] - c.D * Ut * Xxx[i];
            S2[i] = (dW - c.ka * Ut + c.kb * rlW) * Xc[i];
        }
        maxResidual = std::max(maxResidual, std::fabs(solver.step(S1, S2, Ut * wallWest, Ut * wallEast)));
    }
    const std::vector<double> v = solver.v();
    double eu = 0.0, ev = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        eu = std::max(eu, std::fabs(solver.u()[i] - U.value(tEnd) * Xc[i]));
        ev = std::max(ev, std::fabs(v[i] - W.value(tEnd) * Xc[i]));
    }
    return {eu, ev, maxResidual};
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_b <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_b", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const double D = cfg["coefficients"]["D"].as<double>(), ka = cfg["coefficients"]["ka"].as<double>(),
                     kb = cfg["coefficients"]["kb"].as<double>();
        const auto gammas = cfg["gammas"].as<std::vector<double>>();
        const double tEnd = cfg["t_end"].as<double>();
        const double tol = cfg["order_tolerance"].as<double>();
        const double residualTol = cfg["mass_residual_tolerance"].as<double>();
        const YAML::Node timeStudy = cfg["time_study"], spaceStudy = cfg["space_study"];

        for (const auto& entry : cfg["cases"]) {
            const std::string id = entry.first.as<std::string>();
            const YAML::Node cs = entry.second;
            const SpaceFunction X(cs["X"]);
            const frac::Wall west{cs["west"]["a"].as<double>(), cs["west"]["b"].as<double>()};
            const frac::Wall east{cs["east"]["a"].as<double>(), cs["east"]["b"].as<double>()};
            for (const double gamma : gammas) {
                const frac::Coefficients c{D, ka, kb, gamma};
                const TimeFunction U(cs["U"], gamma), W(cs["W"], gamma);

                // (study name, list of (N, steps), refinement variable, expected order)
                struct Study {
                    std::string name;
                    std::vector<std::pair<long long, long long>> runs;
                    bool refineSpace;
                    double expected;
                };
                std::vector<Study> studies;
                {
                    Study s{"time", {}, false, frac::affine(timeStudy["expected_order"], gamma)};
                    for (const auto n : timeStudy["steps"].as<std::vector<long long>>())
                        s.runs.emplace_back(timeStudy["N"].as<long long>(), n);
                    studies.push_back(s);
                }
                {
                    Study s{"space", {}, true, frac::affine(spaceStudy["expected_order"], gamma)};
                    const double exponent = spaceStudy["steps_exponent"].as<double>();
                    for (const auto N : spaceStudy["N"].as<std::vector<long long>>())
                        s.runs.emplace_back(N, std::llround(std::pow(static_cast<double>(N), exponent)));
                    studies.push_back(s);
                }

                for (const Study& s : studies) {
                    std::vector<double> eu, ev;
                    double maxResidual = 0.0;
                    for (std::size_t k = 0; k < s.runs.size(); ++k) {
                        const auto [N, steps] = s.runs[k];
                        const Outcome o = manufactured(c, U, W, X, west, east, static_cast<std::size_t>(N),
                                                       static_cast<std::size_t>(steps), tEnd);
                        eu.push_back(o.errorU);
                        ev.push_back(o.errorV);
                        maxResidual = std::max(maxResidual, o.maxResidual);
                        double ou = frac::nan, ov = frac::nan;
                        if (k > 0) {
                            const double a = static_cast<double>(s.refineSpace ? s.runs[k - 1].first : s.runs[k - 1].second);
                            const double b = static_cast<double>(s.refineSpace ? N : steps);
                            ou = frac::observed_order(eu[k - 1], eu[k], a, b);
                            ov = frac::observed_order(ev[k - 1], ev[k], a, b);
                        }
                        const frac::Row base{.case_id = id, .study = s.name, .model = "fractional-FV", .gamma = gamma,
                                             .D = D, .ka = ka, .kb = kb, .N = N, .steps = steps};
                        frac::Row r = base;
                        r.quantity = "max_error_u";
                        r.error = o.errorU;
                        r.order = ou;
                        run.add(r);
                        r = base;
                        r.quantity = "max_error_v";
                        r.error = o.errorV;
                        r.order = ov;
                        run.add(r);
                        r = base;
                        r.quantity = "max_mass_residual_per_step";
                        r.value = o.maxResidual;
                        run.add(r);
                    }
                    const std::size_t m = s.runs.size() - 1;
                    const double a = static_cast<double>(s.refineSpace ? s.runs[m - 1].first : s.runs[m - 1].second);
                    const double b = static_cast<double>(s.refineSpace ? s.runs[m].first : s.runs[m].second);
                    std::ostringstream name;
                    name << id << ' ' << s.name << " gamma=" << gamma;
                    run.check_order(name.str() + " order u", frac::observed_order(eu[m - 1], eu[m], a, b), s.expected, tol);
                    run.check_order(name.str() + " order v", frac::observed_order(ev[m - 1], ev[m], a, b), s.expected, tol);
                    run.check_below(name.str() + " mass residual", maxResidual, residualTol);
                }
            }
        }
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_b: " << e.what() << '\n';
        return 2;
    }
}
