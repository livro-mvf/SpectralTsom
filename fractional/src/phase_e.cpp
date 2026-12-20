// Phase E: models with N exchange rates, Eqs. (9)-(11).
//   E1  N = 1 against the fractional model with gamma = 1 (coefficients of D1)
//   E2  three rates with equal b against one rate with the summed a
//   E3  mobile fraction (mode m = 0) with two rates against the exact matrix exponential and Eq. (11)
//   E4  Mittag-Leffler retention (gamma = 0.7) as a sum of exponentials
//   E5  truncated power-law distribution of rates p(b) ~ b^(nu-1)
//   Planted errors: b swapped and second rate omitted in E3b; exponent nu instead of nu - 1 in E5.
//
//   frac_phase_e <config.yaml> <output_dir>
#include "fractional/conversion.hpp"
#include "fractional/laplace.hpp"
#include "fractional/multirate.hpp"
#include "fractional/rates.hpp"
#include "fractional/record.hpp"
#include "fractional/solver.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

using Field = std::vector<double>;
constexpr frac::Wall noFlux{0.0, 1.0};
constexpr double inf = std::numeric_limits<double>::infinity();

std::string fmt(double x) {
    std::ostringstream s;
    s << x;
    return s.str();
}

double max_abs_diff(const Field& a, const Field& b) {
    double d = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::fabs(a[i] - b[i]));
    return d;
}

// 41 (count) logarithmically spaced instants from lo to hi.
Field log_times(double lo, double hi, int count) {
    Field t;
    for (int k = 0; k < count; ++k) t.push_back(lo * std::pow(hi / lo, static_cast<double>(k) / (count - 1)));
    return t;
}

// Mass drift, minima and step residual of a run.
struct Tracker {
    double mass0 = 0.0, drift = 0.0, minU = inf, minV = inf, maxResidual = 0.0;
    bool started = false;
    void observe(const Field& u, const Field& v, double h, double residual = 0.0) {
        double mass = 0.0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            mass += h * (u[i] + v[i]);
            minU = std::min(minU, u[i]);
            minV = std::min(minV, v[i]);
        }
        if (!started) {
            mass0 = mass;
            started = true;
        }
        drift = std::max(drift, std::fabs(mass - mass0));
        maxResidual = std::max(maxResidual, std::fabs(residual));
    }
    void observe_rates(const std::vector<Field>& vRates) {  // every v_i must be non-negative
        for (const auto& vi : vRates) minV = std::min(minV, *std::min_element(vi.begin(), vi.end()));
    }
};

void record_tracker(frac::Run& run, const std::string& id, const std::string& study, const Tracker& t,
                    double massTol) {
    for (const auto& [q, value] : {std::pair{"max_mass_drift", t.drift}, {"min_u", t.minU}, {"min_v", t.minV}}) {
        run.add({.case_id = id, .study = study, .model = "multirate", .quantity = q, .value = value});
    }
    run.check_below(id + " " + study + " mass drift", t.drift, massTol);
    run.check_at_least(id + " " + study + " min u", t.minU, 0.0);
    run.check_at_least(id + " " + study + " min v", t.minV, 0.0);
}

// Mobile fraction u(t) of mode m = 0 by Eq. (10), everything mobile at t = 0.
double mobile_fraction_scheme(const Field& a, const Field& b, std::size_t N, double t, long long steps, Tracker* tr) {
    const double h = 1.0 / static_cast<double>(N);
    frac::MultiRateSolver s(0.0, a, b, noFlux, noFlux, N, t / static_cast<double>(steps), Field(N, 1.0),
                            std::vector<Field>(a.size(), Field(N, 0.0)));
    if (tr != nullptr) tr->observe(s.u(), s.v(), h);
    for (long long n = 1; n <= steps; ++n) {
        const double res = s.step(0.0, 0.0);
        if (tr != nullptr) {
            tr->observe(s.u(), s.v(), h, res);
            tr->observe_rates(s.v_rates());
        }
    }
    return s.u()[0];
}

// Exact mobile fraction of mode m = 0: first component of exp(A t) (1, 0, ..., 0), with
//   u' = -sum_i a_i u + sum_i b_i v_i,  v_i' = a_i u - b_i v_i.
double mobile_fraction_exact(const Field& a, const Field& b, double t) {
    const std::size_t n = a.size() + 1;
    std::vector<double> A(n * n, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        A[0] -= a[i];
        A[0 * n + (i + 1)] = b[i];
        A[(i + 1) * n + 0] = a[i];
        A[(i + 1) * n + (i + 1)] = -b[i];
    }
    Field x(n, 0.0);
    x[0] = 1.0;
    return frac::expm_apply(A, n, t, x)[0];
}

using frac::Rates;

// Phase E5 discretisation: r intervals per decade (frac::bin_rates in rates.hpp).
Rates bin_rates(double exponent, double lo, double hi, int perDecade, double ka) {
    return frac::bin_rates(exponent, lo, hi, static_cast<int>(std::llround(perDecade * std::log10(hi / lo))), ka);
}

// Phase E5 closed form of the capacity sum_j a_j/b_j = ka int p/b, written apart from bin_rates:
//   nu != 1: ka nu/(nu - 1) (hi^(nu-1) - lo^(nu-1)) / (hi^nu - lo^nu);  nu = 1: ka ln(hi/lo) / (hi - lo).
double capacity_closed_form(double nu, double lo, double hi, double ka) {
    if (nu == 1.0) return ka * std::log(hi / lo) / (hi - lo);
    return ka * nu / (nu - 1.0) * (std::pow(hi, nu - 1.0) - std::pow(lo, nu - 1.0)) / (std::pow(hi, nu) - std::pow(lo, nu));
}

// Phase E5 reference retention: int p(b) e^(-bt) db = int b^nu e^(-bt) dlnb / int b^nu dlnb on [lo, hi],
// composite Simpson rule in ln b with `intervals` (even) intervals; independent of bin_rates.
double retention_quadrature(double nu, double lo, double hi, double t, int intervals) {
    const double x0 = std::log(lo), x1 = std::log(hi), hx = (x1 - x0) / intervals;
    double num = 0.0, den = 0.0;
    for (int k = 0; k <= intervals; ++k) {
        const double wk = (k == 0 || k == intervals) ? 1.0 : (k % 2 == 1 ? 4.0 : 2.0);
        const double bk = std::exp(x0 + k * hx);
        const double p = std::pow(bk, nu);  // b^(nu-1) times the Jacobian b
        num += wk * p * std::exp(-bk * t);
        den += wk * p;
    }
    return num / den;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_e <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_e", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const double tol = cfg["difference_tolerance"].as<double>();
        const double massTol = cfg["mass_tolerance"].as<double>();
        const double orderTol = cfg["order_tolerance"].as<double>();
        const int M = cfg["laplace_nodes"].as<int>();

        // Pulse used by E1 and E2: Gaussian scaled to discrete mass.
        const auto pulse = [&](std::size_t N) {
            const double h = 1.0 / static_cast<double>(N);
            const double x0 = cfg["pulse"]["center"].as<double>(), sd = cfg["pulse"]["sigma"].as<double>();
            Field p(N);
            double mass = 0.0;
            for (std::size_t i = 0; i < N; ++i) {
                const double x = (static_cast<double>(i) + 0.5) * h;
                p[i] = std::exp(-(x - x0) * (x - x0) / (2.0 * sd * sd));
                mass += h * p[i];
            }
            for (double& x : p) x *= cfg["pulse"]["mass"].as<double>() / mass;
            return p;
        };

        // E1
        {
            const YAML::Node b = cfg["E1"];
            const frac::Conversion c = frac::convert(b["sigma"].as<double>(), b["phi"].as<double>(),
                                                     b["theta"].as<double>(), b["dtau_l"].as<double>());
            const auto N = b["N"].as<std::size_t>();
            const double dt = b["dt"].as<double>(), h = 1.0 / static_cast<double>(N);
            const long long steps = std::llround(b["t_end"].as<double>() / dt);
            const Field u0 = pulse(N);
            frac::MultiRateSolver multi(c.D, {c.ka}, {c.kb}, noFlux, noFlux, N, dt, u0, {Field(N, 0.0)});
            frac::Solver fractional({c.D, c.ka, c.kb, 1.0}, noFlux, noFlux, N, dt, static_cast<std::size_t>(steps), u0,
                                    Field(N, 0.0));
            Tracker tm, tf;
            tm.observe(multi.u(), multi.v(), h);
            tf.observe(fractional.u(), fractional.v(), h);
            double du = 0.0, dv = 0.0;
            for (long long n = 1; n <= steps; ++n) {
                // step() first: the order in which function arguments are evaluated is unspecified.
                const double resMulti = multi.step(0.0, 0.0);
                const double resFractional = fractional.step(Field(N, 0.0), Field(N, 0.0), 0.0, 0.0);
                tm.observe(multi.u(), multi.v(), h, resMulti);
                tf.observe(fractional.u(), fractional.v(), h, resFractional);
                du = std::max(du, max_abs_diff(multi.u(), fractional.u()));
                dv = std::max(dv, max_abs_diff(multi.v(), fractional.v()));
            }
            const frac::Row base{.case_id = "E1", .study = "N=1 vs fractional gamma=1", .model = "multirate", .gamma = 1.0,
                                 .D = c.D, .ka = c.ka, .kb = c.kb, .N = static_cast<long long>(N), .steps = steps};
            frac::Row r = base;
            r.quantity = "max_abs_u_difference_all_steps";
            r.error = du;
            run.add(r);
            r = base;
            r.quantity = "max_abs_v_difference_all_steps";
            r.error = dv;
            run.add(r);
            run.check_below("E1 max|u_multirate - u_fractional|", du, tol);
            run.check_below("E1 max|v_multirate - v_fractional|", dv, tol);
            record_tracker(run, "E1", "multirate", tm, massTol);
            record_tracker(run, "E1", "fractional", tf, massTol);
        }

        // E2
        {
            const YAML::Node b = cfg["E2"];
            const auto N = b["N"].as<std::size_t>();
            const double D = b["D"].as<double>(), dt = b["dt"].as<double>(), h = 1.0 / static_cast<double>(N);
            const long long steps = std::llround(b["t_end"].as<double>() / dt);
            const Field u0 = pulse(N);
            const Field a3 = b["a"].as<Field>(), b3 = b["b"].as<Field>();
            const Field a1 = b["a_single"].as<Field>(), b1 = b["b_single"].as<Field>();
            frac::MultiRateSolver three(D, a3, b3, noFlux, noFlux, N, dt, u0, std::vector<Field>(a3.size(), Field(N, 0.0)));
            frac::MultiRateSolver one(D, a1, b1, noFlux, noFlux, N, dt, u0, std::vector<Field>(a1.size(), Field(N, 0.0)));
            Tracker t3, t1;
            t3.observe(three.u(), three.v(), h);
            t1.observe(one.u(), one.v(), h);
            double du = 0.0, dv = 0.0;
            for (long long n = 1; n <= steps; ++n) {
                const double resThree = three.step(0.0, 0.0);  // before observe: argument order is unspecified
                t3.observe(three.u(), three.v(), h, resThree);
                t3.observe_rates(three.v_rates());
                const double resOne = one.step(0.0, 0.0);
                t1.observe(one.u(), one.v(), h, resOne);
                du = std::max(du, max_abs_diff(three.u(), one.u()));
                dv = std::max(dv, max_abs_diff(three.v(), one.v()));
            }
            const frac::Row base{.case_id = "E2", .study = "3 rates equal b vs 1 rate", .model = "multirate", .D = D,
                                 .N = static_cast<long long>(N), .steps = steps};
            frac::Row r = base;
            r.quantity = "max_abs_u_difference_all_steps";
            r.error = du;
            run.add(r);
            r = base;
            r.quantity = "max_abs_v_difference_all_steps";
            r.error = dv;
            run.add(r);
            run.check_below("E2 max|u_3 - u_1|", du, tol);
            run.check_below("E2 max|v_3 - v_1|", dv, tol);
            record_tracker(run, "E2", "three rates", t3, massTol);
            record_tracker(run, "E2", "one rate", t1, massTol);
        }

        // E3 (+ planted errors in E3b)
        {
            const YAML::Node b = cfg["E3"];
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::vector<long long>>();
            const auto times = b["times"].as<Field>();
            const double exactTol = b["exact_tolerance"].as<double>();
            const Field rates = b["b"].as<Field>();
            // Returns the number of failed order criteria; rows and checks only when `checked`.
            const auto series = [&](const std::string& id, const std::string& model, const Field& aRun, const Field& bRun,
                                    const Field& aExact, const Field& bExact, bool checked) {
                int failed = 0;
                for (const double t : times) {
                    const double exact = mobile_fraction_exact(aExact, bExact, t);
                    if (checked) {
                        const double lap = frac::talbot_inverse(frac::MobileFractionTransform{aExact, bExact}, t, M);
                        run.add({.case_id = id, .study = "t=" + fmt(t), .model = "expm-vs-Eq11",
                                 .quantity = "mobile_fraction_exact", .value = exact, .error = std::fabs(exact - lap)});
                        run.check_below(id + " t=" + fmt(t) + " |expm - Talbot(11)|", std::fabs(exact - lap), exactTol);
                    }
                    Field err;
                    Tracker tr;
                    for (std::size_t k = 0; k < steps.size(); ++k) {
                        const double value = mobile_fraction_scheme(aRun, bRun, N, t, steps[k], &tr);
                        err.push_back(std::fabs(value - exact));
                        if (!checked) continue;
                        frac::Row r{.case_id = id, .study = "t=" + fmt(t), .model = model, .N = static_cast<long long>(N),
                                    .steps = steps[k], .quantity = "mobile_fraction", .value = value, .error = err.back()};
                        if (k > 0)
                            r.order = frac::observed_order(err[k - 1], err[k], static_cast<double>(steps[k - 1]),
                                                           static_cast<double>(steps[k]));
                        run.add(r);
                    }
                    const std::size_t m = steps.size() - 1;
                    const double order = frac::observed_order(err[m - 1], err[m], static_cast<double>(steps[m - 1]),
                                                              static_cast<double>(steps[m]));
                    if (std::fabs(order - 1.0) > orderTol) ++failed;
                    if (checked) {
                        run.check_order(id + " t=" + fmt(t) + " order", order, 1.0, orderTol);
                        record_tracker(run, id, "t=" + fmt(t), tr, massTol);
                    } else {
                        run.add({.case_id = id, .study = "t=" + fmt(t), .model = model, .N = static_cast<long long>(N),
                                 .steps = steps[m], .quantity = "order_last_pair", .value = order});
                    }
                }
                return failed;
            };
            for (const char* id : {"E3a", "E3b"}) {
                const Field a = b[id]["a"].as<Field>();
                series(id, "multirate", a, rates, a, rates, true);
            }
            const Field a = b["E3b"]["a"].as<Field>();
            const Field swapped{rates[1], rates[0]};
            const int fSwap = series("E3b", "planted-b-swapped", a, swapped, a, rates, false);
            run.check_at_least("E3b planted b swapped: failed order criteria (detected if >= 1)", fSwap, 1.0);
            const int fOmit = series("E3b", "planted-second-rate-omitted", Field{a[0]}, Field{rates[0]}, a, rates, false);
            run.check_at_least("E3b planted second rate omitted: failed order criteria (detected if >= 1)", fOmit, 1.0);
        }

        // E4
        {
            const YAML::Node b = cfg["E4"];
            const double gamma = b["gamma"].as<double>();
            const double lo = b["b_min"].as<double>(), hi = b["b_max"].as<double>();
            const Field times = log_times(b["t_min"].as<double>(), b["t_max"].as<double>(), b["t_count"].as<int>());
            const auto checked = b["checked_per_decade"].as<std::vector<int>>();
            const double relTol = b["relative_tolerance"].as<double>();
            const auto ml = [&](frac::cplx s) { return std::pow(s, gamma - 1.0) / (std::pow(s, gamma) + 1.0); };
            Field reference;
            for (const double t : times) reference.push_back(frac::talbot_inverse(ml, t, M));
            for (const int r : b["per_decade"].as<std::vector<int>>()) {
                const int count = static_cast<int>(std::llround(r * std::log10(hi / lo))) + 1;
                Field bj, wj;
                for (int j = 0; j < count; ++j) {
                    const double bb = lo * std::pow(10.0, static_cast<double>(j) / r);
                    // K(b) = sin(gamma pi)/pi * b^(gamma-1) / (b^(2 gamma) + 2 b^gamma cos(gamma pi) + 1)
                    const double K = std::sin(gamma * std::numbers::pi) / std::numbers::pi * std::pow(bb, gamma - 1.0) /
                                     (std::pow(bb, 2.0 * gamma) + 2.0 * std::pow(bb, gamma) * std::cos(gamma * std::numbers::pi) + 1.0);
                    bj.push_back(bb);
                    wj.push_back(K * bb * std::log(10.0) / r);
                }
                double worst = 0.0;
                for (std::size_t k = 0; k < times.size(); ++k) {
                    double sum = 0.0;
                    for (std::size_t j = 0; j < bj.size(); ++j) sum += wj[j] * std::exp(-bj[j] * times[k]);
                    const double rel = std::fabs(sum - reference[k]) / std::fabs(reference[k]);
                    worst = std::max(worst, rel);
                    run.add({.case_id = "E4", .study = "r=" + std::to_string(r) + " t=" + fmt(times[k]),
                             .model = "sum-of-exponentials", .gamma = gamma, .N = count, .quantity = "retention",
                             .value = sum, .error = rel});
                }
                run.add({.case_id = "E4", .study = "r=" + std::to_string(r), .model = "sum-of-exponentials", .gamma = gamma,
                         .N = count, .quantity = "max_relative_error", .error = worst});
                if (std::find(checked.begin(), checked.end(), r) != checked.end()) {
                    run.check_below("E4 r=" + std::to_string(r) + " max relative error", worst, relTol);
                }
            }
        }

        // E5 (+ planted exponent nu)
        {
            const YAML::Node b = cfg["E5"];
            const double lo = b["b_min"].as<double>(), hi = b["b_max"].as<double>(), ka = b["ka"].as<double>();
            const auto perDecade = b["per_decade"].as<std::vector<int>>();  // coarse, fine
            const Field times = log_times(b["t_min"].as<double>(), b["t_max"].as<double>(), b["t_count"].as<int>());
            const double capTol = b["capacity_tolerance"].as<double>();
            const double changeTol = b["mobile_change_tolerance"].as<double>();
            const double retTol = b["retention_tolerance"].as<double>();
            const int quad = b["quadrature_intervals"].as<int>();
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::vector<long long>>();
            const auto schemeTimes = b["scheme_times"].as<Field>();

            for (const double nu : b["nu"].as<Field>()) {
                const std::string tag = "nu=" + fmt(nu);
                // Capacity and retention criteria for a given exponent of p (nu - 1 correct, nu planted).
                // Returns the number of failed criteria; rows and checks only when `checked`.
                const auto capacityAndRetention = [&](double exponent, bool checked, const std::string& model) {
                    const Rates fine = bin_rates(exponent, lo, hi, perDecade[1], ka);
                    double cap = 0.0;
                    for (std::size_t j = 0; j < fine.a.size(); ++j) cap += fine.a[j] / fine.b[j];
                    const double closed = capacity_closed_form(nu, lo, hi, ka);
                    const double capErr = std::fabs(cap - closed) / std::fabs(closed);
                    double retWorst = 0.0;
                    for (const double t : times) {
                        double sum = 0.0;
                        for (std::size_t j = 0; j < fine.w.size(); ++j) sum += fine.w[j] * std::exp(-fine.b[j] * t);
                        const double ref = retention_quadrature(nu, lo, hi, t, quad);
                        retWorst = std::max(retWorst, std::fabs(sum - ref) / ref);
                        if (checked) {
                            run.add({.case_id = "E5", .study = tag + " r=" + std::to_string(perDecade[1]) + " t=" + fmt(t),
                                     .model = model, .ka = ka, .N = static_cast<long long>(fine.a.size()),
                                     .quantity = "retention", .value = sum, .error = std::fabs(sum - ref) / ref});
                        }
                    }
                    run.add({.case_id = "E5", .study = tag, .model = model, .ka = ka,
                             .N = static_cast<long long>(fine.a.size()), .quantity = "capacity", .value = cap, .error = capErr});
                    run.add({.case_id = "E5", .study = tag, .model = model, .ka = ka,
                             .N = static_cast<long long>(fine.a.size()), .quantity = "retention_max_relative_error",
                             .error = retWorst});
                    if (checked) {
                        run.check_below("E5 " + tag + " capacity vs closed form (relative)", capErr, capTol);
                        run.check_below("E5 " + tag + " retention vs quadrature (max relative)", retWorst, retTol);
                    }
                    return (capErr < capTol ? 0 : 1) + (retWorst < retTol ? 0 : 1);
                };
                capacityAndRetention(nu - 1.0, true, "binned");
                const int planted = capacityAndRetention(nu, false, "planted-exponent-nu");
                run.check_at_least("E5 " + tag + " planted exponent nu: failed criteria (detected if >= 1)", planted, 1.0);

                // Mobile fraction by Eq. (11): change from coarse to fine binning.
                const Rates coarse = bin_rates(nu - 1.0, lo, hi, perDecade[0], ka);
                const Rates fine = bin_rates(nu - 1.0, lo, hi, perDecade[1], ka);
                double change = 0.0;
                for (const double t : times) {
                    const double mc = frac::talbot_inverse(frac::MobileFractionTransform{coarse.a, coarse.b}, t, M);
                    const double mf = frac::talbot_inverse(frac::MobileFractionTransform{fine.a, fine.b}, t, M);
                    change = std::max(change, std::fabs(mf - mc) / std::fabs(mf));
                    run.add({.case_id = "E5", .study = tag + " t=" + fmt(t), .model = "Eq11", .ka = ka,
                             .N = static_cast<long long>(fine.a.size()), .quantity = "mobile_fraction_fine",
                             .value = mf, .error = std::fabs(mf - mc) / std::fabs(mf)});
                }
                run.check_below("E5 " + tag + " mobile fraction change r=" + std::to_string(perDecade[0]) + " -> " +
                                    std::to_string(perDecade[1]) + " (max relative)",
                                change, changeTol);

                // Scheme (10) against (11) with the fine binning.
                for (const double t : schemeTimes) {
                    const double exact = frac::talbot_inverse(frac::MobileFractionTransform{fine.a, fine.b}, t, M);
                    Field err;
                    Tracker tr;
                    for (std::size_t k = 0; k < steps.size(); ++k) {
                        const double value = mobile_fraction_scheme(fine.a, fine.b, N, t, steps[k], &tr);
                        err.push_back(std::fabs(value - exact));
                        frac::Row r{.case_id = "E5", .study = tag + " t=" + fmt(t), .model = "multirate", .ka = ka,
                                    .N = static_cast<long long>(N), .steps = steps[k], .quantity = "mobile_fraction",
                                    .value = value, .error = err.back()};
                        if (k > 0)
                            r.order = frac::observed_order(err[k - 1], err[k], static_cast<double>(steps[k - 1]),
                                                           static_cast<double>(steps[k]));
                        run.add(r);
                    }
                    const std::size_t m = steps.size() - 1;
                    run.check_order("E5 " + tag + " t=" + fmt(t) + " scheme order",
                                    frac::observed_order(err[m - 1], err[m], static_cast<double>(steps[m - 1]),
                                                         static_cast<double>(steps[m])),
                                    1.0, orderTol);
                    record_tracker(run, "E5", tag + " t=" + fmt(t), tr, massTol);
                }
            }
        }
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_e: " << e.what() << '\n';
        return 2;
    }
}
