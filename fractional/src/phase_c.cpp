// Phase C: no sources, walls without flux.
//   C1  mode cos(m pi x), u(0) = 1, v(0) = 0, against the Laplace inversion with the discrete Q^2
//   C2  gamma = 1 against the closed-form classical mobile-immobile model
//   C3  everything retained at t = 0 (u = 0, v = 1), without and with v^0 -> v^0/(1+q); for gamma < 1
//       judged by a least-squares fit of the signed amplitude errors, with a planted error
//   C4  Gaussian pulse: no negative values, constant mass
//   C5  multiply-adds of the history sum against the number of steps (wall time recorded only)
//   C6  planted errors, one at a time, must be detected
//
//   frac_phase_c <config.yaml> <output_dir>
#include "fractional/laplace.hpp"
#include "fractional/record.hpp"
#include "fractional/solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr frac::Wall noFlux{0.0, 1.0};

std::string fmt(double x) {
    std::ostringstream s;
    s << x;
    return s.str();
}

// Discrete decay rate D (4/h^2) sin^2(Q h/2), Q = m pi: cos(m pi x_i) is an exact eigenvector of the
// cell-centred operator of Eq. (5) with walls without flux.
double discrete_lambda(double D, double m, std::size_t N) {
    const double h = 1.0 / static_cast<double>(N);
    const double s = std::sin(0.5 * m * std::numbers::pi * h);
    return D * 4.0 / (h * h) * s * s;
}

struct ModeResult {
    double errorU, errorV, maxResidual;
    double amplitudeErrorU, amplitudeErrorV;  // signed: projection of u (v) on X minus the exact amplitude
    unsigned long long historyOperations;
};

// Runs mode cos(m pi x) with amplitudes (u0, v0) to time t and compares with amplitudes (exactU, exactV).
ModeResult run_mode(const frac::Coefficients& c, double m, std::size_t N, std::size_t steps, double t, double u0,
                    double v0, double exactU, double exactV, const frac::Options& options = {}) {
    const double h = 1.0 / static_cast<double>(N);
    std::vector<double> X(N), uInit(N), vInit(N);
    for (std::size_t i = 0; i < N; ++i) {
        X[i] = std::cos(m * std::numbers::pi * (static_cast<double>(i) + 0.5) * h);
        uInit[i] = u0 * X[i];
        vInit[i] = v0 * X[i];
    }
    frac::Solver solver(c, noFlux, noFlux, N, t / static_cast<double>(steps), steps, uInit, vInit, options);
    const std::vector<double> zero(N, 0.0);
    double maxResidual = 0.0;
    for (std::size_t n = 1; n <= steps; ++n) maxResidual = std::max(maxResidual, std::fabs(solver.step(zero, zero, 0.0, 0.0)));
    const std::vector<double> v = solver.v();
    double eu = 0.0, ev = 0.0, uX = 0.0, vX = 0.0, XX = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        eu = std::max(eu, std::fabs(solver.u()[i] - exactU * X[i]));
        ev = std::max(ev, std::fabs(v[i] - exactV * X[i]));
        uX += solver.u()[i] * X[i];
        vX += v[i] * X[i];
        XX += X[i] * X[i];
    }
    return {eu, ev, maxResidual, uX / XX - exactU, vX / XX - exactV, solver.history_operations()};
}

double order_at(const std::vector<double>& e, const std::vector<long long>& n, std::size_t k) {
    return frac::observed_order(e[k - 1], e[k], static_cast<double>(n[k - 1]), static_cast<double>(n[k]));
}

struct SeriesResult {
    double orderU, orderV, maxResidual;
    int failed;  // failed criteria among: order of u, order of v, mass residual
    std::vector<double> amplitudeErrorU, amplitudeErrorV;
};

// Phase C3 fit: least squares e(dt) = Cg dt^gamma + C1 dt + C2 dt^(1+gamma), by modified Gram-Schmidt
// (applied twice) on the columns scaled to unit maximum.
struct ErrorFit {
    double Cg, C1, C2, maxDeviation;
};

ErrorFit fit_error(const std::vector<double>& dt, const std::vector<double>& e, double gamma) {
    const std::size_t n = dt.size();
    const double exponents[3] = {gamma, 1.0, 1.0 + gamma};
    std::vector<std::vector<double>> a(3, std::vector<double>(n));
    double scale[3];
    for (int k = 0; k < 3; ++k) {
        scale[k] = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            a[k][i] = std::pow(dt[i], exponents[k]);
            scale[k] = std::max(scale[k], std::fabs(a[k][i]));
        }
        for (double& x : a[k]) x /= scale[k];
    }
    const auto dot = [n](const std::vector<double>& x, const std::vector<double>& y) {
        double s = 0.0;
        for (std::size_t i = 0; i < n; ++i) s += x[i] * y[i];
        return s;
    };
    double R[3][3] = {};
    std::vector<std::vector<double>> q = a;
    for (int k = 0; k < 3; ++k) {
        for (int pass = 0; pass < 2; ++pass) {
            for (int j = 0; j < k; ++j) {
                const double r = dot(q[j], q[k]);
                R[j][k] += r;
                for (std::size_t i = 0; i < n; ++i) q[k][i] -= r * q[j][i];
            }
        }
        R[k][k] = std::sqrt(dot(q[k], q[k]));
        for (double& x : q[k]) x /= R[k][k];
    }
    double c[3];
    for (int k = 2; k >= 0; --k) {
        c[k] = dot(q[k], e);
        for (int j = k + 1; j < 3; ++j) c[k] -= R[k][j] * c[j];
        c[k] /= R[k][k];
    }
    for (int k = 0; k < 3; ++k) c[k] /= scale[k];
    double deviation = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double model = c[0] * std::pow(dt[i], gamma) + c[1] * dt[i] + c[2] * std::pow(dt[i], 1.0 + gamma);
        deviation = std::max(deviation, std::fabs(e[i] - model));
    }
    return {c[0], c[1], c[2], deviation};
}

// Convergence series of one mode: rows for every n (if run is given) and order checks on the last pair.
SeriesResult mode_series(frac::Run* run, const std::string& id, const std::string& model, const frac::Coefficients& c,
                double m, std::size_t N, double t, const std::vector<long long>& steps, double u0, double v0,
                double exactU, double exactV, double expected, double tol, double residualTol,
                const frac::Options& options = {}, bool checkOrder = true) {
    std::vector<double> eu, ev, au, av;
    double maxResidual = 0.0;
    const std::string study = "m=" + fmt(m) + " t=" + fmt(t);
    for (std::size_t k = 0; k < steps.size(); ++k) {
        const ModeResult r = run_mode(c, m, N, static_cast<std::size_t>(steps[k]), t, u0, v0, exactU, exactV, options);
        eu.push_back(r.errorU);
        ev.push_back(r.errorV);
        au.push_back(r.amplitudeErrorU);
        av.push_back(r.amplitudeErrorV);
        maxResidual = std::max(maxResidual, r.maxResidual);
        if (run == nullptr) continue;
        const frac::Row base{.case_id = id, .study = study, .model = model, .gamma = c.gamma, .D = c.D, .ka = c.ka,
                             .kb = c.kb, .N = static_cast<long long>(N), .steps = steps[k]};
        frac::Row row = base;
        row.quantity = "max_error_u";
        row.error = r.errorU;
        if (k > 0) row.order = order_at(eu, steps, k);
        run->add(row);
        row = base;
        row.quantity = "max_error_v";
        row.error = r.errorV;
        if (k > 0) row.order = order_at(ev, steps, k);
        run->add(row);
        row = base;
        row.quantity = "signed_amplitude_error_u";
        row.error = r.amplitudeErrorU;
        run->add(row);
        row = base;
        row.quantity = "signed_amplitude_error_v";
        row.error = r.amplitudeErrorV;
        run->add(row);
        row = base;
        row.quantity = "max_mass_residual_per_step";
        row.value = r.maxResidual;
        run->add(row);
    }
    const std::size_t last = steps.size() - 1;
    const double ou = order_at(eu, steps, last), ov = order_at(ev, steps, last);
    int failed = 0;
    failed += std::fabs(ou - expected) <= tol ? 0 : 1;
    failed += std::fabs(ov - expected) <= tol ? 0 : 1;
    failed += maxResidual < residualTol ? 0 : 1;
    if (run != nullptr && checkOrder) {
        const std::string name = id + " " + model + " gamma=" + fmt(c.gamma) + " " + study;
        run->check_order(name + " order u", ou, expected, tol);
        run->check_order(name + " order v", ov, expected, tol);
    }
    return {ou, ov, maxResidual, failed, au, av};
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_c <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_c", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const double D = cfg["coefficients"]["D"].as<double>(), ka = cfg["coefficients"]["ka"].as<double>(),
                     kb = cfg["coefficients"]["kb"].as<double>();
        const double tol = cfg["order_tolerance"].as<double>();
        const double residualTol = cfg["mass_residual_tolerance"].as<double>();
        const int M = cfg["laplace"]["nodes"].as<int>(), Mcheck = cfg["laplace"]["check_nodes"].as<int>();
        const double laplaceTol = cfg["laplace"]["tolerance"].as<double>();

        // Laplace inversion of one mode, with the check against a finer contour.
        const auto exact = [&](const std::string& id, const frac::ModeTransform& tr, double t) {
            const auto fu = [&](frac::cplx s) { return tr.u(s); };
            const auto fv = [&](frac::cplx s) { return tr.v(s); };
            const double u = frac::talbot_inverse(fu, t, M), v = frac::talbot_inverse(fv, t, M);
            const double du = std::fabs(u - frac::talbot_inverse(fu, t, Mcheck));
            const double dv = std::fabs(v - frac::talbot_inverse(fv, t, Mcheck));
            run.check_below(id + " Laplace inversion gamma=" + fmt(tr.gamma) + " t=" + fmt(t) + " lambda=" +
                                fmt(tr.lambda) + " |M - M_check|",
                            std::max(du, dv), laplaceTol);
            return std::pair{u, v};
        };

        // C1
        {
            const YAML::Node b = cfg["C1"];
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::vector<long long>>();
            for (const double gamma : b["gammas"].as<std::vector<double>>()) {
                const frac::Coefficients c{D, ka, kb, gamma};
                for (const double m : b["modes"].as<std::vector<double>>()) {
                    for (const double t : b["times"].as<std::vector<double>>()) {
                        const auto [eu, ev] = exact("C1", {discrete_lambda(D, m, N), ka, kb, gamma, 1.0, 0.0}, t);
                        mode_series(&run, "C1", "GL", c, m, N, t, steps, 1.0, 0.0, eu, ev,
                                    b["expected_order"].as<double>(), tol, residualTol);
                    }
                }
            }
        }

        // C2
        {
            const YAML::Node b = cfg["C2"];
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::vector<long long>>();
            const double gamma = 1.0;
            const frac::Coefficients c{D, ka, kb, gamma};
            for (const double m : b["modes"].as<std::vector<double>>()) {
                for (const double t : b["times"].as<std::vector<double>>()) {
                    const double lambda = discrete_lambda(D, m, N);
                    const auto [mu, mv] = frac::mim_mode(lambda, ka, kb, 1.0, 0.0, t);
                    const auto [lu, lv] = exact("C2", {lambda, ka, kb, gamma, 1.0, 0.0}, t);
                    run.add({.case_id = "C2", .study = "m=" + fmt(m) + " t=" + fmt(t), .model = "Laplace-vs-MIM",
                             .gamma = gamma, .D = D, .ka = ka, .kb = kb, .N = static_cast<long long>(N),
                             .quantity = "laplace_minus_closed_form_u_v_max",
                             .error = std::max(std::fabs(lu - mu), std::fabs(lv - mv))});
                    run.check_below("C2 Laplace vs closed form m=" + fmt(m) + " t=" + fmt(t),
                                    std::max(std::fabs(lu - mu), std::fabs(lv - mv)), b["laplace_tolerance"].as<double>());
                    mode_series(&run, "C2", "GL-vs-MIM", c, m, N, t, steps, 1.0, 0.0, mu, mv,
                                b["expected_order"].as<double>(), tol, residualTol);
                }
            }
        }

        // C3: gamma = 1 by the order of the last pair; gamma < 1 by the fit of the signed amplitude errors
        //     (orders recorded, not checked), plus a planted error that criterion (b) must detect.
        {
            const YAML::Node b = cfg["C3"];
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::vector<long long>>();
            const double u0 = b["u0"].as<double>(), v0 = b["v0"].as<double>();
            const double fitTol = b["fit_deviation_tolerance"].as<double>();
            const double cgTol = b["corrected_Cg_ratio_tolerance"].as<double>();
            for (const double gamma : b["gammas"].as<std::vector<double>>()) {
                const frac::Coefficients c{D, ka, kb, gamma};
                const bool fitted = gamma < 1.0;
                int plantedDetected = 0, plantedSeries = 0;
                for (const double m : b["modes"].as<std::vector<double>>()) {
                    for (const double t : b["times"].as<std::vector<double>>()) {
                        const auto [eu, ev] = exact("C3", {discrete_lambda(D, m, N), ka, kb, gamma, u0, v0}, t);
                        const SeriesResult plain = mode_series(&run, "C3", "GL", c, m, N, t, steps, u0, v0, eu, ev,
                                                               frac::affine(b["expected_order_uncorrected"], gamma),
                                                               tol, residualTol, {}, !fitted);
                        const SeriesResult corrected = mode_series(
                            &run, "C3", "GL-corrected", c, m, N, t, steps, u0, v0, eu, ev,
                            frac::affine(b["expected_order_corrected"], gamma), tol, residualTol,
                            {.correctInitialV = true}, !fitted);
                        if (!fitted) continue;
                        const SeriesResult planted = mode_series(
                            &run, "C3", "GL-planted-history-only", c, m, N, t, steps, u0, v0, eu, ev, 1.0, tol,
                            residualTol, {.correctInitialV = true, .fault = frac::Fault::correction_history_only}, false);

                        std::vector<double> dt;
                        for (const auto n : steps) dt.push_back(t / static_cast<double>(n));
                        const std::string study = "m=" + fmt(m) + " t=" + fmt(t);
                        for (const char* var : {"u", "v"}) {
                            const bool isU = var[0] == 'u';
                            const auto fitOf = [&](const SeriesResult& r, const std::string& model) {
                                const std::vector<double>& e = isU ? r.amplitudeErrorU : r.amplitudeErrorV;
                                const ErrorFit f = fit_error(dt, e, gamma);
                                double emax = 0.0;
                                for (const double x : e) emax = std::max(emax, std::fabs(x));
                                const frac::Row base{.case_id = "C3", .study = study, .model = model, .gamma = gamma,
                                                     .D = D, .ka = ka, .kb = kb, .N = static_cast<long long>(N)};
                                const std::string sv = std::string("_") + var;
                                for (const auto& [q, value] : {std::pair{"fit_Cg", f.Cg}, {"fit_C1", f.C1}, {"fit_C2", f.C2},
                                                               {"fit_max_deviation", f.maxDeviation},
                                                               {"max_abs_signed_error", emax}}) {
                                    frac::Row row = base;
                                    row.quantity = q + sv;
                                    row.value = value;
                                    run.add(row);
                                }
                                return std::pair{f, emax};
                            };
                            const auto [fPlain, ePlain] = fitOf(plain, "GL");
                            const auto [fCorr, eCorr] = fitOf(corrected, "GL-corrected");
                            const auto [fPlant, ePlant] = fitOf(planted, "GL-planted-history-only");
                            const std::string name = "C3 gamma=" + fmt(gamma) + " " + study + " " + var;
                            run.check_below(name + " (a) fit deviation / max|e|, uncorrected", fPlain.maxDeviation / ePlain, fitTol);
                            run.check_below(name + " (a) fit deviation / max|e|, corrected", fCorr.maxDeviation / eCorr, fitTol);
                            run.check_below(name + " (b) |Cg corrected| / |Cg uncorrected|",
                                            std::fabs(fCorr.Cg) / std::fabs(fPlain.Cg), cgTol);
                            ++plantedSeries;
                            if (!(std::fabs(fPlant.Cg) / std::fabs(fPlain.Cg) < cgTol)) ++plantedDetected;
                        }
                    }
                }
                if (fitted) {
                    run.add({.case_id = "C3", .study = "planted history-only correction", .model = "GL-planted-history-only",
                             .gamma = gamma, .D = D, .ka = ka, .kb = kb, .N = static_cast<long long>(N),
                             .quantity = "series_failing_b_of_" + std::to_string(plantedSeries),
                             .value = static_cast<double>(plantedDetected)});
                    run.check_at_least("C3 gamma=" + fmt(gamma) + " planted history-only correction: series failing (b)",
                                       plantedDetected, 1.0);
                }
            }
        }

        // C4
        {
            const YAML::Node b = cfg["C4"];
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::size_t>();
            const double tEnd = b["t_end"].as<double>(), sigma = b["sigma"].as<double>(), x0 = b["center"].as<double>();
            const double massTol = b["mass_tolerance"].as<double>();
            const double h = 1.0 / static_cast<double>(N);
            for (const double gamma : b["gammas"].as<std::vector<double>>()) {
                std::vector<double> u0(N), v0(N, 0.0);
                for (std::size_t i = 0; i < N; ++i) {
                    const double x = (static_cast<double>(i) + 0.5) * h;
                    u0[i] = std::exp(-(x - x0) * (x - x0) / (2.0 * sigma * sigma));
                }
                double mass0 = 0.0;
                for (const double value : u0) mass0 += h * value;
                frac::Solver solver({D, ka, kb, gamma}, noFlux, noFlux, N, tEnd / static_cast<double>(steps), steps, u0, v0);
                const std::vector<double> zero(N, 0.0);
                double minU = *std::min_element(u0.begin(), u0.end()), minV = 0.0, drift = 0.0, maxResidual = 0.0;
                for (std::size_t n = 1; n <= steps; ++n) {
                    maxResidual = std::max(maxResidual, std::fabs(solver.step(zero, zero, 0.0, 0.0)));
                    const std::vector<double> v = solver.v();
                    double mass = 0.0;
                    for (std::size_t i = 0; i < N; ++i) {
                        mass += h * (solver.u()[i] + v[i]);
                        minU = std::min(minU, solver.u()[i]);
                        minV = std::min(minV, v[i]);
                    }
                    drift = std::max(drift, std::fabs(mass - mass0));
                }
                const frac::Row base{.case_id = "C4", .study = "pulse", .model = "GL", .gamma = gamma, .D = D, .ka = ka,
                                     .kb = kb, .N = static_cast<long long>(N), .steps = static_cast<long long>(steps)};
                for (const auto& [q, value] : {std::pair{"min_u", minU}, {"min_v", minV}, {"max_mass_drift", drift},
                                               {"max_mass_residual_per_step", maxResidual}, {"mass0", mass0}}) {
                    frac::Row r = base;
                    r.quantity = q;
                    r.value = value;
                    run.add(r);
                }
                const std::string name = "C4 gamma=" + fmt(gamma);
                run.check_at_least(name + " min u", minU, 0.0);
                run.check_at_least(name + " min v", minV, 0.0);
                run.check_below(name + " mass drift", drift, massTol);
            }
        }

        // C5: multiply-adds of the history sum (checked) and wall time (information only).
        {
            const YAML::Node b = cfg["C5"];
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::vector<long long>>();
            const double gamma = b["gamma"].as<double>(), t = b["t_end"].as<double>();
            const frac::Coefficients c{D, ka, kb, gamma};
            std::vector<double> ops, seconds;
            for (std::size_t k = 0; k < steps.size(); ++k) {
                const auto start = std::chrono::steady_clock::now();
                const ModeResult r = run_mode(c, 1.0, N, static_cast<std::size_t>(steps[k]), t, 1.0, 0.0, 0.0, 0.0);
                seconds.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
                ops.push_back(static_cast<double>(r.historyOperations));
                const frac::Row base{.case_id = "C5", .study = "cost", .model = "GL", .gamma = gamma, .D = D, .ka = ka,
                                     .kb = kb, .N = static_cast<long long>(N), .steps = steps[k]};
                frac::Row row = base;
                row.quantity = "history_multiply_adds";
                row.value = ops.back();
                if (k > 0) row.order = -order_at(ops, steps, k);
                run.add(row);
                row = base;
                row.quantity = "wall_time_s";
                row.value = seconds.back();
                if (k > 0) row.order = -order_at(seconds, steps, k);
                run.add(row);
            }
            const std::size_t last = steps.size() - 1;
            run.check_order("C5 operation-count exponent (ops ~ n^p)", -order_at(ops, steps, last),
                            b["expected_exponent"].as<double>(), b["exponent_tolerance"].as<double>());
        }

        // C6
        {
            const YAML::Node b = cfg["C6"];
            const auto N = b["N"].as<std::size_t>();
            const auto steps = b["steps"].as<std::vector<long long>>();
            const double gamma = b["gamma"].as<double>(), t = b["t_end"].as<double>();
            const frac::Coefficients c{D, ka, kb, gamma};
            const auto modes = b["modes"].as<std::vector<double>>();
            const std::vector<std::pair<std::string, frac::Fault>> faults{
                {"none (control)", frac::Fault::none},
                {"weights_gamma", frac::Fault::weights_gamma},
                {"swap_ka_kb", frac::Fault::swap_ka_kb},
                {"dt_for_dt_gamma", frac::Fault::dt_for_dt_gamma},
                {"omit_D", frac::Fault::omit_D},
                {"truncate_history", frac::Fault::truncate_history},
                {"no_v_in_balance", frac::Fault::no_v_in_balance},
            };
            for (const auto& [name, fault] : faults) {
                int failed = 0;
                for (const double m : modes) {
                    const auto [eu, ev] = exact("C6", {discrete_lambda(D, m, N), ka, kb, gamma, 1.0, 0.0}, t);
                    const SeriesResult r = mode_series(nullptr, "C6", name, c, m, N, t, steps, 1.0, 0.0, eu, ev,
                                                       b["expected_order"].as<double>(), tol, residualTol, {.fault = fault});
                    failed += r.failed;
                    const frac::Row base{.case_id = "C6", .study = name + " m=" + fmt(m), .model = "GL", .gamma = gamma,
                                         .D = D, .ka = ka, .kb = kb, .N = static_cast<long long>(N), .steps = steps.back()};
                    for (const auto& [q, value] : {std::pair{"order_u_last_pair", r.orderU}, {"order_v_last_pair", r.orderV},
                                                   {"max_mass_residual_per_step", r.maxResidual}}) {
                        frac::Row row = base;
                        row.quantity = q;
                        row.value = value;
                        run.add(row);
                    }
                }
                run.add({.case_id = "C6", .study = name, .model = "GL", .gamma = gamma, .D = D, .ka = ka, .kb = kb,
                         .N = static_cast<long long>(N), .quantity = "failed_criteria", .value = static_cast<double>(failed)});
                if (fault == frac::Fault::none) {
                    run.check_below("C6 control: failed criteria", failed, 0.5);
                } else {
                    run.check_at_least("C6 planted " + name + ": failed criteria (detected if >= 1)", failed, 1.0);
                }
            }
        }
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_c: " << e.what() << '\n';
        return 2;
    }
}
