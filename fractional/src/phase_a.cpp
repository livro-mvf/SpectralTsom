// Phase A: the discrete derivative of order 1 - gamma on its own.
//   A1, A2: D_t^(1-gamma) t^p at t_end by Grunwald-Letnikov (Eq. 3) and by L1, against Eq. (7).
//   A3, A4: y' = -D_t^(1-gamma) y, y(0) = y0, implicit Euler + GL, against y0 E_gamma(-t^gamma);
//           A4 replaces y^0 by y0/(1 + dt^gamma) (history and first difference).
//
//   frac_phase_a <config.yaml> <output_dir>
#include "fractional/derivative.hpp"
#include "fractional/record.hpp"

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string label(const std::string& id, double gamma, double p = frac::nan) {
    std::ostringstream s;
    s << id << " gamma=" << gamma;
    if (!std::isnan(p)) s << " p=" << p;
    return s.str();
}

// Implicit Euler for y' = -D^(1-gamma) y: Eq. (4) with kb = 1, ka = 0, S2 = 0.
double relax(double gamma, std::size_t n, double tEnd, double y0, bool corrected) {
    const double dt = tEnd / static_cast<double>(n);
    const double q = std::pow(dt, gamma);
    const std::vector<double> w = frac::gl_weights(gamma, n);
    std::vector<double> y(n + 1, 0.0);
    y[0] = corrected ? y0 / (1.0 + q) : y0;
    for (std::size_t k = 1; k <= n; ++k) {
        double history = 0.0;
        for (std::size_t j = 1; j <= k; ++j) history += w[j] * y[k - j];
        y[k] = (y[k - 1] - q * history) / (1.0 + q);
    }
    return y[n];
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_a <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_a", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const auto gammas = cfg["gammas"].as<std::vector<double>>();
        const auto steps = cfg["steps"].as<std::vector<long long>>();
        const double tEnd = cfg["t_end"].as<double>();
        const double tol = cfg["order_tolerance"].as<double>();

        // A1, A2: powers of t.
        for (const char* id : {"A1", "A2"}) {
            const YAML::Node block = cfg[id];
            const std::string model = block["model"].as<std::string>();
            for (const YAML::Node& entry : block["powers"]) {
                for (const double gamma : gammas) {
                    const double p = frac::affine(entry["p"], gamma);
                    const double exact = frac::rl_power(p, gamma, tEnd);
                    std::vector<double> err;
                    for (std::size_t s = 0; s < steps.size(); ++s) {
                        const auto n = static_cast<std::size_t>(steps[s]);
                        const double dt = tEnd / static_cast<double>(n);
                        std::vector<double> y(n + 1);
                        for (std::size_t k = 0; k <= n; ++k) y[k] = std::pow(static_cast<double>(k) * dt, p);
                        const double value = model == "GL"
                                                 ? frac::gl_derivative(y, frac::gl_weights(gamma, n), dt, gamma)
                                                 : frac::l1_derivative(y, dt, gamma);
                        err.push_back(std::fabs(value - exact));
                        frac::Row r{.case_id = id, .model = model, .gamma = gamma, .p = p, .steps = steps[s],
                                    .quantity = "D^(1-gamma) t^p at t_end", .value = value, .error = err.back()};
                        if (s > 0 && !entry["exact_tolerance"]) {
                            r.order = frac::observed_order(err[s - 1], err[s], static_cast<double>(steps[s - 1]),
                                                           static_cast<double>(steps[s]));
                        }
                        run.add(r);
                        if (entry["exact_tolerance"]) {
                            run.check_below(label(id, gamma, p) + " n=" + std::to_string(n) + " error", err[s],
                                            entry["exact_tolerance"].as<double>());
                        }
                    }
                    if (!entry["exact_tolerance"]) {
                        const std::size_t m = steps.size() - 1;
                        run.check_order(label(id, gamma, p) + " order",
                                        frac::observed_order(err[m - 1], err[m], static_cast<double>(steps[m - 1]),
                                                             static_cast<double>(steps[m])),
                                        frac::affine(entry["expected_order"], gamma), tol);
                    }
                }
            }
        }

        // A3, A4: relaxation y' = -D^(1-gamma) y.
        const double mlTol = cfg["mittag_leffler_tolerance"].as<double>();
        for (const char* id : {"A3", "A4"}) {
            const YAML::Node block = cfg[id];
            const bool corrected = block["corrected"].as<bool>();
            const double y0 = block["y0"].as<double>();
            for (const double gamma : gammas) {
                const double exact = y0 * frac::mittag_leffler(gamma, -std::pow(tEnd, gamma), mlTol);
                std::vector<double> err;
                for (std::size_t s = 0; s < steps.size(); ++s) {
                    const double value = relax(gamma, static_cast<std::size_t>(steps[s]), tEnd, y0, corrected);
                    err.push_back(std::fabs(value - exact));
                    frac::Row r{.case_id = id, .model = corrected ? "GL-corrected" : "GL", .gamma = gamma,
                                .steps = steps[s], .quantity = "y at t_end", .value = value, .error = err.back()};
                    if (s > 0) {
                        r.order = frac::observed_order(err[s - 1], err[s], static_cast<double>(steps[s - 1]),
                                                       static_cast<double>(steps[s]));
                    }
                    run.add(r);
                }
                const std::size_t m = steps.size() - 1;
                run.check_order(label(id, gamma) + " order",
                                frac::observed_order(err[m - 1], err[m], static_cast<double>(steps[m - 1]),
                                                     static_cast<double>(steps[m])),
                                frac::affine(block["expected_order"], gamma), tol);
            }
        }
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_a: " << e.what() << '\n';
        return 2;
    }
}
