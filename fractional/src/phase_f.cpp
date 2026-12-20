// Phase F: imitation without noise. Mobile fraction m and mean squared displacement X of Eq. (12),
// everything mobile at t = 0, medium without walls; each quantity fitted separately by minimising
// E = max_k |model(t_k)/generator(t_k) - 1| (fit.hpp), with the certificate of the optimum.
//   F0  verification: Eq. (12) against closed forms (N = 1); variance of u+v from the solver against X
//   F1  fractional generators fitted by Fick, N = 1, 2, 3 and the truncated distribution
//   F2  as F1 at other starting times
//   F3  N-rate generators fitted by the fractional model and by every N up to the generator's
//
//   frac_phase_f <config.yaml> <output_dir>
#include "fractional/fit.hpp"
#include "fractional/laplace.hpp"
#include "fractional/record.hpp"
#include "fractional/solver.hpp"

#include <nlopt.hpp>

#include <atomic>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

using frac::fit::Kind;
using frac::fit::Model;
using frac::fit::Quantity;
using frac::fit::Vec;

std::string fmt(double x, int digits = 6) {
    std::ostringstream s;
    s << std::setprecision(digits) << x;
    return s.str();
}

Vec log_times(double t0, double decades, int count) {
    Vec t;
    for (int k = 0; k < count; ++k) t.push_back(t0 * std::pow(10.0, decades * k / (count - 1)));
    return t;
}

Model parse_model(const std::string& s, Quantity q, int bins) {
    Model m;
    m.quantity = q;
    m.bins = bins;
    if (s == "fick") {
        m.kind = Kind::fick;
    } else if (s == "fractional") {
        m.kind = Kind::fractional;
    } else if (s == "truncated") {
        m.kind = Kind::truncated;
    } else if (s.rfind("rates", 0) == 0) {
        m.kind = Kind::rates;
        m.rates = std::stoi(s.substr(5));
    } else {
        throw std::invalid_argument("unknown model " + s);
    }
    return m;
}

struct Generator {
    std::string caseId, label;
    Model model;      // quantity set per task
    Vec core;         // parameters without D (logarithms as in fit.hpp)
    double D = 1.0;
    int rates = 0;    // F3: number of rates of the generator
};

struct Task {
    std::size_t generator;
    Quantity quantity;
    double t0, L;
    Model model;
    std::uint64_t seed;
    // results
    frac::fit::FitResult result;
    Vec times, gen, fitted;
};

Vec generator_params(const Generator& g, Quantity q) {
    Vec p = g.core;
    if (q == Quantity::msd) p.push_back(std::log(g.D));
    return p;
}

std::string params_text(const Model& m, const Vec& p) {
    std::ostringstream s;
    s << std::setprecision(17);
    const auto names = m.names();
    for (std::size_t i = 0; i < names.size(); ++i) s << (i ? ";" : "") << names[i] << '=' << m.natural(p, i);
    return s.str();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_f <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_f", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const int M = cfg["laplace_nodes"].as<int>();
        const auto seed = cfg["seed"].as<std::uint64_t>();
        int major = 0, minor = 0, bugfix = 0;
        nlopt::version(major, minor, bugfix);
        run.seed(std::to_string(seed));
        run.info("nlopt_version", std::to_string(major) + "." + std::to_string(minor) + "." + std::to_string(bugfix));

        std::vector<std::vector<std::string>> table;
        // Rows without the three stage columns get them empty (after E).
        const auto row = [&](std::vector<std::string> cells) {
            if (cells.size() == 14) cells.insert(cells.begin() + 8, 3, std::string());
            table.push_back(std::move(cells));
        };

        // ------------------------------------------------------------------ F0
        {
            const YAML::Node b = cfg["F0"]["closed_form"];
            const double a = b["a"].as<double>(), bb = b["b"].as<double>(), D = b["D"].as<double>();
            const double lambda = a + bb, phi = bb / (a + bb);
            Model mm{Kind::rates, 1, Quantity::mobile, 0}, mx{Kind::rates, 1, Quantity::msd, 0};
            const Vec pm{std::log(a), std::log(bb)}, px{std::log(a), std::log(bb), std::log(D)};
            const frac::fit::TalbotGrid grid(log_times(b["t_min"].as<double>(),
                                                       std::log10(b["t_max"].as<double>() / b["t_min"].as<double>()),
                                                       b["t_count"].as<int>()),
                                             M);
            const Vec m12 = frac::fit::values(mm, pm, grid), x12 = frac::fit::values(mx, px, grid);
            double em = 0.0, ex = 0.0;
            for (std::size_t k = 0; k < grid.times().size(); ++k) {
                const double t = grid.times()[k];
                const double mExact = phi + (1.0 - phi) * std::exp(-lambda * t);
                const double xExact = 2.0 * D * (phi * t + (1.0 - phi) * (-std::expm1(-lambda * t)) / lambda);
                em = std::max(em, std::fabs(m12[k] / mExact - 1.0));
                ex = std::max(ex, std::fabs(x12[k] / xExact - 1.0));
            }
            const double tol = b["tolerance"].as<double>();
            row({"F0", "N=1 a=" + fmt(a) + " b=" + fmt(bb), "m", "", "", "Eq12-vs-closed-form", "", fmt(em, 17), "", "", "", "", "", ""});
            row({"F0", "N=1 a=" + fmt(a) + " b=" + fmt(bb), "X", "", "", "Eq12-vs-closed-form", "", fmt(ex, 17), "", "", "", "", "", ""});
            run.check_below("F0 m of Eq. (12) vs closed form (max relative)", em, tol);
            run.check_below("F0 X of Eq. (12) vs closed form (max relative)", ex, tol);
        }
        {
            const YAML::Node b = cfg["F0"]["solver"];
            const double gamma = b["gamma"].as<double>(), ka = b["ka"].as<double>(), kb = b["kb"].as<double>();
            const double D = b["D"].as<double>(), tEnd = b["t_end"].as<double>();
            const auto N = b["N"].as<std::size_t>();
            const double h = 1.0 / static_cast<double>(N);
            // X(t_end) from Eq. (12) with the fractional H
            const Model mx{Kind::fractional, 0, Quantity::msd, 0};
            const frac::fit::TalbotGrid grid({tEnd}, M);
            const double X = frac::fit::values(mx, {std::log(ka), std::log(kb), gamma, std::log(D)}, grid)[0];
            const auto variance = [&](const Vec& psi) {
                double m0 = 0.0, m1 = 0.0, m2 = 0.0;
                for (std::size_t i = 0; i < N; ++i) {
                    const double x = (static_cast<double>(i) + 0.5) * h;
                    m0 += h * psi[i];
                    m1 += h * x * psi[i];
                    m2 += h * x * x * psi[i];
                }
                return m2 / m0 - (m1 / m0) * (m1 / m0);
            };
            Vec u0(N);
            const double sd = b["sigma"].as<double>(), x0 = b["center"].as<double>();
            for (std::size_t i = 0; i < N; ++i) {
                const double x = (static_cast<double>(i) + 0.5) * h;
                u0[i] = std::exp(-(x - x0) * (x - x0) / (2.0 * sd * sd));
            }
            const double var0 = variance(u0);
            const auto steps = b["steps"].as<std::vector<long long>>();
            Vec err;
            for (std::size_t k = 0; k < steps.size(); ++k) {
                const auto n = static_cast<std::size_t>(steps[k]);
                frac::Solver s({D, ka, kb, gamma}, {0.0, 1.0}, {0.0, 1.0}, N, tEnd / static_cast<double>(n), n, u0,
                               Vec(N, 0.0));
                const Vec zero(N, 0.0);
                for (std::size_t j = 1; j <= n; ++j) s.step(zero, zero, 0.0, 0.0);
                const Vec v = s.v();
                Vec psi(N);
                for (std::size_t i = 0; i < N; ++i) psi[i] = s.u()[i] + v[i];
                const double dv = variance(psi) - var0;
                err.push_back(std::fabs(dv - X));
                std::string order;
                if (k > 0) {
                    order = fmt(frac::observed_order(err[k - 1], err[k], static_cast<double>(steps[k - 1]),
                                                     static_cast<double>(steps[k])),
                                17);
                }
                row({"F0", "fractional gamma=" + fmt(gamma) + " ka=" + fmt(ka) + " kb=" + fmt(kb) + " D=" + fmt(D),
                     "variance", "", "", "solver-vs-Eq12", "", fmt(err.back(), 17),
                     "steps=" + std::to_string(steps[k]) + ";delta_variance=" + fmt(dv, 17) + ";X=" + fmt(X, 17) +
                         ";order=" + order,
                     "", "", "", "", ""});
            }
            const std::size_t m = steps.size() - 1;
            run.check_order("F0 variance of u+v vs X of Eq. (12): order",
                            frac::observed_order(err[m - 1], err[m], static_cast<double>(steps[m - 1]),
                                                 static_cast<double>(steps[m])),
                            b["expected_order"].as<double>(), b["order_tolerance"].as<double>());
        }

        // ------------------------------------------------------------------ fits
        const YAML::Node B = cfg["bounds"];
        const frac::fit::BoundSet bounds{
            B["log_rate"][0].as<double>(),   B["log_rate"][1].as<double>(),   B["log_D"][0].as<double>(),
            B["log_D"][1].as<double>(),      B["log_k"][0].as<double>(),      B["log_k"][1].as<double>(),
            B["gamma"][0].as<double>(),      B["gamma"][1].as<double>(),      B["log_ka_truncated"][0].as<double>(),
            B["log_ka_truncated"][1].as<double>(), B["nu"][0].as<double>(),   B["nu"][1].as<double>(),
            B["log_bmin"][0].as<double>(),   B["log_bmin"][1].as<double>(),   B["log_bmax"][0].as<double>(),
            B["log_bmax"][1].as<double>()};
        const YAML::Node FS = cfg["fit"];
        frac::fit::Settings settings;
        settings.startsBatch = FS["starts_batch"].as<int>();
        settings.maxStarts = FS["max_starts"].as<int>();
        settings.lmIterations = FS["lm_iterations"].as<int>();
        settings.lawsonIterations = FS["lawson_iterations"].as<int>();
        settings.lawsonLmIterations = FS["lawson_lm_iterations"].as<int>();
        settings.slsqpRepeats = FS["slsqp_repeats"].as<int>();
        settings.slsqpMaxEval = FS["slsqp_max_evaluations"].as<int>();
        settings.lawsonFloor = FS["lawson_floor"].as<double>();
        settings.certifyAbove = FS["certify_above"].as<double>();
        settings.extremeFraction = FS["extreme_fraction"].as<double>();
        settings.fdStep = FS["finite_difference_step"].as<double>();
        settings.slsqpConstraintTol = FS["slsqp_constraint_tolerance"].as<double>();
        settings.slsqpXtolRel = FS["slsqp_xtol_rel"].as<double>();
        settings.slsqpFtolRel = FS["slsqp_ftol_rel"].as<double>();
        settings.slsqpEMax = FS["slsqp_e_max"].as<double>();
        settings.slsqpFdStep = FS["slsqp_finite_difference_step"].as<double>();
        const int bins = FS["truncated_bins"].as<int>();
        const int count = cfg["time_points"].as<int>();

        std::vector<Generator> gens;
        std::vector<Task> tasks;
        std::mt19937_64 master(seed);  // one seed per fit, drawn in a fixed order
        const auto addTasks = [&](std::size_t g, const YAML::Node& block) {
            for (const char* q : {"m", "X"}) {
                const Quantity quantity = std::string(q) == "m" ? Quantity::mobile : Quantity::msd;
                for (const double t0 : block["t0"].as<Vec>()) {
                    for (const double L : block["L"].as<Vec>()) {
                        std::vector<std::string> models = block["models"].as<std::vector<std::string>>();
                        if (block["models_up_to_generator"].as<bool>(false)) {
                            for (int r = 1; r <= gens[g].rates; ++r) models.push_back("rates" + std::to_string(r));
                        }
                        for (const auto& name : models) {
                            tasks.push_back({g, quantity, t0, L, parse_model(name, quantity, bins), master(), {}, {}, {}, {}});
                        }
                    }
                }
            }
        };
        for (const char* id : {"F1", "F2"}) {
            const YAML::Node b = cfg[id];
            for (const double gamma : b["gammas"].as<Vec>()) {
                for (const double ka : b["kas"].as<Vec>()) {
                    Generator g;
                    g.caseId = id;
                    g.label = "fractional gamma=" + fmt(gamma) + " ka=" + fmt(ka) + " kb=" + fmt(b["kb"].as<double>()) +
                              " D=" + fmt(b["D"].as<double>());
                    g.model = {Kind::fractional, 0, Quantity::mobile, 0};
                    g.core = {std::log(ka), std::log(b["kb"].as<double>()), gamma};
                    g.D = b["D"].as<double>();
                    gens.push_back(g);
                    addTasks(gens.size() - 1, b);
                }
            }
        }
        {
            const YAML::Node b = cfg["F3"];
            for (const auto& entry : b["generators"]) {
                Generator g;
                g.caseId = "F3";
                g.label = entry.first.as<std::string>();
                const Vec a = entry.second["a"].as<Vec>(), bb = entry.second["b"].as<Vec>();
                g.rates = static_cast<int>(a.size());
                g.model = {Kind::rates, g.rates, Quantity::mobile, 0};
                for (std::size_t i = 0; i < a.size(); ++i) {
                    g.core.push_back(std::log(a[i]));
                    g.core.push_back(std::log(bb[i]));
                }
                g.D = b["D"].as<double>();
                std::ostringstream s;
                s << g.label << ": a=";
                for (std::size_t i = 0; i < a.size(); ++i) s << (i ? ";" : "") << a[i];
                s << " b=";
                for (std::size_t i = 0; i < bb.size(); ++i) s << (i ? ";" : "") << bb[i];
                g.label = s.str();
                gens.push_back(g);
                addTasks(gens.size() - 1, b);
            }
        }

        // Run the fits in parallel; each fit depends only on its own seed.
        const auto problem_for = [&](const Task& t, const frac::fit::TalbotGrid& grid, const Vec& genValues) {
            frac::fit::Problem P;
            frac::fit::bounds(t.model, bounds, P.lo, P.hi);
            if (t.model.kind == Kind::truncated) P.ordered.push_back({2, 3});
            const Model model = t.model;
            P.residual = [model, &grid, &genValues](const Vec& p) {
                const Vec y = frac::fit::values(model, p, grid);
                Vec r(y.size());
                for (std::size_t k = 0; k < y.size(); ++k) r[k] = y[k] / genValues[k] - 1.0;
                return r;
            };
            return P;
        };
        std::atomic<std::size_t> next{0}, done{0};
        std::mutex printMutex;
        unsigned threads = cfg["threads"].as<unsigned>();
        if (threads == 0) threads = std::max(1u, std::thread::hardware_concurrency());
        run.info("threads", std::to_string(threads));
        const auto worker = [&]() {
            for (std::size_t i = next++; i < tasks.size(); i = next++) {
                Task& t = tasks[i];
                const Generator& g = gens[t.generator];
                const frac::fit::TalbotGrid grid(log_times(t.t0, t.L, count), M);
                Model gm = g.model;
                gm.quantity = t.quantity;
                t.times = grid.times();
                t.gen = frac::fit::values(gm, generator_params(g, t.quantity), grid);
                const frac::fit::Problem P = problem_for(t, grid, t.gen);
                t.result = frac::fit::fit(P, t.seed, settings);
                t.fitted = frac::fit::values(t.model, t.result.p, grid);
                const std::size_t d = ++done;
                if (d % 20 == 0 || d == tasks.size()) {
                    std::lock_guard<std::mutex> lock(printMutex);
                    std::cout << "fits done: " << d << " / " << tasks.size() << std::endl;
                }
            }
        };
        std::vector<std::thread> pool;
        for (unsigned k = 0; k < threads; ++k) pool.emplace_back(worker);
        for (auto& th : pool) th.join();

        // ------------------------------------------------------------------ output and criteria
        const YAML::Node C = cfg["criteria"];
        std::ofstream curves(run.out_dir() / "curvas.csv");
        curves << std::setprecision(17) << "case,generator,quantity,t0,L,model,t,generator_value,model_value\n";
        std::map<std::string, std::map<int, double>> byGroup;  // E of N-rate fits per group
        for (const Task& t : tasks) {
            const Generator& g = gens[t.generator];
            const std::string q = t.quantity == Quantity::mobile ? "m" : "X";
            const auto& R = t.result;
            row({g.caseId, g.label, q, fmt(t.t0), fmt(t.L), t.model.name(), std::to_string(t.model.size()),
                 fmt(R.E, 17), fmt(R.stageE[0], 17), fmt(R.stageE[1], 17), fmt(R.stageE[2], 17), params_text(t.model, R.p), std::to_string(R.alternations), std::to_string(R.required),
                 R.certified ? "certified" : "not certified", std::to_string(R.startsNearBest),
                 std::to_string(R.startsUsed)});
            for (std::size_t k = 0; k < t.times.size(); ++k) {
                curves << g.caseId << ",\"" << g.label << "\"," << q << ',' << t.t0 << ',' << t.L << ',' << t.model.name()
                       << ',' << t.times[k] << ',' << t.gen[k] << ',' << t.fitted[k] << '\n';
            }
            const std::string where = g.caseId + " [" + g.label + "] " + q + " t0=" + fmt(t.t0) + " L=" + fmt(t.L) +
                                      " " + t.model.name();
            if (t.model.kind == Kind::rates) {
                byGroup[g.caseId + " [" + g.label + "] " + q + " t0=" + fmt(t.t0) + " L=" + fmt(t.L)][t.model.rates] = R.E;
                if (t.model.rates <= 3 && R.E > C["certify_above"].as<double>()) {
                    run.check_at_least(where + ": certified (alternations >= free parameters + 1)", R.alternations,
                                       R.required);
                }
                if (g.caseId == "F3" && t.model.rates == g.rates) {
                    const double limit = t.L >= C["self_fit_strict_from_L"].as<double>() ? C["self_fit_strict"].as<double>()
                                                                                         : C["self_fit"].as<double>();
                    run.check_below(where + ": generator fitted by itself", R.E, limit);
                }
            }
            if (g.caseId == "F3" && t.model.kind == Kind::fractional && g.rates == 1 &&
                g.label.rfind(C["gamma_one_generator"].as<std::string>(), 0) == 0) {
                run.check_below(where + ": |gamma - 1|", std::fabs(R.p[2] - 1.0), C["gamma_one_tolerance"].as<double>());
                if (t.L == C["planted_L"].as<double>()) {
                    // Planted error: generator kb (= b) multiplied after the fit; E recomputed.
                    Generator bad = g;
                    bad.core[1] += std::log(C["planted_factor"].as<double>());
                    Model gm = bad.model;
                    gm.quantity = t.quantity;
                    const frac::fit::TalbotGrid grid(t.times, M);
                    const Vec genBad = frac::fit::values(gm, generator_params(bad, t.quantity), grid);
                    double E = 0.0;
                    for (std::size_t k = 0; k < genBad.size(); ++k) E = std::max(E, std::fabs(t.fitted[k] / genBad[k] - 1.0));
                    row({g.caseId, g.label + " with b x " + fmt(C["planted_factor"].as<double>()), q, fmt(t.t0), fmt(t.L),
                         "fractional (planted)", std::to_string(t.model.size()), fmt(E, 17), params_text(t.model, R.p),
                         "", "", "", "", ""});
                    run.check_at_least(where + ": planted kb x 1.01 detected (E recomputed)", E,
                                       C["planted_min_E"].as<double>());
                }
            }
        }
        for (const auto& [group, es] : byGroup) {
            for (const auto& [n, E] : es) {
                const auto it = es.find(n + 1);
                if (it == es.end() || !(E > C["monotone_above"].as<double>())) continue;
                // E(N+1) <= factor E(N), written as factor - E(N+1)/E(N) >= 0
                run.check_at_least(group + ": " + fmt(C["monotone_factor"].as<double>()) + " - E(N=" +
                                       std::to_string(n + 1) + ")/E(N=" + std::to_string(n) + ")",
                                   C["monotone_factor"].as<double>() - it->second / E, 0.0);
            }
        }
        // Permanent test of stage 3 alone (SLSQP), from a point where stages 1-2 stopped short of the optimum.
        {
            const YAML::Node b = cfg["slsqp_test"];
            Generator g;
            g.caseId = "F-SLSQP";
            g.model = {Kind::fractional, 0, Quantity::mobile, 0};
            g.core = {std::log(b["ka"].as<double>()), std::log(b["kb"].as<double>()), b["gamma"].as<double>()};
            g.D = b["D"].as<double>();
            g.label = "fractional gamma=" + fmt(b["gamma"].as<double>()) + " ka=" + fmt(b["ka"].as<double>()) +
                      " kb=" + fmt(b["kb"].as<double>()) + " D=" + fmt(g.D);
            const Quantity quantity = b["quantity"].as<std::string>() == "m" ? Quantity::mobile : Quantity::msd;
            Task t{0, quantity, b["t0"].as<double>(), b["L"].as<double>(),
                   parse_model(b["model"].as<std::string>(), quantity, bins), 0, {}, {}, {}, {}};
            const frac::fit::TalbotGrid grid(log_times(t.t0, t.L, count), M);
            Model gm = g.model;
            gm.quantity = quantity;
            const Vec genValues = frac::fit::values(gm, generator_params(g, quantity), grid);
            const frac::fit::Problem P = problem_for(t, grid, genValues);
            Vec p0;
            for (const double x : b["start"].as<Vec>()) p0.push_back(std::log(x));  // natural values in the YAML
            frac::fit::FitResult R;
            R.p = frac::fit::slsqp_minimax(P, p0, settings);
            R.E = frac::fit::max_abs(P.residual(R.p));
            frac::fit::certify(P, R, settings);
            const double E0 = frac::fit::max_abs(P.residual(p0));
            row({g.caseId, g.label, b["quantity"].as<std::string>(), fmt(t.t0), fmt(t.L), t.model.name() + " (stage 3 only)",
                 std::to_string(t.model.size()), fmt(R.E, 17), "", fmt(E0, 17), fmt(R.E, 17), params_text(t.model, R.p),
                 std::to_string(R.alternations), std::to_string(R.required), R.certified ? "certified" : "not certified",
                 "", ""});
            run.check_below("F-SLSQP stage 3 from the round-1 point: E", R.E, b["max_E"].as<double>());
            run.check_at_least("F-SLSQP stage 3 from the round-1 point: certified (alternations >= free parameters + 1)",
                               R.alternations, R.required);
        }
        run.table({"case", "generator", "quantity", "t0", "L", "model", "n_params", "E", "E_stage1_LM", "E_stage2_Lawson",
                   "E_stage3_SLSQP", "parameters", "alternations",
                   "alternations_required", "certificate", "starts_within_1pct", "starts_used"},
                  table);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_f: " << e.what() << '\n';
        return 2;
    }
}
