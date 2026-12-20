// Phase G: pilot with noise. The only noise is the finite number of particles (particles.hpp);
// there is no measurement error. Quantities: X = mean of x^2, m = fraction of mobile particles,
// and both together (Xm). Means of the models from Eq. (12) (fit.hpp).
//   G0  generator check: means of many particles against (12); planted error kb^(-1) in (13)
//   test, for each generator, H0, L and quantity:
//     Sg from a bank of the generator; theta0 = argmin (mu_H0 - mu_g)' Sg^-1 (mu_H0 - mu_g);
//     bank of H0 at theta0 -> S0, the weight of every later fit;
//     Q(model) = min n (mu - y)' S0^-1 (mu - y), T = Q(H0) - Q(H1); critical value = 95% quantile of T
//     on sets drawn from the H0 bank; power on sets from the generator bank; false rejections on
//     other sets from the H0 bank.
//   (14) d2 = min over H0 of (mu_H0 - mu_g)' S0^-1 (mu_H0 - mu_g); predicted power = Phi(sqrt(n d2) - 1.645)
//
//   frac_phase_g <config.yaml> <output_dir>
#include "fractional/hypothesis_test.hpp"
#include "fractional/record.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

using namespace frac::ht;

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_g <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_g", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const auto seed = cfg["seed"].as<std::uint64_t>();
        run.seed(std::to_string(seed));
        g_threads = cfg["threads"].as<unsigned>();
        if (g_threads == 0) g_threads = std::max(1u, std::thread::hardware_concurrency());
        run.info("threads", std::to_string(g_threads));
        const int M = cfg["laplace_nodes"].as<int>();
        const auto bankSize = cfg["bank_particles"].as<std::size_t>();
        const auto chunk = cfg["chunk_particles"].as<std::size_t>();
        const int count = cfg["time_points"].as<int>();
        const double tStart = cfg["t_start"].as<double>();
        const auto times_for = [&](double L) {
            Vec t;
            for (int k = 0; k < count; ++k) t.push_back(tStart * std::pow(10.0, L * k / (count - 1)));
            return t;
        };
        const YAML::Node B = cfg["bounds"];
        const frac::fit::BoundSet bounds{
            B["log_rate"][0].as<double>(), B["log_rate"][1].as<double>(), B["log_D"][0].as<double>(),
            B["log_D"][1].as<double>(),    B["log_k"][0].as<double>(),    B["log_k"][1].as<double>(),
            B["gamma"][0].as<double>(),    B["gamma"][1].as<double>(),    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        FitSettings fs;
        fs.iterations = cfg["fit"]["lm_iterations"].as<int>();
        fs.step = cfg["fit"]["finite_difference_step"].as<double>();
        fs.minGain = cfg["fit"]["lm_min_relative_gain"].as<double>();
        const int randomStarts = cfg["fit"]["random_starts"].as<int>();

        std::vector<Generator> gens;
        for (const auto& e : cfg["generators"]) gens.push_back(parse_generator(e.first.as<std::string>(), e.second));

        // ------------------------------------------------------------------ G0
        {
            const YAML::Node g0 = cfg["G0"];
            const Vec times = times_for(g0["L"].as<double>());
            const frac::fit::TalbotGrid grid(times, M);
            const double zMax = g0["z_max"].as<double>();
            std::ofstream ver(run.out_dir() / "verificacao.csv");
            ver << std::setprecision(17) << "generator,quantity,t,mean,exact,standard_error,z\n";
            std::vector<std::pair<std::string, Generator>> list;
            for (const auto& g : gens) list.push_back({generator_label(g), g});
            for (const auto& e : g0["extra"]) {
                const Generator g = parse_generator(e.first.as<std::string>(), e.second);
                list.push_back({generator_label(g), g});
            }
            const std::string plantedId = g0["planted"]["generator"].as<std::string>();
            for (int planted = 0; planted < 2; ++planted) {
                for (const auto& [label, g] : list) {
                    if (planted && g.id != plantedId) continue;
                    Process proc = process_of(g.hyp, Obs::X, g.params(Obs::X));
                    proc.plantedKbExponent = planted == 1;
                    const std::string name = planted ? label + " [planted kb^(-1)]" : label;
                    const Bank b = simulate(proc, times, g0["particles"].as<std::size_t>(), chunk, seed, "G0 " + name);
                    Vec mean;
                    std::vector<Vec> cov;
                    moments(b, Obs::Xm, mean, cov);
                    const Vec exact = means(g.hyp, Obs::Xm, g.params(Obs::Xm), grid);
                    double zx = 0.0, zm = 0.0;
                    for (std::size_t k = 0; k < mean.size(); ++k) {
                        const double se = std::sqrt(cov[k][k] / static_cast<double>(b.n));
                        const double z = (mean[k] - exact[k]) / se;
                        (k < times.size() ? zx : zm) = std::max(k < times.size() ? zx : zm, std::fabs(z));
                        ver << '"' << name << "\"," << (k < times.size() ? "X" : "m") << ',' << times[k % times.size()]
                            << ',' << mean[k] << ',' << exact[k] << ',' << se << ',' << z << '\n';
                    }
                    if (planted) {
                        run.check_at_least("G0 " + name + ": planted error detected, max |z| over X and m",
                                           std::max(zx, zm), zMax);
                    } else {
                        run.check_below("G0 " + name + ": max |z| of X", zx, zMax);
                        run.check_below("G0 " + name + ": max |z| of m", zm, zMax);
                    }
                    std::cout << "G0 " << name << ": max|z| X " << zx << ", m " << zm << std::endl;
                }
            }
        }

        // ------------------------------------------------------------------ tests
        const auto Ls = cfg["L"].as<Vec>();
        const auto ns = cfg["n"].as<std::vector<std::size_t>>();
        std::vector<Obs> quantities;
        for (const auto& q : cfg["quantities"].as<std::vector<std::string>>())
            quantities.push_back(q == "X" ? Obs::X : (q == "m" ? Obs::m : Obs::Xm));
        const auto nCal = cfg["calibration_sets"].as<std::size_t>();
        const auto nPow = cfg["power_sets"].as<std::size_t>();
        const auto nFalse = cfg["false_rejection_sets"].as<std::size_t>();
        const double level = cfg["quantile"].as<double>();
        const double zAlpha = cfg["z_alpha"].as<double>();
        const YAML::Node C = cfg["criteria"];

        TestSettings ts;
        ts.bounds = bounds;
        ts.fit = fs;
        ts.randomStarts = randomStarts;
        ts.bankSize = bankSize;
        ts.chunk = chunk;
        ts.nCal = nCal;
        ts.nPow = nPow;
        ts.nFalse = nFalse;
        ts.level = level;
        ts.bootstrap = cfg["power_bootstrap"].as<std::size_t>();
        const bool correction = cfg["bank_mean_correction"].as<bool>();
        run.info("bank_mean_correction", correction ? "true" : "false");

        std::vector<std::vector<std::string>> table;
        double falseSum = 0.0;
        std::size_t falseCount = 0;
        std::uint64_t totalPeriods = 0;
        for (const Generator& g : gens) {
            for (const double L : Ls) {
                const Vec times = times_for(L);
                const frac::fit::TalbotGrid grid(times, M);
                const std::string where = "gen " + g.id + " L=" + fmt(L, 6);
                const Bank genBank = simulate(process_of(g.hyp, Obs::X, g.params(Obs::X)), times, bankSize, chunk, seed,
                                              "bank " + where);
                totalPeriods += genBank.periods;
                for (const Hyp& h0 : g.H0) {
                    for (const Obs o : quantities) {
                        const std::string tag = where + " H0=" + h0.name() + " " + obs_name(o);
                        const Analysis A = analyse(g, h0, o, genBank, times, grid, seed, tag, {correction}, ns, ts);
                        totalPeriods += A.periods;
                        std::cout << tag << ": theta0 " << params_text(h0, o, A.theta0) << ", d2 " << A.d2 << std::endl;
                        for (std::size_t in = 0; in < ns.size(); ++in) {
                            const std::size_t n = ns[in];
                            const PointResult& R = A.result[0][in];
                            const std::string id = tag + " n=" + std::to_string(n);
                            const double predicted = normal_cdf(std::sqrt(static_cast<double>(n) * A.d2) - zAlpha);
                            falseSum += R.falseRate;
                            ++falseCount;
                            table.push_back({g.id, h0.name(), fmt(L, 6), std::to_string(n), obs_name(o), fmt(R.power),
                                             fmt(R.powerSd), fmt(R.falseRate), fmt(R.critical), fmt(A.d2), fmt(predicted),
                                             params_text(h0, o, A.theta0)});
                            std::cout << id << ": power " << R.power << " +/- " << R.powerSd << ", false " << R.falseRate
                                      << ", predicted " << predicted << std::endl;
                            run.check_at_least(id + ": false rejections >= min", R.falseRate, C["false_min"].as<double>());
                            run.check_below(id + ": false rejections <= max", R.falseRate,
                                            C["false_max"].as<double>() + 1e-12);
                            if (g.id == C["analytic_generator"].as<std::string>() &&
                                h0.name() == parse_hyp(C["analytic_H0"].as<std::string>()).name()) {
                                run.check_below(id + ": |power - predicted (14)|", std::fabs(R.power - predicted),
                                                C["analytic_tolerance"].as<double>() + 1e-12);
                            }
                            if (g.id == C["nested_generator"].as<std::string>() &&
                                h0.name() == parse_hyp(C["nested_H0"].as<std::string>()).name()) {
                                run.check_below(id + ": power (H0 contains the generator)", R.power,
                                                C["nested_max_power"].as<double>() + 1e-12);
                            }
                        }
                    }
                }
            }
        }

        // ------------------------------------------------------------------ G1
        // One point with several seeds: with the correction every power within max_spread of their mean;
        // planted error (no correction): at least one power farther than max_spread from the mean.
        {
            const YAML::Node g1 = cfg["G1"];
            const std::string gid = g1["generator"].as<std::string>();
            const auto git = std::find_if(gens.begin(), gens.end(), [&](const Generator& x) { return x.id == gid; });
            if (git == gens.end()) throw std::invalid_argument("G1: unknown generator " + gid);
            const Hyp h0 = parse_hyp(g1["H0"].as<std::string>());
            const double L = g1["L"].as<double>();
            const std::string q = g1["quantity"].as<std::string>();
            const Obs o = q == "X" ? Obs::X : (q == "m" ? Obs::m : Obs::Xm);
            const std::vector<std::size_t> n1{g1["n"].as<std::size_t>()};
            const double spread = g1["max_spread"].as<double>();
            const Vec times = times_for(L);
            const frac::fit::TalbotGrid grid(times, M);
            const std::string where = "gen " + gid + " L=" + fmt(L, 6);
            const std::string tag = where + " H0=" + h0.name() + " " + obs_name(o);
            Vec withC, withoutC;
            for (const auto s : g1["seeds"].as<std::vector<std::uint64_t>>()) {
                const Bank genBank = simulate(process_of(git->hyp, Obs::X, git->params(Obs::X)), times, bankSize, chunk, s,
                                              "bank " + where);
                const Analysis A = analyse(*git, h0, o, genBank, times, grid, s, tag, {true, false}, n1, ts);
                withC.push_back(A.result[0][0].power);
                withoutC.push_back(A.result[1][0].power);
                const double predicted = normal_cdf(std::sqrt(static_cast<double>(n1[0]) * A.d2) - zAlpha);
                for (int mode = 0; mode < 2; ++mode) {
                    const PointResult& R = A.result[static_cast<std::size_t>(mode)][0];
                    table.push_back({"G1 " + gid + " seed=" + std::to_string(s) + (mode ? " uncorrected (planted)" : ""),
                                     h0.name(), fmt(L, 6), std::to_string(n1[0]), obs_name(o), fmt(R.power), fmt(R.powerSd),
                                     fmt(R.falseRate), fmt(R.critical), fmt(A.d2), fmt(predicted),
                                     params_text(h0, o, A.theta0)});
                }
                std::cout << "G1 seed " << s << ": power " << withC.back() << " (uncorrected " << withoutC.back() << ")"
                          << std::endl;
            }
            const auto maxDev = [](const Vec& v) {
                double m = 0.0, d = 0.0;
                for (const double x : v) m += x;
                m /= static_cast<double>(v.size());
                for (const double x : v) d = std::max(d, std::fabs(x - m));
                return d;
            };
            run.check_below("G1 " + tag + " n=" + std::to_string(n1[0]) + ": max |power - mean of seeds|, corrected",
                            maxDev(withC), spread + 1e-12);
            run.check_at_least("G1 " + tag + " n=" + std::to_string(n1[0]) +
                                   ": planted (no correction) max |power - mean of seeds| > " + fmt(spread, 6),
                               maxDev(withoutC), spread + 1e-12);
        }
        const double falseMean = falseSum / static_cast<double>(falseCount);
        run.check_at_least("mean false rejection rate >= min", falseMean, C["false_mean_min"].as<double>());
        run.check_below("mean false rejection rate <= max", falseMean, C["false_mean_max"].as<double>() + 1e-12);
        run.info("particle_periods_drawn", std::to_string(totalPeriods));
        run.table({"generator", "H0", "L", "n", "quantity", "power", "power_standard_error", "false_rejections",
                   "critical_value", "d2", "predicted_power_14", "theta0"},
                  table);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_g: " << e.what() << '\n';
        return 2;
    }
}
