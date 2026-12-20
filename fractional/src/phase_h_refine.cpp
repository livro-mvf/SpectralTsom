// Phase H, refined step 2. With 12 random starts, theta0 (step 2: argmin (mu_H0 - mu_g)' Sg^-1 (mu_H0 - mu_g))
// stopped at a local minimum in some cases, which inflates the power. For every (generator, H0, L, quantity)
// of Phase H, step 2 is done again from
//   the random starts of the configuration (new seed), the recorded theta0, the recorded theta0 of the
//   neighbouring L, and, for H0 = N rates (N >= 2), the new theta0 of N - 1 rates with one more rate
//   (a small, b drawn);
// the smallest minimum is kept. Where dg2 falls by more than redo_drop, the whole case (steps 3 to 7, all n)
// is done again with the new theta0 (the same seed, banks and sets as Phase H), and d2 starts from the same
// starts; its rows replace those of Phase H in resultado.csv and mapa.csv. The other cases stay as they are.
// Step 2 is repeated with another seed of the random starts (criterion of reproducibility). Planted error:
// step 2 with only the 12 original starts must be flagged in the example case.
//
//   frac_phase_h_refine <config.yaml> <output_dir>
#include "fractional/fit_records.hpp"
#include "fractional/phase_h_map.hpp"
#include "fractional/record.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
using namespace frac::ht;

struct Step2 {
    Vec theta0;
    double dg2 = 0.0;
    std::vector<Vec> starts;
};

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_h_refine <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_h_refine", argv[1], argv[2]);
        const YAML::Node& rc = run.config();
        const fs::path base = fs::path(argv[1]).parent_path();
        const fs::path hConfigPath = base / rc["phase_h_config"].as<std::string>();
        const fs::path hResults = base / rc["phase_h_results"].as<std::string>();
        const YAML::Node cfg = YAML::LoadFile(hConfigPath.string());
        run.info("phase_h_config", hConfigPath.lexically_normal().string());
        run.info("phase_h_config_hash", std::to_string(label_hash(YAML::Dump(cfg))));
        run.info("phase_h_results", hResults.lexically_normal().string());
        const auto seed = cfg["seed"].as<std::uint64_t>();  // banks and sets: those of Phase H
        const YAML::Node s2 = rc["step2"];
        const auto startsSeed = s2["starts_seed"].as<std::uint64_t>();
        const auto repeatSeed = s2["repeat_seed"].as<std::uint64_t>();
        run.seed(std::to_string(seed) + " (banks and sets, Phase H); " + std::to_string(startsSeed) + " (starts); " +
                 std::to_string(repeatSeed) + " (starts of the repetition)");
        g_threads = rc["threads"].as<unsigned>();
        if (g_threads == 0) g_threads = std::max(1u, std::thread::hardware_concurrency());
        run.info("threads", std::to_string(g_threads));
        const MapSetup H = map_setup(cfg);
        const int randomCount = s2["random_starts"].as<int>();
        const double addedRate = s2["added_rate_a"].as<double>();
        const double redoDrop = s2["redo_drop"].as<double>();
        const YAML::Node C = rc["criteria"];
        const YAML::Node P = rc["planted"];

        // ------------------------------------------------------------------ recorded Phase H
        std::map<std::string, std::vector<Row>> blocks;
        std::vector<std::string> order;
        {
            std::ifstream in(hResults / "resultado.csv");
            if (!in) throw std::runtime_error("cannot open " + (hResults / "resultado.csv").string());
            std::string line;
            std::getline(in, line);
            if (split(line, ',') != map_header()) throw std::runtime_error("unexpected header of Phase H resultado.csv");
            while (std::getline(in, line)) {
                if (line.empty()) continue;
                const Row r = split(line, ',');
                const std::string key = block_key(r[0], r[1], r[2], r[4]);
                if (!blocks.count(key)) order.push_back(key);
                blocks[key].push_back(r);
            }
        }
        const std::map<std::string, std::vector<Row>> recorded = blocks;
        run.info("phase_h_cases", std::to_string(order.size()));
        const auto recordedTheta = [&](const std::string& key, const Hyp& h, Obs o) {
            const auto m = h.model(o == Obs::m ? frac::fit::Quantity::mobile : frac::fit::Quantity::msd);
            return frac::fit::params_from_text(m, recorded.at(key).front()[11]);
        };
        const auto recordedDg2 = [&](const std::string& key) { return std::stod(recorded.at(key).front()[13]); };

        // ------------------------------------------------------------------ step 2 again, case by case
        std::map<std::string, Step2> main, repeat;
        std::map<std::string, double> d2Before, d2After;
        std::vector<std::string> redone;
        std::ofstream p2(run.out_dir() / "passo2.csv");
        p2 << std::setprecision(17) << "generator,H0,L,quantity,dg2_phase_h,dg2,dg2_repeat,relative_difference,theta0,redone\n";
        double plantedDg2 = -1.0, plantedRecorded = -1.0, plantedNew = -1.0;
        std::size_t redoneSimulatedPoints = 0;
        double redoneFalseSum = 0.0;
        const auto clock0 = std::chrono::steady_clock::now();
        for (const Generator& g : H.gens) {
            for (std::size_t iL = 0; iL < H.Ls.size(); ++iL) {
                const double L = H.Ls[iL];
                const Vec times = H.times(L);
                const frac::fit::TalbotGrid grid(times, H.M);
                const std::string where = "gen " + g.id + " L=" + fmt(L, 6);
                const Bank genBank = simulate(process_of(g.hyp, Obs::X, g.params(Obs::X)), times, H.bankSize, H.chunk, seed,
                                              "bank " + where);
                for (const Obs o : H.quantities) {
                    Vec genMean;
                    std::vector<Vec> Sg;
                    moments(genBank, o, genMean, Sg);
                    const auto Lg = cholesky(Sg);
                    const Vec mug = means(g.hyp, o, g.params(o), grid);
                    for (const Hyp& h0 : g.H0) {
                        const std::string key = block_key(g.id, h0.name(), fmt(L, 6), obs_name(o));
                        const std::string tag = where + " H0=" + h0.name() + " " + obs_name(o);
                        const auto search = [&](std::uint64_t startSeed, std::map<std::string, Step2>& out) {
                            Step2 S;
                            S.starts.push_back(recordedTheta(key, h0, o));
                            for (const std::size_t jL : {iL - 1, iL + 1}) {  // iL - 1 wraps to a large value at iL = 0
                                if (jL >= H.Ls.size()) continue;
                                const std::string nk = block_key(g.id, h0.name(), fmt(H.Ls[jL], 6), obs_name(o));
                                if (recorded.count(nk)) S.starts.push_back(recordedTheta(nk, h0, o));
                            }
                            Random r(frac::particles::derive_seed(startSeed, label_hash("step 2 " + tag), 0));
                            for (const auto& p : random_starts(h0, o, H.ts.bounds, randomCount, r)) S.starts.push_back(p);
                            if (h0.kind == frac::fit::Kind::rates && h0.rates >= 2) {
                                const Hyp lower{frac::fit::Kind::rates, h0.rates - 1};
                                const Vec& q = out.at(block_key(g.id, lower.name(), fmt(L, 6), obs_name(o))).theta0;
                                const auto core = static_cast<std::ptrdiff_t>(2 * lower.rates);
                                Vec p(q.begin(), q.begin() + core);
                                p.push_back(std::log(addedRate));
                                p.push_back(H.ts.bounds.rateLo + (H.ts.bounds.rateHi - H.ts.bounds.rateLo) * r.open_unit());
                                p.insert(p.end(), q.begin() + core, q.end());  // ln D for X
                                S.starts.push_back(p);
                            }
                            std::tie(S.theta0, S.dg2) =
                                fit_quadratic_parallel(h0, o, grid, mug, Lg, 1.0, S.starts, H.ts.bounds, H.ts.fit);
                            out[key] = S;
                        };
                        search(startsSeed, main);
                        search(repeatSeed, repeat);
                        const double before = recordedDg2(key), after = main[key].dg2, again = repeat[key].dg2;
                        const double rel = std::fabs(after - again) / std::min(after, again);
                        if (after > C["repeat_min_dg2"].as<double>())
                            run.check_below(key + ": step 2 repeated with another seed of the starts, relative difference of dg2",
                                            rel, C["repeat_max_relative_difference"].as<double>() + 1e-12);
                        // planted error: step 2 with only the 12 original starts of Phase H
                        if (g.id == P["generator"].as<std::string>() && h0.name() == P["H0"].as<std::string>() &&
                            fmt(L, 6) == fmt(P["L"].as<double>(), 6) && obs_name(o) == P["quantity"].as<std::string>()) {
                            Random r(frac::particles::derive_seed(seed, label_hash("starts " + tag), 0));
                            plantedDg2 = fit_quadratic(h0, o, grid, mug, Lg, 1.0,
                                                       random_starts(h0, o, H.ts.bounds, H.ts.randomStarts, r), H.ts.bounds,
                                                       H.ts.fit)
                                             .second;
                            plantedRecorded = before;
                            plantedNew = after;
                        }
                        const bool redo = after < (1.0 - redoDrop) * before;
                        p2 << g.id << ',' << h0.name() << ',' << fmt(L, 6) << ',' << obs_name(o) << ',' << before << ','
                           << after << ',' << again << ',' << rel << ",\"" << params_text(h0, o, main[key].theta0) << "\","
                           << (redo ? "yes" : "no") << '\n';
                        if (!redo) continue;
                        // steps 2 to 7 again: the same tag, seed and banks as Phase H; step 2 from the same starts
                        const auto c0 = std::chrono::steady_clock::now();
                        const Analysis A =
                            analyse(g, h0, o, genBank, times, grid, seed, tag, {true}, H.ns, H.ts, &main[key].starts);
                        run.check_below(key + ": dg2 of the redone case equals that of the refined step 2 (relative)",
                                        std::fabs(A.dg2 - after) / after, 1e-12);
                        blocks[key] = rows_of(g, h0, L, o, H.ns, A, H.zAlpha);
                        redone.push_back(key);
                        const auto& old = recorded.at(key).front();
                        d2Before[key] = old[9].empty() ? -1.0 : std::stod(old[9]);
                        d2After[key] = A.indistinguishable ? -1.0 : A.d2;
                        for (const auto& row : blocks[key])
                            if (row[12] == "simulado") {
                                redoneFalseSum += std::stod(row[7]);
                                ++redoneSimulatedPoints;
                            }
                        std::cout << tag << ": dg2 " << before << " -> " << after << " (repeat " << again << "), powers";
                        for (const auto& row : blocks[key]) std::cout << ' ' << (row[5].empty() ? "-" : row[5]);
                        std::cout << " ("
                                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count() << " s)"
                                  << std::endl;
                    }
                    // dg2 of N + 1 rates <= nested_max_ratio dg2 of N rates
                    for (const Hyp& h0 : g.H0) {
                        if (h0.kind != frac::fit::Kind::rates || h0.rates < 2) continue;
                        const Hyp lower{frac::fit::Kind::rates, h0.rates - 1};
                        const std::string lk = block_key(g.id, lower.name(), fmt(L, 6), obs_name(o));
                        if (!main.count(lk)) continue;
                        const std::string key = block_key(g.id, h0.name(), fmt(L, 6), obs_name(o));
                        const double upper = main[key].dg2, below = main[lk].dg2;
                        if (upper > C["nested_min_dg2"].as<double>())
                            run.check_below(key + ": dg2 / dg2 of " + lower.name(), upper / below,
                                            C["nested_max_ratio"].as<double>() + 1e-15);
                    }
                }
                std::cout << where << " done ("
                          << std::chrono::duration<double>(std::chrono::steady_clock::now() - clock0).count() << " s)"
                          << std::endl;
            }
        }
        run.info("compute_time_this_run_s",
                 fmt(std::chrono::duration<double>(std::chrono::steady_clock::now() - clock0).count(), 6));
        run.info("cases_redone", std::to_string(redone.size()));

        // planted error
        if (plantedDg2 < 0.0) throw std::runtime_error("planted case not found");
        run.info("planted_dg2_12_starts", fmt(plantedDg2));
        run.check_below("planted: step 2 with the 12 original starts reproduces the dg2 of Phase H (relative)",
                        std::fabs(plantedDg2 - plantedRecorded) / plantedRecorded, 1e-9);
        // flagged: refined dg2 < (1 - redo_drop) dg2 of the 12 starts, written as (1 - redo_drop) dg2_12 - dg2 > 0
        run.check_at_least("planted: example case flagged by the refined step 2, (1 - redo_drop) dg2(12 starts) - dg2",
                           (1.0 - redoDrop) * plantedDg2 - plantedNew, 1e-300);

        // criteria of Phase H over the redone cases (false rejections per point inside finish_map)
        if (redoneSimulatedPoints > 0) {
            const double mean = redoneFalseSum / static_cast<double>(redoneSimulatedPoints);
            run.check_at_least("redone cases: mean false rejection rate >= min", mean, cfg["criteria"]["false_mean_min"].as<double>());
            run.check_below("redone cases: mean false rejection rate <= max", mean,
                            cfg["criteria"]["false_mean_max"].as<double>() + 1e-12);
        }

        // list of the redone cases
        {
            const double target = cfg["n80"]["power"].as<double>();
            std::ofstream f(run.out_dir() / "refeitos.csv");
            f << std::setprecision(17) << "generator,H0,L,quantity,dg2_before,dg2_after,d2_before,d2_after,n80_before,n80_after\n";
            for (const auto& key : redone) {
                const auto& r0 = blocks[key].front();
                const auto cell = [](double x) { return x < 0.0 ? std::string() : fmt(x); };
                f << r0[0] << ',' << r0[1] << ',' << r0[2] << ',' << r0[4] << ',' << fmt(recordedDg2(key)) << ','
                  << fmt(main[key].dg2) << ',' << cell(d2Before[key]) << ',' << cell(d2After[key]) << ','
                  << n80_of(recorded.at(key), target) << ',' << n80_of(blocks[key], target) << '\n';
            }
        }
        // resultado.csv, mapa.csv and the criteria of Phase H over the whole map
        finish_map(run, cfg, hConfigPath.parent_path(), order, blocks);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_h_refine: " << e.what() << '\n';
        return 2;
    }
}
