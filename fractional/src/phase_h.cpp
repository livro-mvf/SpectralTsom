// Phase H: the map. The test of Phase G (hypothesis_test.hpp, with the bank-mean correction and the
// resampled uncertainty of the power) over generators, H0, L, n and the quantities X and m.
// Economy: no simulation when 10000 dg2 < 0.02 ("indistinguivel"); none for the larger n once the power
// reaches 99.5% ("saturado", power 1). Main result: n80, the number of particles for 80% power,
// interpolated linearly in log n at the first crossing; 6.18/d2 as reference.
// Each (generator, H0, L, quantity) is written to work/progresso.csv when it ends; a rerun with the same
// input resumes from there.
//
//   frac_phase_h <config.yaml> <output_dir>
#include "fractional/phase_h_map.hpp"
#include "fractional/record.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
using namespace frac::ht;

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_h <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_h", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const auto seed = cfg["seed"].as<std::uint64_t>();
        run.seed(std::to_string(seed));
        g_threads = cfg["threads"].as<unsigned>();
        if (g_threads == 0) g_threads = std::max(1u, std::thread::hardware_concurrency());
        run.info("threads", std::to_string(g_threads));
        const MapSetup H = map_setup(cfg);
        const int M = H.M;
        const auto bankSize = H.bankSize;
        const auto chunk = H.chunk;
        const auto times_for = [&](double L) { return H.times(L); };
        const TestSettings& ts = H.ts;
        const double zAlpha = H.zAlpha;
        const auto& Ls = H.Ls;
        const auto& ns = H.ns;
        const auto& quantities = H.quantities;
        const auto& gens = H.gens;

        // ------------------------------------------------------------------ check of the generators
        {
            const YAML::Node v = cfg["generator_check"];
            const Vec times = times_for(v["L"].as<double>());
            const frac::fit::TalbotGrid grid(times, M);
            const double zMax = v["z_max"].as<double>();
            std::ofstream ver(run.out_dir() / "verificacao.csv");
            ver << std::setprecision(17) << "generator,quantity,t,mean,exact,standard_error,z\n";
            for (const auto& e : v["generators"]) {
                const Generator g = parse_generator(e.first.as<std::string>(), e.second);
                const std::string name = generator_label(g);
                const Bank b = simulate(process_of(g.hyp, Obs::X, g.params(Obs::X)), times,
                                        v["particles"].as<std::size_t>(), chunk, seed, "check " + name);
                Vec mean;
                std::vector<Vec> cov;
                moments(b, Obs::Xm, mean, cov);
                const Vec exact = means(g.hyp, Obs::Xm, g.params(Obs::Xm), grid);
                double zx = 0.0, zm = 0.0;
                for (std::size_t k = 0; k < mean.size(); ++k) {
                    const double se = std::sqrt(cov[k][k] / static_cast<double>(b.n));
                    const double z = (mean[k] - exact[k]) / se;
                    double& zz = k < times.size() ? zx : zm;
                    zz = std::max(zz, std::fabs(z));
                    ver << '"' << name << "\"," << (k < times.size() ? "X" : "m") << ',' << times[k % times.size()] << ','
                        << mean[k] << ',' << exact[k] << ',' << se << ',' << z << '\n';
                }
                run.check_below("generator check " + name + ": max |z| of X", zx, zMax);
                run.check_below("generator check " + name + ": max |z| of m", zm, zMax);
                std::cout << "check " << name << ": max|z| X " << zx << ", m " << zm << std::endl;
            }
        }

        // ------------------------------------------------------------------ progress (resume)
        const fs::path work = run.out_dir() / "work";
        fs::create_directories(work);
        const std::string inputText = YAML::Dump(cfg);
        const std::string inputHash = std::to_string(label_hash(inputText));
        std::map<std::string, std::vector<Row>> done;  // key "gen|H0|L|q" -> rows
        {
            std::ifstream h(work / "input_hash.txt");
            std::string old;
            std::getline(h, old);
            if (old == inputHash) {
                std::ifstream p(work / "progresso.csv");
                std::string line;
                while (std::getline(p, line)) {
                    if (line.empty()) continue;
                    const auto c = split(line, '\t');
                    done[c[0]].push_back(Row(c.begin() + 1, c.end()));
                }
            } else {
                std::ofstream(work / "progresso.csv", std::ios::trunc);
                std::ofstream(work / "input_hash.txt") << inputHash << '\n';
            }
        }
        std::ofstream progress(work / "progresso.csv", std::ios::app);
        std::size_t resumed = 0;
        for (const auto& [k, v] : done) resumed += v.size() > 0;
        run.info("blocks_resumed", std::to_string(resumed));

        // ------------------------------------------------------------------ the map
        std::map<std::string, std::vector<Row>> blocks;  // in the order of the loops below
        std::vector<std::string> order;
        std::uint64_t totalPeriods = 0;
        const auto clock0 = std::chrono::steady_clock::now();
        for (const Generator& g : gens) {
            for (const double L : Ls) {
                const Vec times = times_for(L);
                const frac::fit::TalbotGrid grid(times, M);
                const std::string where = "gen " + g.id + " L=" + fmt(L, 6);
                bool needBank = false;
                for (const Hyp& h0 : g.H0)
                    for (const Obs o : quantities)
                        needBank = needBank || !done.count(g.id + "|" + h0.name() + "|" + fmt(L, 6) + "|" + obs_name(o));
                Bank genBank;
                if (needBank) {
                    genBank = simulate(process_of(g.hyp, Obs::X, g.params(Obs::X)), times, bankSize, chunk, seed,
                                       "bank " + where);
                    totalPeriods += genBank.periods;
                }
                for (const Hyp& h0 : g.H0) {
                    for (const Obs o : quantities) {
                        const std::string key = g.id + "|" + h0.name() + "|" + fmt(L, 6) + "|" + obs_name(o);
                        order.push_back(key);
                        if (done.count(key)) {
                            blocks[key] = done[key];
                            continue;
                        }
                        const auto c0 = std::chrono::steady_clock::now();
                        const std::string tag = where + " H0=" + h0.name() + " " + obs_name(o);
                        const Analysis A = analyse(g, h0, o, genBank, times, grid, seed, tag, {true}, ns, ts);
                        totalPeriods += A.periods;
                        const std::vector<Row> rows = rows_of(g, h0, L, o, ns, A, zAlpha);
                        for (const auto& r : rows) {
                            progress << key;
                            for (const auto& c : r) progress << '\t' << c;
                            progress << '\n';
                        }
                        progress.flush();
                        blocks[key] = rows;
                        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
                        std::cout << tag << ": dg2 " << A.dg2 << (A.indistinguishable ? " indistinguivel" : "") << ", powers";
                        for (const auto& r : rows) std::cout << ' ' << (r[5].empty() ? "-" : r[5]);
                        std::cout << " (" << sec << " s)" << std::endl;
                    }
                }
            }
        }
        run.info("particle_periods_drawn_this_run", std::to_string(totalPeriods));
        run.info("compute_time_this_run_s",
                 fmt(std::chrono::duration<double>(std::chrono::steady_clock::now() - clock0).count(), 6));

        // ------------------------------------------------------------------ outputs and criteria
        finish_map(run, cfg, fs::path(argv[1]).parent_path(), order, blocks);
        const int code = run.finish();
        if (code == 0) fs::remove_all(work);  // passed: nothing left to resume
        return code;
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_h: " << e.what() << '\n';
        return 2;
    }
}
