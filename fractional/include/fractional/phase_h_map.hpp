// Phase H: rows of resultado.csv, n80, mapa.csv and the criteria of the map; shared by frac_phase_h and
// frac_phase_h_refine (refined step 2).
#pragma once

#include "fractional/hypothesis_test.hpp"
#include "fractional/record.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace frac::ht {

inline std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::string cell;
    std::istringstream in(s);
    while (std::getline(in, cell, sep)) out.push_back(cell);
    if (!s.empty() && s.back() == sep) out.emplace_back();
    return out;
}

// One row of resultado.csv, as text cells (columns of map_header()).
using Row = std::vector<std::string>;

inline std::vector<std::string> map_header() {
    return {"generator", "H0", "L", "n", "quantity", "power", "power_standard_error", "false_rejections",
            "critical_value", "d2", "predicted_power_14", "theta0", "status", "dg2"};
}

inline std::string block_key(const std::string& gen, const std::string& h0, const std::string& L, const std::string& q) {
    return gen + "|" + h0 + "|" + L + "|" + q;
}

// Rows of one (generator, H0, L, quantity); predicted power from (14).
inline std::vector<Row> rows_of(const Generator& g, const Hyp& h0, double L, Obs o, const std::vector<std::size_t>& ns,
                                const Analysis& A, double zAlpha) {
    std::vector<Row> rows;
    for (std::size_t in = 0; in < ns.size(); ++in) {
        const PointResult& R = A.result[0][in];
        const bool sim = R.status == Status::simulated;
        const bool hasD2 = !A.indistinguishable;
        const double predicted = hasD2 ? normal_cdf(std::sqrt(static_cast<double>(ns[in]) * A.d2) - zAlpha) : 0.0;
        rows.push_back({g.id, h0.name(), fmt(L, 6), std::to_string(ns[in]), obs_name(o),
                        R.status == Status::indistinguishable ? "" : fmt(R.power), sim ? fmt(R.powerSd) : "",
                        sim ? fmt(R.falseRate) : "", sim ? fmt(R.critical) : "", hasD2 ? fmt(A.d2) : "",
                        hasD2 ? fmt(predicted) : "", params_text(h0, o, A.theta0), status_name(R.status), fmt(A.dg2)});
    }
    return rows;
}

// n80: first crossing of the target power, linear in log n; "<n_min", ">n_max" or "indistinguivel".
inline std::string n80_of(const std::vector<Row>& rows, double target) {
    std::vector<double> lp, pw;
    for (const auto& r : rows) {
        if (r[12] == "indistinguivel") return "indistinguivel";
        lp.push_back(std::log(std::stod(r[3])));
        pw.push_back(std::stod(r[5]));
    }
    if (pw[0] >= target) return "<" + rows.front()[3];
    for (std::size_t i = 1; i < pw.size(); ++i) {
        if (pw[i] >= target) {
            const double l = lp[i - 1] + (target - pw[i - 1]) / (pw[i] - pw[i - 1]) * (lp[i] - lp[i - 1]);
            return fmt(std::exp(l), 6);
        }
    }
    return ">" + rows.back()[3];
}

// Settings of the map read from the Phase H configuration.
struct MapSetup {
    int M = 32, count = 20;
    std::size_t bankSize = 0, chunk = 0;
    double tStart = 0.1, zAlpha = 0.0;
    TestSettings ts;
    Vec Ls;
    std::vector<std::size_t> ns;
    std::vector<Obs> quantities;
    std::vector<Generator> gens;
    // count instants, logarithmically spaced over L decades from t_start
    [[nodiscard]] Vec times(double L) const {
        Vec t;
        for (int k = 0; k < count; ++k) t.push_back(tStart * std::pow(10.0, L * k / (count - 1)));
        return t;
    }
};

inline MapSetup map_setup(const YAML::Node& cfg) {
    MapSetup H;
    H.M = cfg["laplace_nodes"].as<int>();
    H.bankSize = cfg["bank_particles"].as<std::size_t>();
    H.chunk = cfg["chunk_particles"].as<std::size_t>();
    H.count = cfg["time_points"].as<int>();
    H.tStart = cfg["t_start"].as<double>();
    const YAML::Node B = cfg["bounds"];
    TestSettings& ts = H.ts;
    ts.bounds = {B["log_rate"][0].as<double>(), B["log_rate"][1].as<double>(), B["log_D"][0].as<double>(),
                 B["log_D"][1].as<double>(),    B["log_k"][0].as<double>(),    B["log_k"][1].as<double>(),
                 B["gamma"][0].as<double>(),    B["gamma"][1].as<double>(),    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    ts.fit.iterations = cfg["fit"]["lm_iterations"].as<int>();
    ts.fit.step = cfg["fit"]["finite_difference_step"].as<double>();
    ts.fit.minGain = cfg["fit"]["lm_min_relative_gain"].as<double>();
    ts.randomStarts = cfg["fit"]["random_starts"].as<int>();
    ts.bankSize = H.bankSize;
    ts.chunk = H.chunk;
    ts.nCal = cfg["calibration_sets"].as<std::size_t>();
    ts.nPow = cfg["power_sets"].as<std::size_t>();
    ts.nFalse = cfg["false_rejection_sets"].as<std::size_t>();
    ts.level = cfg["quantile"].as<double>();
    ts.bootstrap = cfg["power_bootstrap"].as<std::size_t>();
    ts.indistinguishableN = cfg["economy"]["indistinguishable_n"].as<double>();
    ts.indistinguishableBelow = cfg["economy"]["indistinguishable_below"].as<double>();
    ts.saturation = cfg["economy"]["saturation"].as<double>();
    H.zAlpha = cfg["z_alpha"].as<double>();
    H.Ls = cfg["L"].as<Vec>();
    H.ns = cfg["n"].as<std::vector<std::size_t>>();
    for (const auto& q : cfg["quantities"].as<std::vector<std::string>>())
        H.quantities.push_back(q == "X" ? Obs::X : (q == "m" ? Obs::m : Obs::Xm));
    const YAML::Node fg = cfg["fractional_generators"];
    for (const double gamma : fg["gammas"].as<Vec>()) {
        for (const double ka : fg["kas"].as<Vec>()) {
            YAML::Node n;
            n["kind"] = "fractional";
            n["gamma"] = gamma;
            n["ka"] = ka;
            n["kb"] = fg["kb"].as<double>();
            n["D"] = fg["D"].as<double>();
            n["H0"] = fg["H0"];
            H.gens.push_back(parse_generator("g" + fmt(gamma, 6) + "_ka" + fmt(ka, 6), n));
        }
    }
    for (const auto& e : cfg["rate_generators"]) H.gens.push_back(parse_generator(e.first.as<std::string>(), e.second));
    return H;
}

struct GRow {
    double power = 0.0, sd = 0.0;
};

// mapa.csv, the table of resultado.csv and the criteria of Phase H over the blocks, in the given order.
// configDir: directory of the configuration (base of criteria.phase_g_results).
inline void finish_map(frac::Run& run, const YAML::Node& cfg, const std::filesystem::path& configDir,
                       const std::vector<std::string>& order, std::map<std::string, std::vector<Row>>& blocks) {
    const YAML::Node C = cfg["criteria"];
    std::vector<Row> table;
    std::ofstream mapa(run.out_dir() / "mapa.csv");
    mapa << "generator,H0,quantity,L,n80,6.18_over_d2\n";
    double falseSum = 0.0;
    std::size_t falseCount = 0;
    Vec analytic;
    const double target = cfg["n80"]["power"].as<double>(), reference = cfg["n80"]["reference"].as<double>();
    for (const auto& key : order) {
        const auto& rows = blocks[key];
        for (const auto& r : rows) {
            table.push_back(r);
            if (r[12] == "simulado") {
                const double f = std::stod(r[7]);
                falseSum += f;
                ++falseCount;
                const std::string id = key + " n=" + r[3];
                run.check_at_least(id + ": false rejections >= min", f, C["false_min"].as<double>());
                run.check_below(id + ": false rejections <= max", f, C["false_max"].as<double>() + 1e-12);
                if (r[1] == "N=1") analytic.push_back(std::fabs(std::stod(r[5]) - std::stod(r[10])));
            }
        }
        const auto& r0 = rows.front();
        mapa << r0[0] << ',' << r0[1] << ',' << r0[4] << ',' << r0[2] << ',' << n80_of(rows, target) << ','
             << (r0[9].empty() ? "" : fmt(reference / std::stod(r0[9]))) << '\n';
    }
    if (falseCount > 0) {
        const double mean = falseSum / static_cast<double>(falseCount);
        run.check_at_least("mean false rejection rate >= min", mean, C["false_mean_min"].as<double>());
        run.check_below("mean false rejection rate <= max", mean, C["false_mean_max"].as<double>() + 1e-12);
    }
    if (!analytic.empty()) {
        std::sort(analytic.begin(), analytic.end());
        const std::size_t k = analytic.size();
        const double median = k % 2 ? analytic[k / 2] : 0.5 * (analytic[k / 2 - 1] + analytic[k / 2]);
        run.check_below("H0 = N=1: median |power - predicted (14)| over simulated points", median,
                        C["analytic_median_max"].as<double>() + 1e-12);
    }
    // points in common with Phase G
    {
        const std::filesystem::path gfile = configDir / C["phase_g_results"].as<std::string>() / "resultado.csv";
        std::ifstream in(gfile);
        if (!in) throw std::runtime_error("cannot open " + gfile.string());
        std::string line;
        std::getline(in, line);
        const auto head = split(line, ',');
        std::map<std::string, std::size_t> col;
        for (std::size_t k = 0; k < head.size(); ++k) col[head[k]] = k;
        std::map<std::string, GRow> G;
        while (std::getline(in, line)) {
            const auto c = split(line, ',');
            G[c[col["generator"]] + "|" + c[col["H0"]] + "|" + c[col["L"]] + "|" + c[col["quantity"]] + "|" +
              c[col["n"]]] = {std::stod(c[col["power"]]), std::stod(c[col["power_standard_error"]])};
        }
        const double floor = C["phase_g_floor"].as<double>(), factor = C["phase_g_factor"].as<double>();
        std::size_t compared = 0, skipped = 0;
        for (const auto& e : C["phase_g_generators"]) {
            const std::string hid = e.first.as<std::string>(), gid = e.second.as<std::string>();
            for (const auto& r : table) {
                if (r[0] != hid) continue;
                const auto it = G.find(gid + "|" + r[1] + "|" + r[2] + "|" + r[4] + "|" + r[3]);
                if (it == G.end()) continue;
                if (r[12] == "indistinguivel") {
                    ++skipped;
                    continue;
                }
                const double sdH = r[6].empty() ? 0.0 : std::stod(r[6]);
                const double diff = std::fabs(std::stod(r[5]) - it->second.power);
                const double limit = std::max(floor, factor * std::hypot(sdH, it->second.sd));
                // diff <= limit, written as limit - diff >= 0
                run.check_at_least("common with Phase G: " + r[0] + " (G " + gid + ") H0=" + r[1] + " L=" + r[2] + " " +
                                       r[4] + " n=" + r[3] + ": max(" + fmt(floor, 6) + ", " + fmt(factor, 6) +
                                       " combined SD) - |power H - power G|",
                                   limit - diff, 0.0);
                ++compared;
            }
        }
        run.info("phase_g_points_compared", std::to_string(compared));
        run.info("phase_g_points_skipped_indistinguishable", std::to_string(skipped));
    }
    run.table(map_header(), table);
}

}  // namespace frac::ht
