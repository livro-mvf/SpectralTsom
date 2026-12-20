// Calls tsom_run (github.com/livro-mvf/tsom v1.0.0, unmodified) with a given initial state and reads its
// profiles; the same protocol as Phase D: run.yaml + initial.csv in, summary.yaml + profile_k.csv out.
#pragma once

#include "fractional/conversion.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace frac::tsom {

namespace fs = std::filesystem;
using Field = std::vector<double>;

// Named columns of a comma-separated file with a header line.
inline std::vector<Field> read_columns(const fs::path& file, const std::vector<std::string>& names) {
    std::ifstream in(file);
    if (!in) throw std::runtime_error("cannot open " + file.string());
    const auto split = [](const std::string& line) {
        std::vector<std::string> cells;
        std::stringstream s(line);
        for (std::string cell; std::getline(s, cell, ',');) cells.push_back(cell);
        return cells;
    };
    std::string line;
    std::getline(in, line);
    const auto header = split(line);
    std::vector<std::size_t> index;
    for (const auto& name : names) {
        const auto it = std::find(header.begin(), header.end(), name);
        if (it == header.end()) throw std::runtime_error("no column '" + name + "' in " + file.string());
        index.push_back(static_cast<std::size_t>(it - header.begin()));
    }
    std::vector<Field> out(names.size());
    while (std::getline(in, line) && !line.empty()) {
        const auto cells = split(line);
        // std::strtod, not std::stod: tsom_run writes subnormal values (e.g. 1e-321), which std::stod refuses
        for (std::size_t k = 0; k < names.size(); ++k) out[k].push_back(std::strtod(cells.at(index[k]).c_str(), nullptr));
    }
    return out;
}

struct Result {
    std::vector<Field> psi, m;  // per snapshot
    std::string petsc;
};

// Step at which tsom_run writes a snapshot: first step with step*dt >= tau - dt/2.
inline long long snapshot_step(double tau, double dt) { return static_cast<long long>(std::ceil(tau / dt - 0.5)); }

// No-flux walls; dt and snapshots in tau.
inline Result run(const std::string& executable, const Conversion& c, double dtauL, std::size_t N, double dt,
                  long long steps, const std::vector<double>& snapshots, const Field& psi0, const Field& v0,
                  const fs::path& dir) {
    fs::create_directories(dir);
    {
        std::ofstream f(dir / "initial.csv");
        f << std::setprecision(17) << "psi,v\n";
        for (std::size_t i = 0; i < N; ++i) f << psi0[i] << ',' << v0[i] << '\n';
    }
    {
        YAML::Emitter e;
        e.SetDoublePrecision(17);
        e << YAML::BeginMap;
        e << YAML::Key << "model" << YAML::Value << YAML::Flow << YAML::BeginMap << YAML::Key << "alpha" << YAML::Value
          << c.alpha << YAML::Key << "rho" << YAML::Value << c.rho << YAML::Key << "theta" << YAML::Value << c.theta
          << YAML::Key << "dtau_l" << YAML::Value << dtauL << YAML::EndMap;
        e << YAML::Key << "N" << YAML::Value << N;
        e << YAML::Key << "dtau" << YAML::Value << dt;
        e << YAML::Key << "steps" << YAML::Value << steps;
        e << YAML::Key << "initial" << YAML::Value << "initial.csv";
        e << YAML::Key << "boundary" << YAML::Value << YAML::BeginMap;  // required by tsom_run v1.0.0
        for (const char* wall : {"west", "east"}) {
            e << YAML::Key << wall << YAML::Value << YAML::Flow << YAML::BeginMap << YAML::Key << "a" << YAML::Value
              << 0.0 << YAML::Key << "b" << YAML::Value << 1.0 << YAML::Key << "gamma" << YAML::Value << 0.0
              << YAML::Key << "gamma_rate" << YAML::Value << 0.0 << YAML::EndMap;
        }
        e << YAML::EndMap;
        e << YAML::Key << "output" << YAML::Value << YAML::BeginMap << YAML::Key << "snapshots" << YAML::Value
          << YAML::Flow << snapshots << YAML::Key << "stride" << YAML::Value << steps << YAML::Key << "matrix"
          << YAML::Value << false << YAML::EndMap;
        e << YAML::EndMap;
        std::ofstream(dir / "run.yaml") << e.c_str() << '\n';
    }
    const fs::path out = dir / "tsom";
    const std::string command = "\"" + executable + "\" \"" + (dir / "run.yaml").string() + "\" \"" + out.string() +
                                "\" > \"" + (dir / "tsom.log").string() + "\" 2>&1";
    if (std::system(command.c_str()) != 0) throw std::runtime_error("tsom_run failed, see " + (dir / "tsom.log").string());

    const YAML::Node summary = YAML::LoadFile((out / "summary.yaml").string());
    if (summary["status"].as<std::string>() != "completed") throw std::runtime_error("tsom_run status not completed");
    Result r;
    r.petsc = summary["petsc"].as<std::string>();
    for (std::size_t k = 0; k < snapshots.size(); ++k) {
        const auto cols = read_columns(out / ("profile_" + std::to_string(k) + ".csv"), {"psi", "m"});
        if (cols[0].size() != N) throw std::runtime_error("profile with wrong number of cells");
        r.psi.push_back(cols[0]);
        r.m.push_back(cols[1]);
    }
    return r;
}

}  // namespace frac::tsom
