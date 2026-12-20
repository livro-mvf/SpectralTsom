// Phase D: TSOM (tsom_run of github.com/livro-mvf/tsom, commit a74b50d, unmodified) against the
// fractional model with gamma = 1, from the same lattice constants and the same initial pulse.
//
// Conversion from (sigma, phi, theta, dtau_l):
//   alpha = sigma (1 - phi), rho = sigma phi, C = 1 - sigma theta (1 - theta), D = 1 - alpha C,
//   Lambda = sigma C / dtau_l, R = alpha (1 - theta),
//   ka = Lambda (1 - phi/D), kb = Lambda phi/D,  u = M/D, v = Psi - M/D.
// Initial state: TSOM with V_0 = R Psi_0; fractional with u_0 = Psi_0, v_0 = 0.
//
//   frac_phase_d <config.yaml> <output_dir>
#include "fractional/conversion.hpp"
#include "fractional/record.hpp"
#include "fractional/solver.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef FRAC_TSOM_RUN
#error "FRAC_TSOM_RUN (path of tsom_run) must be defined"
#endif
#ifndef FRAC_TSOM_COMMIT
#error "FRAC_TSOM_COMMIT must be defined"
#endif

namespace {

namespace fs = std::filesystem;
using Field = std::vector<double>;

using frac::Conversion;
using frac::Refused;
using frac::convert;

// Named columns of a comma-separated file with a header line.
std::vector<Field> read_columns(const fs::path& file, const std::vector<std::string>& names) {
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
        for (std::size_t k = 0; k < names.size(); ++k) out[k].push_back(std::stod(cells.at(index[k])));
    }
    return out;
}

struct TsomResult {
    std::vector<Field> psi, m;  // per snapshot
    std::string petsc;
};

// Writes initial.csv (17 digits) and run.yaml, calls tsom_run, reads the profiles.
TsomResult run_tsom(const Conversion& c, double dtauL, std::size_t N, double dt, long long steps,
                    const std::vector<double>& snapshots, const Field& psi0, const Field& v0, const fs::path& dir) {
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
    const std::string command = std::string("\"") + FRAC_TSOM_RUN + "\" \"" + (dir / "run.yaml").string() + "\" \"" +
                                out.string() + "\" > \"" + (dir / "tsom.log").string() + "\" 2>&1";
    if (std::system(command.c_str()) != 0) throw std::runtime_error("tsom_run failed, see " + (dir / "tsom.log").string());

    const YAML::Node summary = YAML::LoadFile((out / "summary.yaml").string());
    if (summary["status"].as<std::string>() != "completed") throw std::runtime_error("tsom_run status not completed");
    TsomResult r;
    r.petsc = summary["petsc"].as<std::string>();
    for (std::size_t k = 0; k < snapshots.size(); ++k) {
        const auto cols = read_columns(out / ("profile_" + std::to_string(k) + ".csv"), {"psi", "m"});
        if (cols[0].size() != N) throw std::runtime_error("profile with wrong number of cells");
        r.psi.push_back(cols[0]);
        r.m.push_back(cols[1]);
    }
    return r;
}

// Step at which tsom_run writes a snapshot: first step with step*dt >= tau - dt/2.
long long snapshot_step(double tau, double dt) {
    return static_cast<long long>(std::ceil(tau / dt - 0.5));
}

struct FractionalResult {
    std::vector<Field> u, v;  // per snapshot
};

FractionalResult run_fractional(const Conversion& c, std::size_t N, double dt, long long steps,
                                const std::vector<double>& snapshots, const Field& psi0) {
    const frac::Wall noFlux{0.0, 1.0};
    frac::Solver solver({c.D, c.ka, c.kb, 1.0}, noFlux, noFlux, N, dt, static_cast<std::size_t>(steps), psi0,
                        Field(N, 0.0));
    const Field zero(N, 0.0);
    FractionalResult r;
    std::size_t next = 0;
    for (long long n = 1; n <= steps; ++n) {
        solver.step(zero, zero, 0.0, 0.0);
        while (next < snapshots.size() && snapshot_step(snapshots[next], dt) == n) {
            r.u.push_back(solver.u());
            r.v.push_back(solver.v());
            ++next;
        }
    }
    if (next != snapshots.size()) throw std::runtime_error("snapshot beyond the last step");
    return r;
}

double max_abs_diff(const Field& a, const Field& b) {
    double d = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::fabs(a[i] - b[i]));
    return d;
}

std::string fmt(double x) {
    std::ostringstream s;
    s << x;
    return s.str();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_d <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_d", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const double dtauL = cfg["dtau_l"].as<double>();
        const auto N = cfg["N"].as<std::size_t>();
        const auto dts = cfg["dtau"].as<std::vector<double>>();
        const double tauEnd = cfg["tau_end"].as<double>();
        const auto snapshots = cfg["snapshots"].as<std::vector<double>>();
        const double tol = cfg["tolerance"].as<double>();
        const fs::path work = fs::path(argv[2]) / "work";
        run.info("tsom_commit", FRAC_TSOM_COMMIT);
        run.info("tsom_run", FRAC_TSOM_RUN);

        // Gaussian pulse at the cell centres, scaled to discrete mass h sum Psi_0 = mass.
        const double h = 1.0 / static_cast<double>(N);
        const double x0 = cfg["pulse"]["center"].as<double>(), sd = cfg["pulse"]["sigma"].as<double>();
        Field psi0(N);
        double mass = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            const double x = (static_cast<double>(i) + 0.5) * h;
            psi0[i] = std::exp(-(x - x0) * (x - x0) / (2.0 * sd * sd));
            mass += h * psi0[i];
        }
        for (double& p : psi0) p *= cfg["pulse"]["mass"].as<double>() / mass;

        std::string petsc;
        // TSOM psi per case and dt, for the comparison between cases.
        std::map<std::string, std::vector<std::vector<Field>>> psiOf;
        const auto plantedDetect = cfg["planted_V0_zero"]["detect"].as<std::vector<std::string>>();
        const auto plantedSame = cfg["planted_V0_zero"]["unchanged"].as<std::vector<std::string>>();
        const auto inList = [](const std::vector<std::string>& l, const std::string& s) {
            return std::find(l.begin(), l.end(), s) != l.end();
        };

        for (const auto& entry : cfg["cases"]) {
            const std::string id = entry.first.as<std::string>();
            const YAML::Node cs = entry.second;
            const bool expectRefusal = cs["expect_refusal"].as<bool>(false);
            Conversion c{};
            try {
                c = convert(cs["sigma"].as<double>(), cs["phi"].as<double>(), cs["theta"].as<double>(), dtauL);
            } catch (const Refused& e) {
                std::cout << id << " refused: " << e.what() << '\n';
                run.add({.case_id = id, .study = "conversion", .model = "TSOM-to-fractional", .quantity = "refused",
                         .value = 1.0});
                if (!expectRefusal) throw std::runtime_error(id + ": " + e.what());
                run.check_at_least(id + " refused (ka < 0)", 1.0, 1.0);
                continue;
            }
            if (expectRefusal) {
                run.add({.case_id = id, .study = "conversion", .model = "TSOM-to-fractional", .quantity = "refused",
                         .value = 0.0});
                run.check_at_least(id + " refused (ka < 0)", 0.0, 1.0);
                continue;
            }
            for (const auto& [q, value] : {std::pair{"alpha", c.alpha}, {"rho", c.rho}, {"C", c.C}, {"D", c.D},
                                           {"Lambda", c.Lambda}, {"R", c.R}, {"ka", c.ka}, {"kb", c.kb}}) {
                run.add({.case_id = id, .study = "conversion", .model = "TSOM-to-fractional", .gamma = 1.0, .D = c.D,
                         .ka = c.ka, .kb = c.kb, .quantity = q, .value = value});
            }

            for (const double dt : dts) {
                const long long steps = std::llround(tauEnd / dt);
                const std::string tag = id + "_dtau" + fmt(dt);
                Field v0(N);
                for (std::size_t i = 0; i < N; ++i) v0[i] = c.R * psi0[i];  // V_0 = R Psi_0
                const TsomResult ts = run_tsom(c, dtauL, N, dt, steps, snapshots, psi0, v0, work / tag);
                if (!petsc.empty() && petsc != ts.petsc) throw std::runtime_error("PETSc version changed between runs");
                petsc = ts.petsc;
                const FractionalResult fr = run_fractional(c, N, dt, steps, snapshots, psi0);
                psiOf[id].push_back(ts.psi);

                for (std::size_t k = 0; k < snapshots.size(); ++k) {
                    Field total(N), Du(N);
                    for (std::size_t i = 0; i < N; ++i) {
                        total[i] = fr.u[k][i] + fr.v[k][i];
                        Du[i] = c.D * fr.u[k][i];
                    }
                    const double ePsi = max_abs_diff(ts.psi[k], total), eM = max_abs_diff(ts.m[k], Du);
                    const frac::Row base{.case_id = id, .study = "tau=" + fmt(snapshots[k]),
                                         .model = "TSOM-vs-fractional", .gamma = 1.0, .D = c.D, .ka = c.ka,
                                         .kb = c.kb, .N = static_cast<long long>(N), .steps = steps};
                    frac::Row r = base;
                    r.quantity = "max_abs_Psi_minus_u_plus_v";
                    r.error = ePsi;
                    run.add(r);
                    r = base;
                    r.quantity = "max_abs_M_minus_D_u";
                    r.error = eM;
                    run.add(r);
                    const std::string name = id + " dtau=" + fmt(dt) + " tau=" + fmt(snapshots[k]);
                    run.check_below(name + " max|Psi - (u+v)|", ePsi, tol);
                    run.check_below(name + " max|M - D u|", eM, tol);
                }

                // Planted error: V_0 = 0 in the TSOM.
                if (inList(plantedDetect, id) || inList(plantedSame, id)) {
                    const TsomResult bad = run_tsom(c, dtauL, N, dt, steps, snapshots, psi0, Field(N, 0.0),
                                                    work / (tag + "_planted_V0_zero"));
                    double worst = 0.0;
                    for (std::size_t k = 0; k < snapshots.size(); ++k) {
                        Field total(N), Du(N);
                        for (std::size_t i = 0; i < N; ++i) {
                            total[i] = fr.u[k][i] + fr.v[k][i];
                            Du[i] = c.D * fr.u[k][i];
                        }
                        worst = std::max({worst, max_abs_diff(bad.psi[k], total), max_abs_diff(bad.m[k], Du)});
                    }
                    run.add({.case_id = id, .study = "planted V_0 = 0", .model = "TSOM-vs-fractional", .gamma = 1.0,
                             .D = c.D, .ka = c.ka, .kb = c.kb, .N = static_cast<long long>(N), .steps = steps,
                             .quantity = "max_abs_difference_all_snapshots", .error = worst});
                    const std::string name = id + " dtau=" + fmt(dt) + " planted V_0 = 0";
                    if (inList(plantedDetect, id)) {
                        run.check_at_least(name + " detected (difference >= tolerance)", worst, tol);
                    } else {
                        run.check_below(name + " unchanged (R = 0)", worst, tol);
                    }
                }
            }
        }

        // Cases that must give the same Psi.
        for (const YAML::Node& pair : cfg["same_psi"]) {
            const auto a = pair[0].as<std::string>(), b = pair[1].as<std::string>();
            for (std::size_t d = 0; d < dts.size(); ++d) {
                for (std::size_t k = 0; k < snapshots.size(); ++k) {
                    const double diff = max_abs_diff(psiOf.at(a)[d][k], psiOf.at(b)[d][k]);
                    run.add({.case_id = a + "-" + b, .study = "tau=" + fmt(snapshots[k]), .model = "TSOM",
                             .N = static_cast<long long>(N), .steps = std::llround(tauEnd / dts[d]),
                             .quantity = "max_abs_Psi_difference", .error = diff});
                    run.check_below(a + " vs " + b + " dtau=" + fmt(dts[d]) + " tau=" + fmt(snapshots[k]) + " same Psi",
                                    diff, tol);
                }
            }
        }
        run.info("petsc_version", petsc);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_d: " << e.what() << '\n';
        return 2;
    }
}
