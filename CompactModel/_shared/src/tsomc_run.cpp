// tsomc_run -- one run of the compact TSOM (CompactModel campaign).
//
//   tsomc_run <run.yaml> <output_dir>
//
// Revised model (eq:canonical_TSOM, sign -q):
//
//   Psi_t = M_xx + S_Psi
//   M_t   = D M_xx - Lambda (M - phi Psi) + S_M
//   V_t   = Lambda_c Psi - Lambda V + R M_xx + S_V          (auxiliary)
//
// (Psi, M) are solved implicitly with the bgclib TSOMCompact operator. V is
// advanced with the same implicit step and the same discrete M_xx (the flux
// difference of the Psi row), so U and V are available even when q = 0. When
// q != 0 the identity V = (p Psi - M)/q is monitored.
//
// Input (all keys documented in CompactModel/README.md):
//   model:  {alpha, rho, theta, lambda | dtau_micro}
//   mesh:   {N, length}
//   time:   {dtau_solver, steps}
//   initial_condition: {file}            CSV with columns psi,v (N rows)
//   sources (optional): {file, time_rate} CSV psi,m,v; S(x,t) = exp(rate t) S(x)
//   boundary: {west: {a,b,gamma,gamma_rate}, east: {...}}   a M + b M_x = gamma e^{rate t}
//   output: {snapshot_times: [...], diag_stride, centre_index, dump_operator}
//
// Outputs in <output_dir>: profiles_<k>.csv, diagnostics.csv, summary.yaml,
// operator.csv (optional).

#include <petsc.h>

#include <bgclib/BGCLib.hpp>

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

namespace tc = bgc::models::tsomcompact;
namespace fs = std::filesystem;
using Vec_t = std::vector<PetscReal>;

struct Side {
    PetscReal a {0.0};
    PetscReal b {1.0};
    PetscReal gamma {0.0};
    PetscReal rate {0.0};
};

struct Sources {
    bool active {false};
    PetscReal rate {0.0};
    Vec_t psi, m, v;
};

Vec_t readColumn(const fs::path& file, const std::string& name, const std::size_t n) {
    std::ifstream in(file);
    if (!in) {
        throw std::runtime_error("cannot open " + file.string());
    }
    std::string header;
    std::getline(in, header);
    if (!header.empty() && header.back() == '\r') header.pop_back();
    std::vector<std::string> cols;
    for (std::size_t s = 0, e; s <= header.size(); s = e + 1) {
        e = header.find(',', s);
        if (e == std::string::npos) e = header.size();
        cols.push_back(header.substr(s, e - s));
    }
    const auto it = std::find(cols.begin(), cols.end(), name);
    if (it == cols.end()) {
        throw std::runtime_error("column '" + name + "' missing in " + file.string());
    }
    const auto k = static_cast<std::size_t>(it - cols.begin());
    Vec_t out;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) break;
        std::size_t s = 0;
        for (std::size_t c = 0; c < k; ++c) s = line.find(',', s) + 1;
        out.push_back(std::stod(line.substr(s, line.find(',', s) - s)));
    }
    if (out.size() != n) {
        throw std::runtime_error(file.string() + ": expected " + std::to_string(n) + " rows");
    }
    return out;
}

Side readSide(const YAML::Node& node) {
    Side s;
    if (node) {
        s.a = node["a"].as<PetscReal>(0.0);
        s.b = node["b"].as<PetscReal>(1.0);
        s.gamma = node["gamma"].as<PetscReal>(0.0);
        s.rate = node["gamma_rate"].as<PetscReal>(0.0);
    }
    return s;
}

bgc::BoundaryCondition toCondition(const Side& s) {
    const PetscReal g = s.gamma, r = s.rate;
    return bgc::BoundaryCondition::robin(s.a, s.b, [g, r](PetscReal t) { return g * PetscExpReal(r * t); });
}

// y = A x for one StencilSet (first/last absolute columns, interior relative).
Vec_t apply(const tc::StencilSet& A, const Vec_t& x) {
    const auto n = static_cast<PetscInt>(x.size());
    Vec_t y(x.size(), 0.0);
    auto row = [&](PetscInt i, const bgc::StencilRow& r, bool rel) {
        PetscReal acc = 0.0;
        for (PetscInt k = 0; k < r.ncols; ++k) {
            const PetscInt j = rel ? i + r.col[static_cast<std::size_t>(k)] : r.col[static_cast<std::size_t>(k)];
            acc += r.coef[static_cast<std::size_t>(k)] * x[static_cast<std::size_t>(j)];
        }
        y[static_cast<std::size_t>(i)] = acc;
    };
    row(0, A.first, false);
    for (PetscInt i = 1; i < n - 1; ++i) row(i, A.interior, true);
    row(n - 1, A.last, false);
    return y;
}

PetscErrorCode run(const fs::path& cfgPath, const fs::path& outDir) {
    PetscFunctionBeginUser;
    const auto wall0 = std::chrono::steady_clock::now();
    const YAML::Node cfg = YAML::LoadFile(cfgPath.string());
    fs::create_directories(outDir);

    // Model.
    const YAML::Node mn = cfg["model"];
    const PetscReal alpha = mn["alpha"].as<PetscReal>();
    const PetscReal rho = mn["rho"].as<PetscReal>();
    const PetscReal theta = mn["theta"].as<PetscReal>();
    if (static_cast<bool>(mn["lambda"]) == static_cast<bool>(mn["dtau_micro"])) {
        throw std::runtime_error("model: give exactly one of lambda / dtau_micro");
    }
    const tc::ModelConstants model = mn["lambda"]
        ? tc::ModelConstants::withLambda(alpha, rho, theta, mn["lambda"].as<PetscReal>())
        : tc::ModelConstants::withStep(alpha, rho, theta, mn["dtau_micro"].as<PetscReal>());
    const tc::Constants c = model.canonical();
    const tc::PartitionCoefficients pq = model.partition();
    const PetscReal R = alpha * (1.0 - theta);
    const PetscReal lc = model.captureRate();

    // Mesh and time.
    const auto N = cfg["mesh"]["N"].as<PetscInt>();
    const PetscReal L = cfg["mesh"]["length"].as<PetscReal>(1.0);
    const bgc::Grid1D grid {.nx = N, .length = L, .x0 = 0.0};
    const PetscReal h = tc::controlVolumeSpacing(grid);
    const PetscReal dt = cfg["time"]["dtau_solver"].as<PetscReal>();
    const auto steps = cfg["time"]["steps"].as<long long>();
    const bgc::TimeConfig time {.dt = dt, .finalTime = dt * static_cast<PetscReal>(steps), .initialTime = 0.0};
    const auto n = static_cast<std::size_t>(N);

    // Boundaries (M closure; second slot unused by the model).
    const Side west = readSide(cfg["boundary"]["west"]);
    const Side east = readSide(cfg["boundary"]["east"]);
    const bgc::BoundarySet bc {
        .west = {.conditions = {toCondition(west), bgc::BoundaryCondition::neumann(0.0)}},
        .east = {.conditions = {toCondition(east), bgc::BoundaryCondition::neumann(0.0)}},
    };

    // Initial state from (psi, v).
    const fs::path base = cfgPath.parent_path();
    const fs::path icFile = base / cfg["initial_condition"]["file"].as<std::string>();
    Vec_t psi = readColumn(icFile, "psi", n);
    Vec_t v = readColumn(icFile, "v", n);
    Vec_t state = tc::makeCompactState(model, psi, v);

    Sources src;
    if (cfg["sources"]) {
        const fs::path f = base / cfg["sources"]["file"].as<std::string>();
        src = {true, cfg["sources"]["time_rate"].as<PetscReal>(0.0),
               readColumn(f, "psi", n), readColumn(f, "m", n), readColumn(f, "v", n)};
    }

    // Operator.
    const tc::Coefficients coef = tc::computeCoefficients(grid, time, c, bc);
    const bgc::DiscreteOperator op = tc::buildOperator(grid, coef);
    const YAML::Node outCfg = cfg["output"];
    if (outCfg["dump_operator"].as<bool>(false)) {
        std::ofstream f(outDir / "operator.csv");
        f << std::setprecision(17) << "row,col,value\n";
        for (const auto& e : op.entries) f << e.row << ',' << e.col << ',' << e.value << '\n';
    }
    bgc::models::bgc::MMSLinearSolver solver(op, 0.0);

    // Output control.
    std::vector<PetscReal> snaps;
    if (outCfg["snapshot_times"]) snaps = outCfg["snapshot_times"].as<std::vector<PetscReal>>();
    std::sort(snaps.begin(), snaps.end());
    const long long stride = outCfg["diag_stride"].as<long long>(std::max(1LL, steps / 1000));
    const auto centre = static_cast<std::size_t>(outCfg["centre_index"].as<PetscInt>(N / 2));
    // Optional log-spaced diagnostic steps (in addition to the stride).
    std::set<long long> logSteps;
    if (const auto nlog = outCfg["diag_log_points"].as<int>(0); nlog > 1) {
        for (int k = 0; k < nlog; ++k) {
            logSteps.insert(static_cast<long long>(std::llround(
                std::pow(10.0, std::log10(static_cast<double>(steps)) * k / (nlog - 1)))));
        }
    }
    // Optional first time at which V/Psi at the centre reaches a target value.
    const bool hasTarget = static_cast<bool>(outCfg["centre_ratio_target"]);
    const PetscReal ratioTarget = hasTarget ? outCfg["centre_ratio_target"].as<PetscReal>() : 0.0;
    PetscReal firstCrossing = -1.0;
    const PetscReal eta = alpha > 0.0 ? rho / alpha : 0.0;
    const bool qInvertible = model.partitionIsInvertible();

    std::ofstream diag(outDir / "diagnostics.csv");
    diag << std::setprecision(17)
         << "step,tau,mass,min_psi,min_u,min_v,energy,centre_ratio,second_moment,mean,"
            "relax_l2,max_v_identity_gap,mass_v\n";

    PetscReal globalMinPsi = std::numeric_limits<PetscReal>::max();
    PetscReal globalMinU = globalMinPsi, globalMinV = globalMinPsi;
    PetscReal mass0 = 0.0, maxMassDrift = 0.0, maxEnergyIncrease = -std::numeric_limits<PetscReal>::max();
    PetscReal energyPrev = 0.0, maxIdentityGap = 0.0;
    // Discrete mass balance: mass^n - mass^0 = sum dt (F_east - F_west) + sum dt h sum_i S_Psi.
    PetscReal fluxIntegral = 0.0, sourceIntegral = 0.0, maxBalanceResidual = 0.0;
    long long positiveEnergySteps = 0, snapIndex = 0;
    PetscInt kspIterTotal = 0;
    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    std::string stopReason = "completed";
    long long lastStep = 0;

    auto observe = [&](long long step, PetscReal t) {
        PetscReal massV = 0.0;
        PetscReal mass = 0.0, mom1 = 0.0, mom2 = 0.0, energy = 0.0, relax = 0.0, minPsi = 1e300, minU = 1e300,
                  minV = 1e300;
        for (std::size_t i = 0; i < n; ++i) {
            const PetscReal x = (static_cast<PetscReal>(i) + 0.5) * h;
            const PetscReal ps = state[i], m = state[n + i], vv = v[i], u = ps - vv;
            mass += h * ps;
            massV += h * vv;
            mom1 += h * x * ps;
            mom2 += h * x * x * ps;
            energy += 0.5 * h * (u * u + eta * vv * vv);
            relax += h * (m - c.phi * ps) * (m - c.phi * ps);
            minPsi = std::min(minPsi, ps);
            minU = std::min(minU, u);
            minV = std::min(minV, vv);
            if (qInvertible) {
                maxIdentityGap = std::max(maxIdentityGap, std::abs((pq.p * ps - m) / pq.q - vv));
            }
        }
        globalMinPsi = std::min(globalMinPsi, minPsi);
        globalMinU = std::min(globalMinU, minU);
        globalMinV = std::min(globalMinV, minV);
        if (step == 0) {
            mass0 = mass;
        } else {
            maxBalanceResidual = std::max(maxBalanceResidual, std::abs(mass - mass0 - fluxIntegral - sourceIntegral));
            maxMassDrift = std::max(maxMassDrift, std::abs(mass - mass0));
            const PetscReal dE = energy - energyPrev;
            maxEnergyIncrease = std::max(maxEnergyIncrease, dE);
            if (dE > 0.0) ++positiveEnergySteps;
        }
        energyPrev = energy;
        if (hasTarget && firstCrossing < 0.0 && v[centre] / state[centre] >= ratioTarget) {
            firstCrossing = t;
        }
        if (step % stride == 0 || step == steps || logSteps.count(step) > 0) {
            const PetscReal mean = mom1 / mass;
            diag << step << ',' << t << ',' << mass << ',' << minPsi << ',' << minU << ',' << minV << ','
                 << energy << ',' << v[centre] / state[centre] << ',' << mom2 / mass - mean * mean << ','
                 << mean << ',' << std::sqrt(relax) << ',' << maxIdentityGap << ',' << massV << '\n';
        }
        return std::isfinite(mass) && std::isfinite(energy);
    };

    auto writeProfile = [&](PetscReal t, long long k) {
        std::ofstream f(outDir / ("profiles_" + std::to_string(k) + ".csv"));
        f << std::setprecision(17) << "# tau=" << t << "\nx,psi,m,v,u\n";
        for (std::size_t i = 0; i < n; ++i) {
            f << (static_cast<PetscReal>(i) + 0.5) * h << ',' << state[i] << ',' << state[n + i] << ',' << v[i]
              << ',' << state[i] - v[i] << '\n';
        }
    };

    observe(0, 0.0);
    while (snapIndex < static_cast<long long>(snaps.size()) && snaps[static_cast<std::size_t>(snapIndex)] <= 0.5 * dt) {
        writeProfile(0.0, snapIndex++);
    }

    Vec_t rhs(2 * n, 0.0);
    const PetscReal hdt = h / dt;
    for (long long step = 1; step <= steps; ++step) {
        const PetscReal t = dt * static_cast<PetscReal>(step);
        const PetscReal sf = src.active ? PetscExpReal(src.rate * t) : 0.0;
        for (std::size_t i = 0; i < 2 * n; ++i) rhs[i] = hdt * state[i];
        if (src.active) {
            for (std::size_t i = 0; i < n; ++i) {
                rhs[i] += h * sf * src.psi[i];
                rhs[n + i] += h * sf * src.m[i];
            }
        }
        const tc::RHSCoefficients b = tc::computeBoundaryRHS(grid, c, bc, t);
        rhs[0] += b.b1.first;
        rhs[n - 1] += b.b1.last;
        rhs[n] += b.b2.first;
        rhs[2 * n - 1] += b.b2.last;

        PetscInt it = 0;
        PetscCall(solver.solve(rhs, state, reason, it));
        kspIterTotal += it;
        if (reason < 0) {
            stopReason = "ksp_diverged";
            lastStep = step;
            break;
        }

        // Discrete M_xx * h = b1 - A12 M, i.e. the flux difference of the Psi row.
        const Vec_t mvec(state.begin() + static_cast<std::ptrdiff_t>(n), state.end());
        const Vec_t a12m = apply(coef.A12, mvec);
        for (std::size_t i = 0; i < n; ++i) {
            PetscReal flux = -a12m[i];
            if (i == 0) flux += b.b1.first;
            if (i == n - 1) flux += b.b1.last;
            PetscReal r = hdt * v[i] + lc * h * state[i] + R * flux;
            if (src.active) r += h * sf * src.v[i];
            v[i] = r / (hdt + c.lambda * h);
        }

        {
            // Boundary face fluxes of the implicit step (same closure as the operator).
            const PetscReal gw = west.gamma * PetscExpReal(west.rate * t);
            const PetscReal ge = east.gamma * PetscExpReal(east.rate * t);
            const PetscReal fw = (9.0 * west.a * mvec[0] - west.a * mvec[1] - 8.0 * gw) /
                                 (3.0 * west.a * h - 8.0 * west.b);
            const PetscReal fe = (east.a * mvec[n - 2] - 9.0 * east.a * mvec[n - 1] + 8.0 * ge) /
                                 (3.0 * east.a * h + 8.0 * east.b);
            fluxIntegral += dt * (fe - fw);
            if (src.active) {
                PetscReal sum = 0.0;
                for (std::size_t i = 0; i < n; ++i) sum += src.psi[i];
                sourceIntegral += dt * h * sf * sum;
            }
        }
        lastStep = step;
        if (!observe(step, t)) {
            stopReason = "non_finite";
            break;
        }
        while (snapIndex < static_cast<long long>(snaps.size()) &&
               snaps[static_cast<std::size_t>(snapIndex)] <= t + 0.5 * dt) {
            writeProfile(t, snapIndex++);
        }
    }

    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
    std::ofstream s(outDir / "summary.yaml");
    s << std::setprecision(17)
      << "stop_reason: " << stopReason << "\nsteps_requested: " << steps << "\nsteps_done: " << lastStep
      << "\ntau_final: " << dt * static_cast<PetscReal>(lastStep) << "\ndtau_solver: " << dt << "\nN: " << N
      << "\nh: " << h << "\nalpha: " << alpha << "\nrho: " << rho << "\ntheta: " << theta
      << "\nsigma: " << model.sigma() << "\nphi: " << c.phi << "\nC_theta: " << model.orderingFactor()
      << "\nD_theta: " << c.diffusion << "\nLambda_theta: " << c.lambda << "\nLambda_c: " << lc
      << "\nLambda_r: " << model.releaseRate() << "\ndtau_micro: " << model.stepDuration() << "\np: " << pq.p
      << "\nq: " << pq.q << "\nmass0: " << mass0 << "\nmax_abs_mass_drift: " << maxMassDrift
      << "\nglobal_min_psi: " << globalMinPsi << "\nglobal_min_u: " << globalMinU
      << "\nglobal_min_v: " << globalMinV << "\nmax_mass_balance_residual: " << maxBalanceResidual
      << "\nboundary_flux_integral: " << fluxIntegral << "\nsource_mass_integral: " << sourceIntegral
      << "\nmax_energy_increase: " << maxEnergyIncrease
      << "\npositive_energy_steps: " << positiveEnergySteps << "\nmax_v_identity_gap: " << maxIdentityGap
      << "\ncentre_ratio_first_crossing_tau: " << firstCrossing << "\nksp_reason: " << static_cast<int>(reason) << "\nksp_iterations_total: " << kspIterTotal
      << "\nsolver: KSPPREONLY+PCLU (serial)\ncompiler: \"" << TSOMC_COMPILER << "\"\ncxx_flags: \""
      << TSOMC_CXX_FLAGS << "\"\npetsc_version: \"" << TSOMC_PETSC_VERSION << "\"\nwall_seconds: " << wall
      << '\n';
    PetscFunctionReturn(PETSC_SUCCESS);
}

} // namespace

int main(int argc, char** argv) {
    PetscCallAbort(PETSC_COMM_WORLD, PetscInitialize(&argc, &argv, nullptr, "tsomc_run <run.yaml> <outdir>"));
    int code = 0;
    try {
        if (argc < 3) throw std::runtime_error("usage: tsomc_run <run.yaml> <output_dir>");
        PetscCallAbort(PETSC_COMM_WORLD, run(argv[1], argv[2]));
    } catch (const std::exception& e) {
        PetscPrintf(PETSC_COMM_WORLD, "ERROR: %s\n", e.what());
        code = 1;
    }
    PetscCallAbort(PETSC_COMM_WORLD, PetscFinalize());
    return code;
}
