#include <petsc.h>

#include <bgclib/BGCLib.hpp>

// MMS1TSOMCompact verifies the compact (Psi, M) TSOM model in four groups:
//
//   1. constants: lattice -> (D, Lambda, phi) mapping and (Psi,V) <-> (Psi,M)
//      round trip, checked against closed-form endpoint values;
//   2. MMS: manufactured Psi(x,t), M(x,t) for four M boundary conditions and
//      three lattice sets; observed L2 orders must reach 1.8;
//   3. conservation: no-flux run keeps the total mass to round-off and relaxes
//      to Psi = mean, M = phi mean;
//   4. Fickian limit: from local equilibrium, Psi approaches the heat equation
//      with diffusivity phi as Lambda grows, with an O(1/Lambda) deviation.
//
// Unknown ordering is flattened as:
//
//   [ Psi_0 ... Psi_{N-1}  M_0 ... M_{N-1} ]
//
// All parameters come from config.yaml next to this source, or from the file
// given as the first non-option argument. The program returns 1 when any check
// fails.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <yaml-cpp/yaml.h>

namespace {

namespace tc = bgc::models::tsomcompact;

using InputData = bgc::models::bgc::MMSInputData;
using MeshTimeData = bgc::models::bgc::MMSMeshTimeData;

constexpr PetscReal pi = std::numbers::pi_v<PetscReal>;

struct CheckLog {
    int failures {0};

    void check(const bool ok, const std::string& what) {
        PetscPrintf(PETSC_COMM_WORLD, "  [%s] %s\n", ok ? " ok " : "FAIL", what.c_str());
        if (!ok) {
            ++failures;
        }
    }
};

std::string fmt(const PetscReal value) {
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.6e", static_cast<double>(value));
    return buffer;
}

bgc::Grid1D makeGrid(const PetscInt nx) {
    return {.nx = nx, .length = 1.0, .x0 = 0.0};
}

PetscReal xCenter(const PetscInt i, const PetscReal h) {
    return (static_cast<PetscReal>(i) + 0.5) * h;
}

std::span<const PetscReal> psiPart(const std::vector<PetscReal>& state) {
    return std::span<const PetscReal>(state).first(state.size() / 2);
}

std::span<const PetscReal> mPart(const std::vector<PetscReal>& state) {
    return std::span<const PetscReal>(state).last(state.size() / 2);
}

// Implicit Euler driver shared by all groups. source(x, t) returns the
// manufactured sources {S_Psi, S_M}; pass nullptr for physical runs.
using SourceFunction = std::function<std::array<PetscReal, 2>(PetscReal, PetscReal)>;

PetscErrorCode advance(const PetscInt nx,
                       const PetscReal dt,
                       const PetscInt steps,
                       const tc::Constants& constants,
                       const bgc::BoundarySet& boundaries,
                       const SourceFunction& source,
                       std::vector<PetscReal>& state) {
    PetscFunctionBeginUser;

    const bgc::Grid1D grid = makeGrid(nx);
    const PetscReal h = tc::controlVolumeSpacing(grid);
    const bgc::TimeConfig time {.dt = dt, .finalTime = dt * steps, .initialTime = 0.0};
    const auto op = tc::buildOperator(grid, tc::computeCoefficients(grid, time, constants, boundaries));
    bgc::models::bgc::MMSLinearSolver solver(op, 0.0);

    const auto n = static_cast<std::size_t>(nx);
    std::vector<PetscReal> rhs(2 * n, 0.0);
    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    PetscInt iterations = 0;

    for (PetscInt step = 1; step <= steps; ++step) {
        const PetscReal t = dt * static_cast<PetscReal>(step);
        for (std::size_t i = 0; i < 2 * n; ++i) {
            rhs[i] = (h / dt) * state[i];
        }
        if (source) {
            for (std::size_t i = 0; i < n; ++i) {
                const auto s = source(xCenter(static_cast<PetscInt>(i), h), t);
                rhs[i] += h * s[0];
                rhs[n + i] += h * s[1];
            }
        }
        const bgc::DiscreteRHS boundaryRHS =
            tc::buildBoundaryRHS(grid, tc::computeBoundaryRHS(grid, constants, boundaries, t));
        for (const bgc::RHSEntry& entry : boundaryRHS.entries) {
            rhs[static_cast<std::size_t>(entry.row)] += entry.value;
        }

        PetscCall(solver.solve(rhs, state, reason, iterations));
        if (reason < 0) {
            SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_NOT_CONVERGED, "KSP diverged in TSOMCompact run.");
        }
    }

    PetscFunctionReturn(PETSC_SUCCESS);
}

bgc::BoundarySet sameOnBothSides(const bgc::BoundaryCondition& west,
                                 const bgc::BoundaryCondition& east) {
    return {
        .west = {.conditions = {west, bgc::BoundaryCondition::neumann(0.0)}},
        .east = {.conditions = {east, bgc::BoundaryCondition::neumann(0.0)}},
    };
}

// -----------------------------------------------------------------------------
// Group 1: constants
// -----------------------------------------------------------------------------

void checkConstants(CheckLog& log) {
    PetscPrintf(PETSC_COMM_WORLD, "\n[1] Lattice -> canonical constants\n");
    const PetscReal tol = 1.0e-14;

    // Model A (theta = 0): C = 1, D = 1 - alpha.
    const tc::LatticeParameters a {.alpha = 0.3, .rho = 0.2, .theta = 0.0};
    const tc::Constants ca = tc::makeConstantsFromStep(a, 0.1);
    log.check(std::abs(ca.diffusion - 0.7) < tol && std::abs(ca.lambda - 5.0) < tol &&
                  std::abs(ca.phi - 0.4) < tol,
              "theta=0: D=1-alpha, Lambda=sigma/dtau, phi=rho/sigma");

    // Symmetry C_theta = C_{1-theta}.
    const tc::LatticeParameters s1 {.alpha = 0.6, .rho = 0.3, .theta = 0.2};
    const tc::LatticeParameters s2 {.alpha = 0.6, .rho = 0.3, .theta = 0.8};
    log.check(std::abs(tc::compactDiffusion(s1) - tc::compactDiffusion(s2)) < tol &&
                  std::abs(tc::exchangeRateFromStep(s1, 0.05) -
                           tc::exchangeRateFromStep(s2, 0.05)) < tol,
              "ordering symmetry D_theta = D_{1-theta}, Lambda_theta = Lambda_{1-theta}");

    // theta = 1/2: C = 1 - sigma/4.
    const tc::LatticeParameters h {.alpha = 0.4, .rho = 0.4, .theta = 0.5};
    log.check(std::abs(tc::orderingFactor(h) - 0.8) < tol &&
                  std::abs(tc::compactDiffusion(h) - (1.0 - 0.4 * 0.8)) < tol,
              "theta=1/2: C = 1 - sigma/4");

    // Exchange groups.
    log.check(std::abs(tc::captureRate(ca) - 0.6 * 5.0) < tol &&
                  std::abs(tc::releaseRate(ca) - 0.4 * 5.0) < tol,
              "Lambda_c = (1-phi) Lambda, Lambda_r = phi Lambda");

    // Round trip (Psi, V) -> (Psi, M) -> (Psi, U, V).
    const tc::LatticeParameters r {.alpha = 0.45, .rho = 0.25, .theta = 0.3};
    const std::vector<PetscReal> psi {1.0, 0.5, 2.0, 0.1};
    const std::vector<PetscReal> v {0.2, 0.4, 0.3, 0.05};
    const auto state = tc::makeCompactState(r, psi, v);
    const auto fields = tc::recoverPhysicalFields(r, state);
    PetscReal err = 0.0;
    for (std::size_t i = 0; i < psi.size(); ++i) {
        err = std::max({err, std::abs(fields.v[i] - v[i]),
                        std::abs(fields.u[i] - (psi[i] - v[i])),
                        std::abs(state[psi.size() + i] -
                                 ((1.0 - 0.45 * 0.3) * (psi[i] - v[i]) + 0.25 * 0.3 * v[i]))});
    }
    log.check(err < tol, "M = (1-alpha theta) U + rho theta V, inverse recovers U, V");

    // Equilibrium partition gives M = phi Psi for any theta.
    const PetscReal phiR = tc::equilibriumMobileFraction(r);
    const auto eq = tc::makeCompactState(r, std::vector<PetscReal> {1.0}, std::vector<PetscReal> {1.0 - phiR});
    log.check(std::abs(eq[1] - phiR) < tol, "local equilibrium U = phi Psi gives M = phi Psi");

    // Singular inverse q = 0 is reported.
    bool threw = false;
    try {
        (void)tc::recoverPhysicalFields(tc::LatticeParameters {.alpha = 0.5, .rho = 0.5, .theta = 1.0},
                                        state);
    } catch (const std::runtime_error&) {
        threw = true;
    }
    log.check(threw, "q = 0 inverse raises an error");

    // ModelConstants reproduces the free-function mapping for both inputs.
    const tc::ModelConstants byStep = tc::ModelConstants::withStep(0.3, 0.2, 0.0, 0.1);
    const tc::Constants cs = byStep.canonical();
    log.check(std::abs(cs.diffusion - ca.diffusion) < tol && std::abs(cs.lambda - ca.lambda) < tol &&
                  std::abs(cs.phi - ca.phi) < tol && std::abs(byStep.stepDuration() - 0.1) < tol,
              "ModelConstants::withStep matches makeConstantsFromStep");

    const tc::ModelConstants byLambda = tc::ModelConstants::withLambda(0.6, 0.3, 0.2, 7.0);
    const tc::Constants cl = tc::makeConstants(s1, 7.0);
    log.check(std::abs(byLambda.diffusion() - cl.diffusion) < tol &&
                  std::abs(byLambda.lambda() - 7.0) < tol &&
                  std::abs(byLambda.phi() - cl.phi) < tol &&
                  std::abs(tc::exchangeRateFromStep(s1, byLambda.stepDuration()) - 7.0) < 1.0e-12 &&
                  std::abs(byLambda.captureRate() + byLambda.releaseRate() - 7.0) < tol,
              "ModelConstants::withLambda: D, phi, implied dtau, Lambda_c + Lambda_r = Lambda");

    const auto viaModel = tc::makeCompactState(byLambda, psi, v);
    const auto viaLattice = tc::makeCompactState(s1, psi, v);
    log.check(viaModel == viaLattice && byLambda.partitionIsInvertible() &&
                  !tc::ModelConstants::withLambda(0.5, 0.5, 1.0, 1.0).partitionIsInvertible(),
              "ModelConstants field conversion and q = 0 detection");

    bool invalidThrew = false;
    try {
        (void)tc::ModelConstants::withStep(0.3, 0.2, 0.5, 0.0).canonical();
    } catch (const std::invalid_argument&) {
        invalidThrew = true;
    }
    log.check(invalidThrew && !tc::ModelConstants::withLambda(1.2, 0.2, 0.5, 1.0).isValid(),
              "ModelConstants rejects dtau = 0 and alpha > 1");
}

// -----------------------------------------------------------------------------
// Group 2: MMS convergence
// -----------------------------------------------------------------------------

struct Profile {
    std::function<PetscReal(PetscReal)> g;
    std::function<PetscReal(PetscReal)> gp;
    std::function<PetscReal(PetscReal)> gpp;
};

struct MMSCase {
    std::string name;
    Profile m;
    // Builds the M boundary set from the M profile.
    std::function<bgc::BoundarySet(const Profile&)> boundaries;
};

PetscReal psiProfile(const PetscReal x) {
    return 1.0 + x * (1.0 - x) + 0.25 * PetscSinReal(2.0 * pi * x);
}

std::vector<MMSCase> makeMMSCases() {
    const Profile sine {
        [](PetscReal x) { return PetscSinReal(pi * x); },
        [](PetscReal x) { return pi * PetscCosReal(pi * x); },
        [](PetscReal x) { return -pi * pi * PetscSinReal(pi * x); },
    };
    const Profile cosine {
        [](PetscReal x) { return 1.0 + PetscCosReal(pi * x); },
        [](PetscReal x) { return -pi * PetscSinReal(pi * x); },
        [](PetscReal x) { return -pi * pi * PetscCosReal(pi * x); },
    };
    const Profile expo {
        [](PetscReal x) { return PetscExpReal(x); },
        [](PetscReal x) { return PetscExpReal(x); },
        [](PetscReal x) { return PetscExpReal(x); },
    };

    using BC = bgc::BoundaryCondition;
    return {
        {"dirichlet_zero", sine,
         [](const Profile&) { return sameOnBothSides(BC::dirichlet(0.0), BC::dirichlet(0.0)); }},
        {"neumann_zero", cosine,
         [](const Profile&) { return sameOnBothSides(BC::neumann(0.0), BC::neumann(0.0)); }},
        {"dirichlet_time", expo,
         [](const Profile& p) {
             return sameOnBothSides(
                 BC::dirichlet([p](PetscReal t) { return PetscExpReal(-t) * p.g(0.0); }),
                 BC::dirichlet([p](PetscReal t) { return PetscExpReal(-t) * p.g(1.0); }));
         }},
        {"robin_time", expo,
         [](const Profile& p) {
             return sameOnBothSides(
                 BC::robin(1.0, 1.0, [p](PetscReal t) {
                     return PetscExpReal(-t) * (p.g(0.0) + p.gp(0.0));
                 }),
                 BC::robin(2.0, 0.5, [p](PetscReal t) {
                     return PetscExpReal(-t) * (2.0 * p.g(1.0) + 0.5 * p.gp(1.0));
                 }));
         }},
    };
}

std::vector<PetscReal> exactMMSState(const MMSCase& mms, const PetscInt nx, const PetscReal t) {
    const PetscReal h = 1.0 / static_cast<PetscReal>(nx);
    const auto n = static_cast<std::size_t>(nx);
    std::vector<PetscReal> state(2 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const PetscReal x = xCenter(static_cast<PetscInt>(i), h);
        state[i] = PetscExpReal(-t) * psiProfile(x);
        state[n + i] = PetscExpReal(-t) * mms.m.g(x);
    }
    return state;
}

// -----------------------------------------------------------------------------
// Configuration (config.yaml)
// -----------------------------------------------------------------------------

struct NamedModel {
    std::string name;
    tc::ModelConstants model;
};

struct MMSConfig {
    InputData input;
    PetscReal minOrder {1.8};
    std::vector<NamedModel> models;
};

struct ConservationConfig {
    PetscInt nx {128};
    PetscReal alpha {0.6};
    PetscReal rho {0.3};
    PetscReal lambda {10.0};
    std::vector<PetscReal> thetas;
    PetscReal pulseCenter {0.4};
    PetscReal pulseWidth {0.05};
    PetscReal dt1 {1.0e-3};
    PetscInt steps1 {500};
    PetscReal dt2 {1.0e-2};
    PetscInt steps2 {1500};
    PetscReal massTolerance {1.0e-10};
    PetscReal equilibriumTolerance {1.0e-8};
};

struct FickianConfig {
    PetscInt nx {128};
    PetscReal dt {1.0e-5};
    PetscInt steps {10000};
    PetscReal eps {0.1};
    PetscReal alpha {0.5};
    PetscReal rho {0.25};
    std::vector<PetscReal> thetas;
    std::vector<PetscReal> lambdas;
    PetscReal maxRatio {0.05};
};

struct Config {
    std::filesystem::path outputDir;
    MMSConfig mms;
    ConservationConfig conservation;
    FickianConfig fickian;
};

template <typename T>
T required(const YAML::Node& node, const std::string& key, const std::string& where) {
    if (!node[key]) {
        throw std::runtime_error("config.yaml: missing '" + key + "' in " + where + ".");
    }
    return node[key].as<T>();
}

// alpha, rho, theta and exactly one of lambda / dtau.
tc::ModelConstants readModel(const YAML::Node& node, const std::string& where) {
    const auto alpha = required<PetscReal>(node, "alpha", where);
    const auto rho = required<PetscReal>(node, "rho", where);
    const auto theta = required<PetscReal>(node, "theta", where);
    if (static_cast<bool>(node["lambda"]) == static_cast<bool>(node["dtau"])) {
        throw std::runtime_error("config.yaml: give exactly one of 'lambda' or 'dtau' in " +
                                 where + ".");
    }
    const tc::ModelConstants model =
        node["lambda"] ? tc::ModelConstants::withLambda(alpha, rho, theta, node["lambda"].as<PetscReal>())
                       : tc::ModelConstants::withStep(alpha, rho, theta, node["dtau"].as<PetscReal>());
    if (!model.isValid()) {
        throw std::runtime_error("config.yaml: invalid model constants in " + where + ".");
    }
    return model;
}

Config readConfig(const std::filesystem::path& path) {
    const YAML::Node root = YAML::LoadFile(path.string());
    Config cfg;

    const auto outputDir = std::filesystem::path(root["output_dir"].as<std::string>("Saida"));
    cfg.outputDir = outputDir.is_absolute() ? outputDir : path.parent_path() / outputDir;

    const YAML::Node mms = root["mms"];
    cfg.mms.input = {
        .tf = required<PetscReal>(mms, "tf", "mms"),
        .cdt = required<PetscReal>(mms, "cdt", "mms"),
        .nxList = required<std::vector<PetscInt>>(mms, "nx_list", "mms"),
        .bvList = {1.0},
        .outputDir = cfg.outputDir,
        .verbose = false,
        .debug = false,
    };
    cfg.mms.minOrder = required<PetscReal>(mms, "min_order", "mms");
    for (const YAML::Node& item : mms["models"]) {
        const auto name = required<std::string>(item, "name", "mms.models");
        cfg.mms.models.push_back({name, readModel(item, "mms.models." + name)});
    }
    if (cfg.mms.input.nxList.size() < 2 || cfg.mms.models.empty()) {
        throw std::runtime_error("config.yaml: mms needs at least two meshes and one model.");
    }

    const YAML::Node c = root["conservation"];
    auto& cc = cfg.conservation;
    cc.nx = required<PetscInt>(c, "nx", "conservation");
    cc.alpha = required<PetscReal>(c, "alpha", "conservation");
    cc.rho = required<PetscReal>(c, "rho", "conservation");
    cc.lambda = required<PetscReal>(c, "lambda", "conservation");
    cc.thetas = required<std::vector<PetscReal>>(c, "thetas", "conservation");
    cc.pulseCenter = required<PetscReal>(c["pulse"], "center", "conservation.pulse");
    cc.pulseWidth = required<PetscReal>(c["pulse"], "width", "conservation.pulse");
    cc.dt1 = required<PetscReal>(c["stage1"], "dt", "conservation.stage1");
    cc.steps1 = required<PetscInt>(c["stage1"], "steps", "conservation.stage1");
    cc.dt2 = required<PetscReal>(c["stage2"], "dt", "conservation.stage2");
    cc.steps2 = required<PetscInt>(c["stage2"], "steps", "conservation.stage2");
    cc.massTolerance = required<PetscReal>(c, "mass_tolerance", "conservation");
    cc.equilibriumTolerance = required<PetscReal>(c, "equilibrium_tolerance", "conservation");

    const YAML::Node f = root["fickian"];
    auto& fc = cfg.fickian;
    fc.nx = required<PetscInt>(f, "nx", "fickian");
    fc.dt = required<PetscReal>(f, "dt", "fickian");
    fc.steps = required<PetscInt>(f, "steps", "fickian");
    fc.eps = required<PetscReal>(f, "eps", "fickian");
    fc.alpha = required<PetscReal>(f, "alpha", "fickian");
    fc.rho = required<PetscReal>(f, "rho", "fickian");
    fc.thetas = required<std::vector<PetscReal>>(f, "thetas", "fickian");
    fc.lambdas = required<std::vector<PetscReal>>(f, "lambdas", "fickian");
    fc.maxRatio = required<PetscReal>(f, "max_ratio", "fickian");
    if (fc.lambdas.size() < 2) {
        throw std::runtime_error("config.yaml: fickian.lambdas needs at least two values.");
    }
    return cfg;
}

// -----------------------------------------------------------------------------
// Group 2 driver
// -----------------------------------------------------------------------------

PetscErrorCode runMMS(const MMSConfig& cfg,
                      const std::filesystem::path& outputDir,
                      CheckLog& log) {
    PetscFunctionBeginUser;
    const InputData& input = cfg.input;
    PetscPrintf(PETSC_COMM_WORLD,
                "\n[2] MMS: Psi = exp(-t) gPsi(x), M = exp(-t) gM(x), tf=%g, dt=%g h^2\n",
                static_cast<double>(input.tf), static_cast<double>(input.cdt));

    std::ofstream file = bgc::openOutputFile(outputDir / "mms1tsomcompact_convergence.csv");
    file << std::scientific << std::setprecision(10);
    file << "model,bc,alpha,rho,theta,D,Lambda,phi,nx,h,dt,steps,"
            "L2_Psi,Linf_Psi,L2_M,Linf_M,order_L2_Psi,order_L2_M\n";

    for (const NamedModel& nm : cfg.models) {
        const tc::Constants c = nm.model.canonical();
        for (const MMSCase& mms : makeMMSCases()) {
            const bgc::BoundarySet boundaries = mms.boundaries(mms.m);
            const SourceFunction source = [&](PetscReal x, PetscReal t) {
                const PetscReal e = PetscExpReal(-t);
                const PetscReal gPsi = psiProfile(x);
                const PetscReal gM = mms.m.g(x);
                const PetscReal gMpp = mms.m.gpp(x);
                return std::array<PetscReal, 2> {
                    e * (-gPsi - gMpp),
                    e * (-gM - c.diffusion * gMpp + c.lambda * (gM - c.phi * gPsi)),
                };
            };

            PetscReal prevH = 0.0, prevPsi = 0.0, prevM = 0.0;
            PetscReal orderPsi = 0.0, orderM = 0.0;
            for (const PetscInt nx : input.nxList) {
                const MeshTimeData mesh = bgc::models::bgc::makeMMSMeshTimeData(input, nx);
                std::vector<PetscReal> state = exactMMSState(mms, nx, 0.0);
                PetscCall(advance(nx, mesh.dt, mesh.nTimes, c, boundaries, source, state));
                const std::vector<PetscReal> exact = exactMMSState(mms, nx, input.tf);

                const bgc::ErrorNorms ePsi =
                    bgc::computeErrorNorms(psiPart(state), psiPart(exact), mesh.h);
                const bgc::ErrorNorms eM = bgc::computeErrorNorms(mPart(state), mPart(exact), mesh.h);
                if (prevH > 0.0) {
                    orderPsi = std::log(prevPsi / ePsi.l2) / std::log(prevH / mesh.h);
                    orderM = std::log(prevM / eM.l2) / std::log(prevH / mesh.h);
                }
                file << nm.name << ',' << mms.name << ',' << nm.model.alpha << ','
                     << nm.model.rho << ',' << nm.model.theta << ',' << c.diffusion << ','
                     << c.lambda << ',' << c.phi << ',' << nx << ',' << mesh.h << ',' << mesh.dt
                     << ',' << mesh.nTimes << ',' << ePsi.l2 << ',' << ePsi.linf << ','
                     << eM.l2 << ',' << eM.linf << ',' << (prevH > 0.0 ? orderPsi : 0.0) << ','
                     << (prevH > 0.0 ? orderM : 0.0) << '\n';
                prevH = mesh.h;
                prevPsi = ePsi.l2;
                prevM = eM.l2;
            }

            log.check(orderPsi > cfg.minOrder && orderM > cfg.minOrder,
                      nm.name + " / " + mms.name + ": finest L2 orders Psi=" +
                          fmt(orderPsi) + " M=" + fmt(orderM) + ", L2 errors " +
                          fmt(prevPsi) + ", " + fmt(prevM));
        }
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

// -----------------------------------------------------------------------------
// Group 3: mass conservation and relaxation to equilibrium
// -----------------------------------------------------------------------------

PetscErrorCode runConservation(const ConservationConfig& cfg, CheckLog& log) {
    PetscFunctionBeginUser;
    PetscPrintf(PETSC_COMM_WORLD, "\n[3] No-flux pulse: conservation and equilibrium\n");

    const PetscInt nx = cfg.nx;
    const PetscReal h = 1.0 / static_cast<PetscReal>(nx);
    const PetscReal tEnd = cfg.dt1 * cfg.steps1 + cfg.dt2 * cfg.steps2;
    const bgc::BoundarySet noFlux =
        sameOnBothSides(bgc::BoundaryCondition::neumann(0.0), bgc::BoundaryCondition::neumann(0.0));

    for (const PetscReal theta : cfg.thetas) {
        const tc::ModelConstants model = tc::ModelConstants::withLambda(cfg.alpha, cfg.rho, theta, cfg.lambda);
        const tc::Constants c = model.canonical();

        // Fully mobile Gaussian pulse: V = 0.
        std::vector<PetscReal> psi0(static_cast<std::size_t>(nx));
        for (PetscInt i = 0; i < nx; ++i) {
            const PetscReal z = (xCenter(i, h) - cfg.pulseCenter) / cfg.pulseWidth;
            psi0[static_cast<std::size_t>(i)] = PetscExpReal(-0.5 * z * z);
        }
        std::vector<PetscReal> state =
            tc::makeCompactState(model, psi0, std::vector<PetscReal>(psi0.size(), 0.0));
        const PetscReal mass0 = tc::totalMass(state, h);

        PetscCall(advance(nx, cfg.dt1, cfg.steps1, c, noFlux, nullptr, state));
        const PetscReal massMid = tc::totalMass(state, h);
        PetscCall(advance(nx, cfg.dt2, cfg.steps2, c, noFlux, nullptr, state));
        const PetscReal massEnd = tc::totalMass(state, h);

        const PetscReal mean = mass0;  // domain length 1
        PetscReal psiDev = 0.0, mDev = 0.0;
        for (PetscInt i = 0; i < nx; ++i) {
            psiDev = std::max(psiDev, std::abs(state[static_cast<std::size_t>(i)] - mean));
            mDev = std::max(mDev, std::abs(state[static_cast<std::size_t>(nx + i)] - c.phi * mean));
        }

        const std::string tag = "theta=" + fmt(theta);
        const PetscReal drift = std::max(std::abs(massMid - mass0), std::abs(massEnd - mass0)) / mass0;
        log.check(drift < cfg.massTolerance, tag + ": relative mass drift " + fmt(drift));
        log.check(psiDev < cfg.equilibriumTolerance * mean && mDev < cfg.equilibriumTolerance * mean,
                  tag + ": t=" + fmt(tEnd) + " max|Psi-mean|=" + fmt(psiDev) +
                      " max|M-phi mean|=" + fmt(mDev));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

// -----------------------------------------------------------------------------
// Group 4: Fickian limit under local equilibrium
// -----------------------------------------------------------------------------

PetscErrorCode runFickianLimit(const FickianConfig& cfg,
                               const std::filesystem::path& outputDir,
                               CheckLog& log) {
    PetscFunctionBeginUser;
    PetscPrintf(PETSC_COMM_WORLD,
                "\n[4] Fickian limit: Psi -> 1 + eps cos(pi x) exp(-phi pi^2 t) as Lambda grows\n");

    const PetscInt nx = cfg.nx;
    const PetscReal h = 1.0 / static_cast<PetscReal>(nx);
    const PetscReal tf = cfg.dt * static_cast<PetscReal>(cfg.steps);
    const bgc::BoundarySet noFlux =
        sameOnBothSides(bgc::BoundaryCondition::neumann(0.0), bgc::BoundaryCondition::neumann(0.0));

    std::ofstream file = bgc::openOutputFile(outputDir / "mms1tsomcompact_fickian_limit.csv");
    file << std::scientific << std::setprecision(10);
    file << "theta,Lambda,phi,D,Linf_error_vs_fick\n";

    for (const PetscReal theta : cfg.thetas) {
        std::vector<PetscReal> errors;
        std::string listing;
        for (const PetscReal lambda : cfg.lambdas) {
            const tc::ModelConstants model = tc::ModelConstants::withLambda(cfg.alpha, cfg.rho, theta, lambda);
            const tc::Constants c = model.canonical();
            std::vector<PetscReal> psi0(static_cast<std::size_t>(nx));
            std::vector<PetscReal> v0(static_cast<std::size_t>(nx));
            for (PetscInt i = 0; i < nx; ++i) {
                const auto k = static_cast<std::size_t>(i);
                psi0[k] = 1.0 + cfg.eps * PetscCosReal(pi * xCenter(i, h));
                v0[k] = (1.0 - c.phi) * psi0[k];
            }
            std::vector<PetscReal> state = tc::makeCompactState(model, psi0, v0);
            PetscCall(advance(nx, cfg.dt, cfg.steps, c, noFlux, nullptr, state));

            PetscReal err = 0.0;
            for (PetscInt i = 0; i < nx; ++i) {
                const PetscReal fick = 1.0 + cfg.eps * PetscCosReal(pi * xCenter(i, h)) *
                                                 PetscExpReal(-c.phi * pi * pi * tf);
                err = std::max(err, std::abs(state[static_cast<std::size_t>(i)] - fick));
            }
            errors.push_back(err);
            listing += (listing.empty() ? "" : ", ") + fmt(err);
            file << theta << ',' << lambda << ',' << c.phi << ',' << c.diffusion << ',' << err << '\n';
        }
        // The deviation from Fick is O(1/Lambda): it must fall monotonically and
        // by at least max_ratio between the smallest and largest Lambda.
        bool monotone = true;
        for (std::size_t k = 1; k < errors.size(); ++k) {
            monotone = monotone && errors[k] < errors[k - 1];
        }
        log.check(monotone && errors.back() < cfg.maxRatio * errors.front(),
                  "theta=" + fmt(theta) + ": Linf vs Fick over lambdas: " + listing);
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

// First non-option argument is the configuration file; PETSc options start with '-'.
std::filesystem::path configPath(const int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        if (argv[i][0] != '-') {
            return std::filesystem::absolute(argv[i]);
        }
    }
    return bgc::caseDirectoryFromSource(__FILE__) / "config.yaml";
}

} // namespace

int main(int argc, char** argv) {
    PetscCallAbort(PETSC_COMM_WORLD,
                   PetscInitialize(&argc, &argv, nullptr,
                                   "MMS1TSOMCompact [config.yaml] -- verification of the compact TSOM model"));

    int exitCode = 0;
    try {
        const std::filesystem::path cfgPath = configPath(argc, argv);
        const Config cfg = readConfig(cfgPath);
        bgc::ensureDirectory(cfg.outputDir);
        PetscPrintf(PETSC_COMM_WORLD, "MMS1TSOMCompact config: %s\n", cfgPath.string().c_str());

        CheckLog log;
        checkConstants(log);
        PetscCallAbort(PETSC_COMM_WORLD, runMMS(cfg.mms, cfg.outputDir, log));
        PetscCallAbort(PETSC_COMM_WORLD, runConservation(cfg.conservation, log));
        PetscCallAbort(PETSC_COMM_WORLD, runFickianLimit(cfg.fickian, cfg.outputDir, log));

        PetscPrintf(PETSC_COMM_WORLD, "\nMMS1TSOMCompact: %d failure(s). Output: %s\n",
                    log.failures, cfg.outputDir.string().c_str());
        exitCode = log.failures == 0 ? 0 : 1;
    } catch (const std::exception& ex) {
        PetscPrintf(PETSC_COMM_WORLD, "\nERROR: %s\n", ex.what());
        exitCode = 1;
    }

    PetscCallAbort(PETSC_COMM_WORLD, PetscFinalize());
    return exitCode;
}
