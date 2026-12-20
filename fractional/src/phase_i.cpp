// Phase I: inverse problem with the CDX2 residence times (dwell.hpp), solved with the GRIPP atlas
// (gripp::atlas::PsiAtlas) in rounds (item 5):
//   T^2 of round 1 = smallest ||r||^2 among random points of the box; each round runs PsiAtlas with
//   tau = 1 and NoiseLevel::declared(T), keeps R2min, the smallest refined ||r||^2, and sets
//   T^2 = R2min + chi^2_95(p); stop when R2min of a round fell by less than stop_drop (that round already
//   used T^2 = previous R2min + chi^2), at most max_rounds; everything repeated with each seed.
//   Criteria I1-I9 of the phase.
//
//   frac_phase_i <config.yaml> <output_dir>
#include "fractional/dwell.hpp"
#include "fractional/lattice.hpp"
#include "fractional/particles.hpp"
#include "fractional/record.hpp"

#include <gripp/atlas/atlas.hpp>
#include <gripp/atlas/noise_level.hpp>
#include <gripp/derivatives/linearisation_check.hpp>
#include <gripp/derivatives/residual_linearisation.hpp>
#include <gripp/evaluation/evaluator.hpp>
#include <gripp/evaluation/parameterised_evaluator.hpp>
#include <gripp/models/model_context.hpp>
#include <gripp/objectives/residual_formulation.hpp>
#include <gripp/observations/observation_set.hpp>
#include <gripp/optimisation/optimisation_problem.hpp>
#include <gripp/parameters/parameter_mapping.hpp>
#include <gripp/parameters/parameter_registry.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifndef FRAC_GRIPP_COMMIT
#error "FRAC_GRIPP_COMMIT must be defined"
#endif

namespace {

namespace fs = std::filesystem;
namespace ga = gripp::atlas;
using namespace frac::dwell;

std::string fmt(double x, int digits = 17) {
    std::ostringstream s;
    s << std::setprecision(digits) << x;
    return s.str();
}

std::uint64_t label_hash(const std::string& s) {
    std::uint64_t h = 1469598103934665603ULL;
    for (const unsigned char c : s) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    return h;
}

unsigned g_threads = 1;

void parallel_for(std::size_t count, const std::function<void(std::size_t)>& f) {
    std::atomic<std::size_t> next{0};
    std::exception_ptr error;
    std::mutex m;
    const auto worker = [&]() {
        for (std::size_t i = next++; i < count; i = next++) {
            try {
                f(i);
            } catch (...) {
                const std::lock_guard<std::mutex> lock(m);
                if (!error) error = std::current_exception();
            }
        }
    };
    std::vector<std::thread> pool;
    for (unsigned k = 1; k < g_threads; ++k) pool.emplace_back(worker);
    worker();
    for (auto& t : pool) t.join();
    if (error) std::rethrow_exception(error);
}

// ------------------------------------------------------------------------------------- GRIPP adapter

// Registry members: at most 10 parameters (N = 5 rates).
struct Params {
    double p0{}, p1{}, p2{}, p3{}, p4{}, p5{}, p6{}, p7{}, p8{}, p9{};
};
constexpr std::array<double Params::*, 10> kMembers{&Params::p0, &Params::p1, &Params::p2, &Params::p3, &Params::p4,
                                                    &Params::p5, &Params::p6, &Params::p7, &Params::p8, &Params::p9};

// Output of the model: the deviance residuals of item 4 (observation 0, standard deviation 1).
struct Adapter {
    const Spec* spec = nullptr;
    const std::vector<Condition>* data = nullptr;
    const std::vector<Group>* groups = nullptr;
    int M = 32;

    gripp::models::ForwardStatus evaluate(const Params& P, std::span<double> y) const {
        Vec p(spec->size());
        for (std::size_t i = 0; i < p.size(); ++i) p[i] = P.*kMembers[i];
        Vec r;
        residuals(*spec, p, *data, *groups, M, r);
        for (std::size_t k = 0; k < r.size(); ++k) {
            if (!std::isfinite(r[k]))
                return gripp::models::ForwardStatus::failure(gripp::models::ForwardErrorCode::invalid_output,
                                                             gripp::models::ModelRecovery::ready);
            y[k] = r[k];
        }
        return {};
    }
};

// Owns everything a ResidualProblem borrows (as in GRIPP's tests).
struct Stack {
    Adapter model;
    gripp::parameters::ParameterRegistry<Params> registry;
    std::unique_ptr<gripp::parameters::ParameterMapping<Params>> mapping;
    gripp::observations::ObservationSet observations;
    std::unique_ptr<gripp::models::ModelContext<Adapter>> context;
    std::unique_ptr<gripp::evaluation::Evaluator<Adapter>> evaluator;
    Params workspace{};
    std::unique_ptr<gripp::evaluation::ParameterisedEvaluator<Adapter, Params>> execution;
    std::unique_ptr<gripp::objectives::ResidualFormulation> formulation;
    std::unique_ptr<gripp::derivatives::ResidualLinearisation<Adapter, Params>> linearisation;

    Stack(const Spec& s, const std::vector<Condition>& d, const std::vector<Group>& g, int M) {
        model = {&s, &d, &g, M};
        if (s.size() > kMembers.size()) throw std::invalid_argument("too many parameters");
        for (std::size_t i = 0; i < s.size(); ++i) {
            // the initial value does not influence the atlas; GRIPP needs it non-zero
            double mid = 0.5 * (s.lo[i] + s.hi[i]);
            if (mid == 0.0) mid = s.lo[i] + 0.25 * (s.hi[i] - s.lo[i]);
            registry.add(s.names[i], kMembers[i]).initial(mid).bounds(s.lo[i], s.hi[i]);
        }
        registry.prepare();
        mapping = std::make_unique<gripp::parameters::ParameterMapping<Params>>(registry);
        for (std::size_t k = 0; k < g.size(); ++k) observations.add("r" + std::to_string(k), 0.0);
        observations.prepare();
        context = std::make_unique<gripp::models::ModelContext<Adapter>>(model);
        evaluator = std::make_unique<gripp::evaluation::Evaluator<Adapter>>(*context, g.size());
        execution = std::make_unique<gripp::evaluation::ParameterisedEvaluator<Adapter, Params>>(*evaluator, *mapping,
                                                                                                 workspace);
        formulation = std::make_unique<gripp::objectives::ResidualFormulation>(observations, Vec(g.size(), 1.0));
        if (!context->open()) throw std::runtime_error("GRIPP model context did not open");
        gripp::derivatives::FiniteDifferenceOptions fd;
        fd.scheme = gripp::derivatives::FiniteDifferenceScheme::central;
        linearisation = std::make_unique<gripp::derivatives::ResidualLinearisation<Adapter, Params>>(
            *execution, *formulation, gripp::derivatives::JacobianSource::finite_differences, fd);
    }
    Stack(const Stack&) = delete;
    Stack& operator=(const Stack&) = delete;
    ~Stack() {
        if (context) (void)context->close();
    }
    [[nodiscard]] auto problem() {
        return gripp::optimisation::ResidualProblem<gripp::derivatives::ResidualLinearisation<Adapter, Params>, Params>{
            *linearisation, *mapping, gripp::optimisation::BoundSelection::physical};
    }
    [[nodiscard]] Vec physical(std::span<const double> z) const {
        Vec p(z.size());
        mapping->denormalise(z, p);
        return p;
    }
    [[nodiscard]] Vec solver(const Vec& p) const {
        Vec z(p.size());
        mapping->normalise(p, z);
        return z;
    }
};

// ------------------------------------------------------------------------------------- item 5

struct AtlasSettings {
    int initialPoints = 200;
    double chiProbability = 0.95, stopDrop = 0.02;
    int maxRounds = 12;
    std::size_t livePoints = 200;
};

struct Range {
    double lo = std::numeric_limits<double>::infinity(), hi = -std::numeric_limits<double>::infinity();
    void add(double x) {
        lo = std::min(lo, x);
        hi = std::max(hi, x);
    }
};

struct Fit {
    Vec best;
    double R2 = std::numeric_limits<double>::infinity();
    int rounds = 0;
    Vec T2, R2rounds;
    double lastT2 = 0.0;
    std::vector<Range> region;     // per parameter, samples of {R <= T} of the last round, all basins
    std::vector<Range> timeRegion; // typical times over the same samples
    std::size_t basins = 0, certified = 0, regionSamples = 0;
    double directions = std::numeric_limits<double>::quiet_NaN(), directionsSe = std::numeric_limits<double>::quiet_NaN();
    std::string message;
    double seconds = 0.0;
};

double chi2(double dof, double p) { return ga::chi_square_quantile(dof, p); }

Fit fit_rounds(const Spec& s, const std::vector<Condition>& data, const std::vector<Group>& g, int M, std::uint64_t seed,
               const AtlasSettings& A) {
    const auto c0 = std::chrono::steady_clock::now();
    Fit F;
    Stack stack(s, data, g, M);
    const std::size_t n = s.size();
    const double chi = chi2(static_cast<double>(n), A.chiProbability);
    // T^2 of round 1: smallest ||r||^2 among random points of the box
    frac::particles::Random r(frac::particles::derive_seed(seed, label_hash("initial " + s.name), 0));
    double T2 = std::numeric_limits<double>::infinity();
    Vec rr;
    for (int k = 0; k < A.initialPoints; ++k) {
        Vec p(n);
        for (std::size_t i = 0; i < n; ++i) p[i] = s.lo[i] + (s.hi[i] - s.lo[i]) * r.open_unit();
        residuals(s, p, data, g, M, rr);
        const double q = squared_norm(rr);
        if (std::isfinite(q) && q < T2) {
            T2 = q;
            F.best = p;
            F.R2 = q;
        }
    }
    double previous = std::numeric_limits<double>::infinity();
    for (int round = 1; round <= A.maxRounds; ++round) {
        ga::AtlasOptions options;
        options.noise = ga::NoiseLevel::declared(std::sqrt(T2));
        options.tau = 1.0;
        options.keep_samples = true;
        options.sampling.live_points = A.livePoints;
        options.sampling.seed = frac::particles::derive_seed(seed, label_hash("atlas " + s.name), static_cast<std::uint64_t>(round));
        ga::PsiAtlas method(options);
        auto problem = stack.problem();
        const Vec z0 = stack.solver(F.best);
        const ga::AtlasResult atlas = method.run(problem, z0);
        F.T2.push_back(T2);
        ++F.rounds;
        if (atlas.basins.empty()) {
            F.message = "round " + std::to_string(round) + ": " + atlas.summary.message;
            F.R2rounds.push_back(std::numeric_limits<double>::quiet_NaN());
            break;
        }
        // R2min: refined points and lowest samples of every basin
        double R2min = std::numeric_limits<double>::infinity();
        Vec bestRound;
        std::size_t bestBasin = 0;
        for (std::size_t b = 0; b < atlas.basins.size(); ++b) {
            const auto& basin = atlas.basins[b];
            if (basin.refinement.has_solution() && 2.0 * basin.refinement.data_objective < R2min) {
                R2min = 2.0 * basin.refinement.data_objective;
                bestRound = stack.physical(basin.refinement.coordinates);
                bestBasin = b;
            }
            if (basin.birth * basin.birth < R2min) {
                R2min = basin.birth * basin.birth;
                bestRound = stack.physical(basin.best_sample);
                bestBasin = b;
            }
        }
        F.R2rounds.push_back(R2min);
        if (R2min < F.R2) {
            F.R2 = R2min;
            F.best = bestRound;
        }
        // region of this round (kept: the last round's is reported)
        F.lastT2 = T2;
        F.region.assign(n, Range{});
        F.timeRegion.clear();
        F.regionSamples = 0;
        const auto& run = atlas.samples;
        for (std::size_t i = 0; i < run.size(); ++i) {
            if (run.kinds[i] == ga::SampleKind::dead || atlas.basin_of_sample[i] == ga::MergeTree::npos) continue;
            const Vec p = stack.physical(std::span<const double>(run.coordinates).subspan(i * n, n));
            for (std::size_t k = 0; k < n; ++k) F.region[k].add(p[k]);
            const Vec T = typical_times(s, p);
            if (F.timeRegion.size() < T.size()) F.timeRegion.resize(T.size());
            for (std::size_t k = 0; k < T.size(); ++k) F.timeRegion[k].add(T[k]);
            ++F.regionSamples;
        }
        F.basins = atlas.basins.size();
        F.certified = atlas.certified_count();
        F.directions = atlas.basins[bestBasin].resolution.directions;
        F.directionsSe = atlas.basins[bestBasin].resolution.standard_error;
        F.message = atlas.summary.message;
        const bool stop = round > 1 && previous - R2min < A.stopDrop;
        previous = std::min(previous, R2min);
        if (stop) break;
        T2 = F.R2 + chi;
    }
    F.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
    return F;
}

// ------------------------------------------------------------------------------------- helpers

Boxes read_boxes(const YAML::Node& b) {
    const auto pair = [&](const char* k) { return b[k].as<Vec>(); };
    Boxes x{};
    x.alphaLo = pair("alpha")[0];
    x.alphaHi = pair("alpha")[1];
    x.lnRhoLo = std::log(pair("rho")[0]);
    x.lnRhoHi = std::log(pair("rho")[1]);
    x.thetaLo = pair("theta")[0];
    x.thetaHi = pair("theta")[1];
    x.lnDtauLo = std::log(pair("Dtau")[0]);
    x.lnDtauHi = std::log(pair("Dtau")[1]);
    x.lnBetaLo = std::log(pair("beta")[0]);
    x.lnBetaHi = std::log(pair("beta")[1]);
    x.gammaLo = pair("gamma")[0];
    x.gammaHi = pair("gamma")[1];
    x.lnTauLo = pair("ln_tau")[0];
    x.lnTauHi = pair("ln_tau")[1];
    x.lnALo = pair("ln_a")[0];
    x.lnAHi = pair("ln_a")[1];
    x.lnK1Lo = pair("ln_k_N1")[0];
    x.lnK1Hi = pair("ln_k_N1")[1];
    x.lnKSlowLo = pair("ln_k1")[0];
    x.lnKSlowHi = pair("ln_k1")[1];
    x.gapLo = pair("gap_N2")[0];
    x.gapHi2 = pair("gap_N2")[1];
    x.gapHi3 = pair("gap_N3up")[1];
    x.lnWLo = pair("ln_w_ratio")[0];
    x.lnWHi = pair("ln_w_ratio")[1];
    if (pair("gap_N3up")[0] != x.gapLo) throw std::invalid_argument("gap lower bounds must agree");
    return x;
}

Spec spec_from_name(const std::string& name, const Boxes& b) {
    if (name == "TSOM") return make_spec(Kind::tsom, 0, std::numeric_limits<double>::quiet_NaN(), b);
    if (name == "BGC") return make_spec(Kind::bgc, 0, std::numeric_limits<double>::quiet_NaN(), b);
    if (name == "fractional") return make_spec(Kind::fractional, 0, std::numeric_limits<double>::quiet_NaN(), b);
    if (name.rfind("N=", 0) == 0) return make_spec(Kind::rates, std::stoi(name.substr(2)), std::numeric_limits<double>::quiet_NaN(), b);
    throw std::invalid_argument("unknown model " + name);
}

std::string params_text(const Spec& s, const Vec& p) {
    std::ostringstream o;
    o << std::setprecision(17);
    for (std::size_t i = 0; i < s.size(); ++i) o << (i ? ";" : "") << s.names[i] << '=' << p[i];
    return o.str();
}

// Commas of a free-text cell become semicolons (resultado tables are not quoted).
std::string csv_safe(std::string s) {
    std::replace(s.begin(), s.end(), ',', ';');
    return s;
}

std::string times_text(const Vec& T) {
    std::ostringstream o;
    o << std::setprecision(17);
    for (std::size_t i = 0; i < T.size(); ++i) o << (i ? ";" : "") << T[i];
    return o.str();
}

// Natural parameters of the synthetic truths (configuration) -> registry layout.
Vec truth_params(const Spec& s, const YAML::Node& t) {
    if (s.kind == Kind::tsom)
        return {t["alpha"].as<double>(), std::log(t["rho"].as<double>()), t["theta"].as<double>(),
                std::log(t["Dtau"].as<double>()), std::log(t["a"].as<double>())};
    if (s.kind == Kind::bgc)
        return {std::log(t["beta"].as<double>()), std::log(t["Dtau"].as<double>()), std::log(t["a"].as<double>())};
    if (s.kind == Kind::fractional)
        return {t["gamma"].as<double>(), std::log(t["tau"].as<double>()), std::log(t["a"].as<double>())};
    throw std::invalid_argument("no synthetic truth for " + s.name);
}

// Synthetic counts: N_c durations drawn from P_c (item 2 classes j = 1..J).
std::vector<Condition> synthetic(const Spec& s, const Vec& p, const std::vector<Condition>& data, int M,
                                 frac::particles::Random& r) {
    std::vector<Vec> lnP;
    log_curve(s, p, data, M, lnP);
    std::vector<Condition> out = data;
    for (std::size_t c = 0; c < data.size(); ++c) {
        auto& C = out[c];
        std::fill(C.n.begin(), C.n.end(), 0);
        const auto& v = lnP[c];  // decreasing, v[0] = 0
        for (long long q = 0; q < C.N; ++q) {
            const double lu = std::log(r.open_unit());
            // largest j with ln P(j) >= ln U (duration >= j), capped at J
            std::size_t lo = 0, hi = v.size() - 1;
            if (v[hi] >= lu) {
                lo = hi;
            } else {
                while (hi - lo > 1) {
                    const std::size_t mid = (lo + hi) / 2;
                    (v[mid] >= lu ? lo : hi) = mid;
                }
            }
            ++C.n[lo + 1];
        }
    }
    return out;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_i <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_i", argv[1], argv[2]);
        run.csv_name("ajustes.csv");
        const YAML::Node& cfg = run.config();
        const auto seeds = cfg["seeds"].as<std::vector<std::uint64_t>>();
        const auto synthSeed = cfg["synthetic_seed"].as<std::uint64_t>();
        {
            std::ostringstream s;
            for (std::size_t i = 0; i < seeds.size(); ++i) s << (i ? ", " : "") << seeds[i];
            s << " (atlas); " << synthSeed << " (synthetic data, I3)";
            run.seed(s.str());
        }
        g_threads = cfg["threads"].as<unsigned>();
        if (g_threads == 0) g_threads = std::max(1u, std::thread::hardware_concurrency());
        run.info("threads", std::to_string(g_threads));
        run.info("gripp_commit", FRAC_GRIPP_COMMIT);
        const int M = cfg["laplace_nodes"].as<int>();
        const YAML::Node C = cfg["criteria"];
        std::ofstream ver(run.out_dir() / "verificacao.csv");
        ver << std::setprecision(17) << "test,case,quantity,value,reference,difference\n";

        // ------------------------------------------------------------------ data (item 2), I1
        const YAML::Node D = cfg["data"];
        const fs::path zip = D["zip"].as<std::string>(), tracks = D["tracks"].as<std::string>();
        run.info("data_zip", zip.string());
        run.info("data_zip_sha256", sha256_file(zip));
        run.info("data_tracks", tracks.string());
        const YAML::Node dup = D["duplicate"];
        {
            const fs::path f = tracks / dup["folder"].as<std::string>();
            const bool same = same_cells(f / dup["copy_of"].as<std::string>(), f / dup["remove"].as<std::string>());
            run.check_at_least("I1: " + dup["remove"].as<std::string>() + " of " + dup["folder"].as<std::string>() +
                                   " is an exact copy of " + dup["copy_of"].as<std::string>() + " (1 = yes)",
                               same ? 1.0 : 0.0, 1.0);
            if (!same) throw std::runtime_error("the duplicate cell is not an exact copy; nothing removed");
        }
        std::vector<Condition> data;
        for (const auto& c : D["conditions"]) {
            const std::string folder = c["folder"].as<std::string>();
            std::vector<std::string> skip;
            if (folder == dup["folder"].as<std::string>()) skip.push_back(dup["remove"].as<std::string>());
            data.push_back(load_condition(tracks / folder, folder, c["dt"].as<double>(), c["J"].as<int>(), skip));
        }
        const YAML::Node E = D["expected"];
        const auto expTracks = E["tracks"].as<std::vector<long long>>();
        const auto expBound = E["still_bound"].as<std::vector<long long>>();
        long long total = 0;
        for (std::size_t c = 0; c < data.size(); ++c) {
            const auto& X = data[c];
            total += X.N;
            run.check_order("I1: tracks with j >= 1 in " + X.name, static_cast<double>(X.N), static_cast<double>(expTracks[c]), 0.0);
            run.check_order("I1: still bound at J in " + X.name, static_cast<double>(X.n.back()),
                            static_cast<double>(expBound[c]), 0.0);
            run.info("tracks_" + X.name, std::to_string(X.N));
            run.info("cells_" + X.name, std::to_string(X.cells));
            run.info("still_bound_" + X.name, std::to_string(X.n.back()));
        }
        const std::vector<Group> groups = merge_classes(data);
        run.check_order("I1: residuals after merging empty classes", static_cast<double>(groups.size()),
                        E["residuals"].as<double>(), 0.0);
        const double lnLsat = saturated_loglik(data, groups);
        run.check_order("I1: lnL_sat", lnLsat, E["lnL_sat"].as<double>(), E["lnL_sat_tolerance"].as<double>());
        run.info("lnL_sat", fmt(lnLsat));
        const double lnN = std::log(static_cast<double>(total));

        // ------------------------------------------------------------------ models
        const Boxes boxes = read_boxes(cfg["boxes"]);
        std::vector<Spec> specs;
        for (const auto& m : cfg["models"].as<std::vector<std::string>>()) specs.push_back(spec_from_name(m, boxes));
        std::vector<Spec> thetaSpecs;
        for (const double th : cfg["theta_fixed"].as<Vec>()) thetaSpecs.push_back(make_spec(Kind::tsom, 0, th, boxes));

        // ------------------------------------------------------------------ I2 lnL by the residual
        {
            const YAML::Node c = C["I2"];
            const int points = c["points"].as<int>();
            const double muMin = c["mu_min"].as<double>();
            for (const auto& s : specs) {
                frac::particles::Random r(frac::particles::derive_seed(synthSeed, label_hash("I2 " + s.name), 0));
                double worst = 0.0;
                int done = 0;
                for (int attempt = 0; done < points && attempt < 1000 * points; ++attempt) {
                    Vec p(s.size());
                    for (std::size_t i = 0; i < p.size(); ++i) p[i] = s.lo[i] + (s.hi[i] - s.lo[i]) * r.open_unit();
                    std::vector<Vec> lnP;
                    log_curve(s, p, data, M, lnP);
                    Vec mu;
                    class_means(data, groups, lnP, mu);
                    bool ok = true;
                    double direct = 0.0;
                    for (std::size_t k = 0; k < groups.size() && ok; ++k) {
                        if (groups[k].n == 0) continue;
                        ok = mu[k] > muMin;
                        direct += static_cast<double>(groups[k].n) * std::log(mu[k] / static_cast<double>(data[groups[k].cond].N));
                    }
                    if (!ok) continue;
                    Vec rr;
                    residuals(s, p, data, groups, M, rr);
                    const double byResidual = lnLsat - 0.5 * squared_norm(rr);
                    const double rel = std::fabs(byResidual - direct) / std::fabs(direct);
                    worst = std::max(worst, rel);
                    ver << "I2," << s.name << ",lnL by the residual vs direct," << byResidual << ',' << direct << ',' << rel << '\n';
                    ++done;
                }
                run.check_order("I2 " + s.name + ": points drawn", done, points, 0.0);
                run.check_below("I2 " + s.name + ": max relative difference of lnL (residual vs direct)", worst,
                                c["tolerance"].as<double>());
            }
        }

        // ------------------------------------------------------------------ I3 s of the TSOM against the lattice rule
        {
            const YAML::Node c = C["I3"];
            const auto particles = c["particles"].as<std::uint64_t>(), chunk = c["chunk"].as<std::uint64_t>();
            const double zMax = c["z_max"].as<double>();
            std::size_t index = 0;
            for (const auto& e : c["cases"]) {
                const Vec v = e.as<Vec>();
                const double alpha = v[0], rho = v[1], theta = v[2];
                const frac::lattice::Rule R{{alpha}, {rho}, theta};
                R.validate();
                const double s = 1.0 - tsom_one_minus_s(alpha, rho, theta);
                const double sSpec = (1.0 - (1.0 - theta) * rho) * (1.0 - theta * rho) + (1.0 - theta) * rho * theta * alpha;
                run.check_below("I3 case " + std::to_string(index + 1) + ": s without cancellation = s of item 3",
                                std::fabs(s - sSpec), 1e-15);
                const std::size_t chunks = (particles + chunk - 1) / chunk;
                std::vector<std::uint64_t> kept(chunks);
                parallel_for(chunks, [&](std::size_t q) {
                    frac::particles::Random r(frac::particles::derive_seed(synthSeed, label_hash("I3") + index, q));
                    kept[q] = frac::lattice::survival_particles(R, 1, std::min(chunk, particles - q * chunk), r)[1];
                });
                std::uint64_t k = 0;
                for (const auto x : kept) k += x;
                const double phat = static_cast<double>(k) / static_cast<double>(particles);
                const auto z = [&](double ref) { return (phat - ref) / std::sqrt(ref * (1.0 - ref) / static_cast<double>(particles)); };
                const std::string id = "(alpha, rho, theta) = (" + fmt(alpha, 6) + ", " + fmt(rho, 6) + ", " + fmt(theta, 6) + ")";
                ver << "I3," << id << ",s by particles," << phat << ',' << s << ',' << z(s) << '\n';
                run.check_below("I3 " + id + ": |z| of s against the lattice rule", std::fabs(z(s)), zMax);
                if (index == 0) {
                    ver << "I3 planted s = 1 - rho," << id << ",s by particles," << phat << ',' << 1.0 - rho << ',' << z(1.0 - rho) << '\n';
                    run.check_at_least("I3 planted s = 1 - rho " + id + ": |z| detected", std::fabs(z(1.0 - rho)), zMax);
                }
                ++index;
            }
        }

        // ------------------------------------------------------------------ I4 BGC rule
        {
            const YAML::Node c = C["I4"];
            const int steps = c["steps"].as<int>();
            for (const double beta : c["betas"].as<Vec>()) {
                const std::size_t nodes = 2 * static_cast<std::size_t>(steps) + 5, mid = nodes / 2;
                Vec u(nodes, 0.0);
                u[mid] = 1.0;
                double worst = 0.0;
                for (int n = 1; n <= steps; ++n) {
                    Vec w(nodes, 0.0);
                    for (std::size_t x = 1; x + 1 < nodes; ++x) {
                        w[x] += (1.0 - beta) * u[x];
                        w[x - 1] += 0.5 * beta * u[x];
                        w[x + 1] += 0.5 * beta * u[x];
                    }
                    u.swap(w);
                    double msd = 0.0;
                    for (std::size_t x = 0; x < nodes; ++x) {
                        const double d = static_cast<double>(x) - static_cast<double>(mid);
                        msd += d * d * u[x];
                    }
                    worst = std::max(worst, std::fabs(msd / (beta * n) - 1.0));
                }
                ver << "I4,beta=" << beta << ",max relative difference of the MSD from beta n," << worst << ",0," << worst << '\n';
                run.check_below("I4 beta=" + fmt(beta, 6) + ": MSD of the BGC rule = beta n, max relative difference over " +
                                    std::to_string(steps) + " steps",
                                worst, c["tolerance"].as<double>());
            }
        }

        // ------------------------------------------------------------------ I5 E_gamma, gamma = 0.5
        {
            const YAML::Node c = C["I5"];
            const int count = c["count"].as<int>();
            const double lo = std::log10(c["r_min"].as<double>()), hi = std::log10(c["r_max"].as<double>());
            const MittagLeffler ml(0.5, M);
            // exp(x^2) erfc(x): directly for x < 5, continued fraction (modified Lentz) above
            const auto erfcx = [](double x) {
                if (x < 5.0) return std::exp(x * x) * std::erfc(x);
                // erfc(x) exp(x^2) = (1/sqrt(pi)) / (x + (1/2)/(x + 1/(x + (3/2)/(x + 2/(x + ...)))))
                const double tiny = 1e-300;
                double f = x, Cc = x, Dd = 0.0;
                for (int k = 1; k < 500; ++k) {
                    const double ak = 0.5 * k;
                    Dd = x + ak * Dd;
                    Dd = Dd == 0.0 ? tiny : Dd;
                    Cc = x + ak / Cc;
                    Cc = Cc == 0.0 ? tiny : Cc;
                    Dd = 1.0 / Dd;
                    const double delta = Cc * Dd;
                    f *= delta;
                    if (std::fabs(delta - 1.0) < 1e-16) break;
                }
                return 1.0 / (std::sqrt(std::numbers::pi) * f);
            };
            double worst = 0.0;
            for (int k = 0; k < count; ++k) {
                const double r = std::pow(10.0, lo + (hi - lo) * k / (count - 1));
                const double exact = erfcx(std::sqrt(r)), v = ml(r);
                const double rel = std::fabs(v / exact - 1.0);
                worst = std::max(worst, rel);
                ver << "I5,t/tau=" << r << ",E_0.5," << v << ',' << exact << ',' << rel << '\n';
            }
            run.check_below("I5: E_0.5 by Laplace vs exp(x^2) erfc(x), max relative difference", worst, c["tolerance"].as<double>());
        }

        // ------------------------------------------------------------------ item 5: atlas, all models and seeds
        const YAML::Node AT = cfg["atlas"];
        AtlasSettings AS;
        AS.initialPoints = AT["initial_points"].as<int>();
        AS.chiProbability = AT["chi2_probability"].as<double>();
        AS.stopDrop = AT["stop_drop"].as<double>();
        AS.maxRounds = AT["max_rounds"].as<int>();
        AS.livePoints = AT["live_points"].as<std::size_t>();
        std::vector<const Spec*> jobsSpec;
        std::vector<std::uint64_t> jobsSeed;
        for (const auto* list : {&specs, &thetaSpecs})
            for (const auto& s : *list)
                for (const auto sd : seeds) {
                    jobsSpec.push_back(&s);
                    jobsSeed.push_back(sd);
                }
        std::vector<Fit> fits(jobsSpec.size());
        {
            std::mutex out;
            parallel_for(jobsSpec.size(), [&](std::size_t k) {
                fits[k] = fit_rounds(*jobsSpec[k], data, groups, M, jobsSeed[k], AS);
                const std::lock_guard<std::mutex> lock(out);
                std::cout << jobsSpec[k]->name << " seed " << jobsSeed[k] << ": lnL " << lnLsat - 0.5 * fits[k].R2 << ", rounds "
                          << fits[k].rounds << ", " << fits[k].seconds << " s" << std::endl;
            });
        }
        const auto lnL = [&](const Fit& f) { return lnLsat - 0.5 * f.R2; };

        // ajustes.csv, regiao.csv, theta.csv; I6, I7, I9; linearisation check at the best point
        std::vector<std::vector<std::string>> table;
        std::ofstream reg(run.out_dir() / "regiao.csv");
        reg << std::setprecision(17) << "model,quantity,minimum,maximum,box_lower,box_upper,samples,T2\n";
        std::ofstream thetaOut(run.out_dir() / "theta.csv");
        thetaOut << std::setprecision(17) << "theta,seed,lnL,BIC,parameters,typical_time,best_of_seeds\n";
        std::map<std::string, std::pair<const Spec*, Vec>> bestOf;  // per model, the best parameters over seeds
        const YAML::Node py = C["I7"]["python_lnL"];
        for (std::size_t k0 = 0; k0 < jobsSpec.size(); k0 += seeds.size()) {
            const Spec& s = *jobsSpec[k0];
            std::size_t best = k0;
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            for (std::size_t k = k0; k < k0 + seeds.size(); ++k) {
                if (fits[k].R2 < fits[best].R2) best = k;
                lo = std::min(lo, lnL(fits[k]));
                hi = std::max(hi, lnL(fits[k]));
            }
            const double p = static_cast<double>(s.size());
            for (std::size_t k = k0; k < k0 + seeds.size(); ++k) {
                const Fit& f = fits[k];
                std::ostringstream t2, r2;
                t2 << std::setprecision(10);
                r2 << std::setprecision(10);
                for (std::size_t i = 0; i < f.T2.size(); ++i) {
                    t2 << (i ? ";" : "") << f.T2[i];
                    r2 << (i ? ";" : "") << f.R2rounds[i];
                }
                const std::vector<std::string> row{s.name, std::to_string(jobsSeed[k]), fmt(p), fmt(lnL(f)),
                                                   fmt(-2.0 * lnL(f) + p * lnN), params_text(s, f.best), times_text(typical_times(s, f.best)),
                                                   std::to_string(f.rounds), t2.str(), r2.str(), std::to_string(f.basins),
                                                   std::to_string(f.certified), fmt(f.directions), fmt(f.directionsSe),
                                                   k == best ? "yes" : "no", fmt(f.seconds, 6), csv_safe(f.message)};
                if (s.fixed_theta())
                    thetaOut << s.thetaFixed << ',' << jobsSeed[k] << ',' << lnL(f) << ',' << -2.0 * lnL(f) + p * lnN << ",\""
                             << params_text(s, f.best) << "\"," << times_text(typical_times(s, f.best)) << ','
                             << (k == best ? "yes" : "no") << '\n';
                else
                    table.push_back(row);
            }
            if (!s.fixed_theta()) bestOf[s.name] = {&s, fits[best].best};
            // region of the best seed's last round
            const Fit& fb = fits[best];
            for (std::size_t i = 0; i < s.size(); ++i)
                reg << s.name << ',' << s.names[i] << ',' << fb.region[i].lo << ',' << fb.region[i].hi << ',' << s.lo[i] << ','
                    << s.hi[i] << ',' << fb.regionSamples << ',' << fb.lastT2 << '\n';
            for (std::size_t i = 0; i < fb.timeRegion.size(); ++i)
                reg << s.name << ",typical_time" << (fb.timeRegion.size() > 1 ? "_" + std::to_string(i + 1) : "") << ','
                    << fb.timeRegion[i].lo << ',' << fb.timeRegion[i].hi << ",,," << fb.regionSamples << ',' << fb.lastT2 << '\n';
            // I6
            run.check_below("I6 " + s.name + ": lnL of the seeds within", hi - lo, C["I6"]["tolerance"].as<double>());
            // I7
            if (!s.fixed_theta()) {
                const double ref = py[s.name].as<double>();
                const double d = lnL(fb) - ref;
                ver << "I7," << s.name << ",lnL C++ vs Python," << lnL(fb) << ',' << ref << ',' << d << '\n';
                run.check_below("I7 " + s.name + ": |lnL C++ - lnL Python| (C++ - Python = " + fmt(d, 6) + ")", std::fabs(d),
                                C["I7"]["tolerance"].as<double>());
            }
            // I9
            if (s.kind == Kind::rates && s.N >= 2) {
                double closest = std::numeric_limits<double>::infinity();
                for (std::size_t i = 0; i < s.size(); ++i) {
                    const double w = s.hi[i] - s.lo[i];
                    closest = std::min({closest, (fb.best[i] - s.lo[i]) / w, (s.hi[i] - fb.best[i]) / w});
                }
                run.check_at_least("I9 " + s.name + ": smallest distance of a best parameter to the box (fraction of the width)",
                                   closest, C["I9"]["min_fraction"].as<double>());
            }
            // derivatives: check_linearisation at the best point (moved inside the box if on a bound)
            {
                Stack stack(s, data, groups, M);
                Vec q = fb.best;
                const double inset = C["linearisation"]["inset"].as<double>();
                for (std::size_t i = 0; i < q.size(); ++i)
                    q[i] = std::clamp(q[i], s.lo[i] + inset * (s.hi[i] - s.lo[i]), s.hi[i] - inset * (s.hi[i] - s.lo[i]));
                const Vec z = stack.solver(q);
                if (!stack.linearisation->linearise(z)) throw std::runtime_error("linearisation failed at the best point");
                gripp::derivatives::LinearisationCheckOptions lo2;
                const auto chk = gripp::derivatives::check_linearisation(*stack.linearisation, z, lo2);
                ver << "linearisation," << s.name << ",worst tangent error," << chk.worst_tangent_error << ','
                    << lo2.tangent_tolerance << ",\n";
                ver << "linearisation," << s.name << ",worst adjoint error," << chk.worst_adjoint_error << ','
                    << lo2.adjoint_tolerance << ",\n";
                run.check_below("check_linearisation " + s.name + ": worst tangent error", chk.worst_tangent_error,
                                lo2.tangent_tolerance);
                run.check_below("check_linearisation " + s.name + ": worst adjoint error", chk.worst_adjoint_error,
                                lo2.adjoint_tolerance);
            }
        }

        // ------------------------------------------------------------------ curvas.csv
        {
            std::ofstream cv(run.out_dir() / "curvas.csv");
            cv << std::setprecision(17) << "condition,j,t,source,P\n";
            const int points = cfg["curves"]["points"].as<int>();
            for (std::size_t c = 0; c < data.size(); ++c) {
                const auto& X = data[c];
                std::vector<int> js;
                for (int k = 0; k < points; ++k) {
                    const int j = static_cast<int>(std::lround(std::exp(std::log(static_cast<double>(X.J)) * k / (points - 1))));
                    if (js.empty() || j != js.back()) js.push_back(j);
                }
                // measured: share of tracks with duration >= j
                std::vector<long long> atLeast(static_cast<std::size_t>(X.J) + 2, 0);
                for (int j = X.J; j >= 1; --j) atLeast[static_cast<std::size_t>(j)] = atLeast[static_cast<std::size_t>(j) + 1] + X.n[static_cast<std::size_t>(j)];
                for (const int j : js)
                    cv << X.name << ',' << j << ',' << j * X.dt << ",measured,"
                       << static_cast<double>(atLeast[static_cast<std::size_t>(j)]) / static_cast<double>(X.N) << '\n';
                for (const auto& [name, sp] : bestOf) {
                    std::vector<Vec> lnP;
                    log_curve(*sp.first, sp.second, data, M, lnP);
                    for (const int j : js)
                        cv << X.name << ',' << j << ',' << j * X.dt << ',' << name << ','
                           << std::exp(lnP[c][static_cast<std::size_t>(j - 1)]) << '\n';
                }
            }
        }

        // ------------------------------------------------------------------ I8 synthetic data
        {
            const YAML::Node c = C["I8"];
            const int reps = c["repetitions"].as<int>();
            std::vector<Spec> synthSpecs;
            std::vector<Vec> truths;
            for (const auto& e : c["truths"]) {
                synthSpecs.push_back(spec_from_name(e.first.as<std::string>(), boxes));
                truths.push_back(truth_params(synthSpecs.back(), e.second));
            }
            const std::size_t jobs = synthSpecs.size() * static_cast<std::size_t>(reps);
            Vec diff(jobs), r2true(jobs), r2min(jobs);
            std::vector<int> rounds(jobs);
            std::mutex out;
            parallel_for(jobs, [&](std::size_t k) {
                const std::size_t m = k / static_cast<std::size_t>(reps);
                const auto rep = static_cast<std::uint64_t>(k % static_cast<std::size_t>(reps));
                const Spec& s = synthSpecs[m];
                frac::particles::Random r(frac::particles::derive_seed(synthSeed, label_hash("I8 data " + s.name), rep));
                const auto sdata = synthetic(s, truths[m], data, M, r);
                const auto sg = merge_classes(sdata);
                Vec rr;
                residuals(s, truths[m], sdata, sg, M, rr);
                r2true[k] = squared_norm(rr);
                const Fit f = fit_rounds(s, sdata, sg, M, frac::particles::derive_seed(synthSeed, label_hash("I8 atlas " + s.name), rep), AS);
                r2min[k] = f.R2;
                rounds[k] = f.rounds;
                diff[k] = r2true[k] - f.R2;
                const std::lock_guard<std::mutex> lock(out);
                std::cout << "I8 " << s.name << " rep " << rep << ": ||r||^2(truth) - R2min = " << diff[k] << std::endl;
            });
            std::ofstream so(run.out_dir() / "sinteticos.csv");
            so << std::setprecision(17) << "model,repetition,R2_truth,R2min,difference,rounds\n";
            for (std::size_t m = 0; m < synthSpecs.size(); ++m) {
                const Spec& s = synthSpecs[m];
                const double limit = chi2(static_cast<double>(s.size()), c["chi2_probability"].as<double>());
                int within = 0;
                double lowest = std::numeric_limits<double>::infinity();
                for (int rep = 0; rep < reps; ++rep) {
                    const std::size_t k = m * static_cast<std::size_t>(reps) + static_cast<std::size_t>(rep);
                    so << s.name << ',' << rep << ',' << r2true[k] << ',' << r2min[k] << ',' << diff[k] << ',' << rounds[k] << '\n';
                    within += diff[k] <= limit;
                    lowest = std::min(lowest, diff[k]);
                }
                run.check_at_least("I8 " + s.name + ": repetitions with ||r||^2(truth) - R2min <= chi^2_95(" +
                                       std::to_string(s.size()) + ")",
                                   within, c["min_within"].as<double>());
                run.check_at_least("I8 " + s.name + ": smallest ||r||^2(truth) - R2min", lowest, c["floor"].as<double>());
            }
        }

        run.table({"model", "seed", "p", "lnL", "BIC", "parameters", "typical_time", "rounds", "T2_per_round",
                   "R2min_per_round", "basins", "certified", "resolved_directions", "resolved_directions_se",
                   "best_of_seeds", "seconds", "message"},
                  table);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_i: " << e.what() << '\n';
        return 2;
    }
}
