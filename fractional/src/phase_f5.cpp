// Phase F5: data of the figures. No fit of Phase F is redone (fit_records.hpp reads them back).
//   F5a  the true TSOM behind the two N = 1 fits of F1 (gamma = 0.7, ka = 1, t0 = 0.1, L = 3), by
//        tsom_run v1.0.0 and by the lattice rule (moments 0 and 2), against Eq. (12) with N = 1
//   F5b  prediction outside the window for the fractional fits of F3 (as F4)
//   F5c  curves of X, m, typical speed and the relative deviation of the time in motion, Eq. (15);
//        particle check of the mean of x^4 = 12 D^2 <A2>
//
//   frac_phase_f5 <config.yaml> <output_dir>
#include "fractional/fit_records.hpp"
#include "fractional/particles.hpp"
#include "fractional/record.hpp"
#include "fractional/tsom_io.hpp"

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

#ifndef FRAC_TSOM_RUN
#error "FRAC_TSOM_RUN (path of tsom_run) must be defined"
#endif
#ifndef FRAC_TSOM_COMMIT
#error "FRAC_TSOM_COMMIT must be defined"
#endif

namespace {

namespace fs = std::filesystem;
using frac::fit::Kind;
using frac::fit::Model;
using frac::fit::Quantity;
using frac::fit::Vec;
using cplx = std::complex<double>;

std::string fmt(double x, int digits = 17) {
    std::ostringstream s;
    s << std::setprecision(digits) << x;
    return s.str();
}

Vec log_times(double t0, double t1, int count) {
    Vec t;
    for (int k = 0; k < count; ++k) t.push_back(t0 * std::pow(t1 / t0, static_cast<double>(k) / (count - 1)));
    return t;
}

// ----------------------------------------------------------------------------------------- F5a

struct Lattice {
    double sigma, phi, theta, hl, alpha, rho, C, Dt, R;
};

// C = 1 - sigma theta (1 - theta), sigma C = (a + b) h_l -> sigma (smaller root);
// phi/Dt = b/(a + b), Dt = 1 - alpha C, alpha = sigma (1 - phi) -> phi = q (1 - sigma C)/(1 - q sigma C).
Lattice lattice_constants(double a, double b, double theta, double hl) {
    Lattice L{};
    L.theta = theta;
    L.hl = hl;
    const double c = theta * (1.0 - theta), k = (a + b) * hl;
    if (c == 0.0) {
        L.sigma = k;
    } else {
        const double disc = 1.0 - 4.0 * c * k;
        if (disc < 0.0) throw std::runtime_error("no lattice with sigma C = (a+b) h_l for theta = " + fmt(theta));
        L.sigma = 2.0 * k / (1.0 + std::sqrt(disc));  // = (1 - sqrt(disc))/(2c), without cancellation
    }
    L.C = 1.0 - L.sigma * c;
    const double q = b / (a + b), sc = L.sigma * L.C;
    L.phi = q * (1.0 - sc) / (1.0 - q * sc);
    L.alpha = L.sigma * (1.0 - L.phi);
    L.rho = L.sigma * L.phi;
    L.Dt = 1.0 - L.alpha * L.C;
    L.R = L.alpha * (1.0 - theta);
    return L;
}

struct Curve {
    Vec t, X, m;
};

// tsom_run: W, N cells, no-flux walls, Gaussian pulse at the centre; V0 = R Psi0 (or 0, planted).
// tau = S t, S = Df/(Dt W^2), dtau_l = h_l S. Runs from t = 0, each covering (previous end, its end].
Curve tsom_curve(const Lattice& L, double Df, const YAML::Node& cfg, const Vec& times, bool v0Zero, const fs::path& dir) {
    const double W = cfg["W"].as<double>();
    const auto N = cfg["cells"].as<std::size_t>();
    const double sd = cfg["pulse_sd"].as<double>() / W;
    const double S = Df / (L.Dt * W * W);
    const frac::Conversion c = frac::convert(L.sigma, L.phi, L.theta, L.hl * S);
    const double h = 1.0 / static_cast<double>(N);
    Vec psi0(N), v0(N);
    for (std::size_t i = 0; i < N; ++i) {
        const double x = (static_cast<double>(i) + 0.5) * h;
        psi0[i] = std::exp(-(x - 0.5) * (x - 0.5) / (2.0 * sd * sd));
        if (psi0[i] < 1e-300) psi0[i] = 0.0;  // subnormal values are refused by std::stod in tsom_run
        v0[i] = v0Zero ? 0.0 : c.R * psi0[i];
    }
    const auto variance = [&](const Vec& psi) {
        double m0 = 0.0, m1 = 0.0, m2 = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            const double x = (static_cast<double>(i) + 0.5) * h;
            m0 += psi[i];
            m1 += x * psi[i];
            m2 += x * x * psi[i];
        }
        return m2 / m0 - (m1 / m0) * (m1 / m0);
    };
    const double var0 = variance(psi0);
    Curve out;
    double tPrev = 0.0;
    int r = 0;
    for (const auto& run : cfg["runs"]) {
        const double step = run["step"].as<double>(), tEnd = run["t_end"].as<double>();
        const double dtau = step * S;
        const auto steps = static_cast<long long>(std::llround(tEnd / step));
        Vec snaps, tActual;
        for (const double t : times) {
            if (t <= tPrev || t > tEnd * (1.0 + 1e-12)) continue;
            const long long k = frac::tsom::snapshot_step(S * t, dtau);
            if (k < 1 || k > steps) continue;
            snaps.push_back(S * t);
            tActual.push_back(static_cast<double>(k) * step);
        }
        tPrev = tEnd;
        if (snaps.empty()) continue;
        const auto res = frac::tsom::run(FRAC_TSOM_RUN, c, L.hl * S, N, dtau, steps, snaps, psi0, v0,
                                         dir / ("run" + std::to_string(r++)));
        for (std::size_t k = 0; k < snaps.size(); ++k) {
            double M = 0.0, P = 0.0;
            for (std::size_t i = 0; i < N; ++i) {
                M += res.m[k][i];
                P += res.psi[k][i];
            }
            out.t.push_back(tActual[k]);
            out.X.push_back(W * W * (variance(res.psi[k]) - var0));
            out.m.push_back(M / (L.Dt * P));
        }
    }
    return out;
}

// Lattice rule, moments 0 and 2 of mobile U and retained V, start (1 - R, R); per step: exchange with
// fraction theta, jump of the mobile part (variance + 2), exchange with fraction 1 - theta.
// Exchange with fraction s: U' = (1 - s alpha) U + s rho V, V' = s alpha U + (1 - s rho) V.
// X = (second moment) Df h_l/Dt at t = k h_l, after step k; m = (mobile part just before the jump of step k)/Dt
// at t = (k - 1) h_l. The value of m at t = k h_l is therefore taken from step k + 1.
Curve lattice_curve(const Lattice& L, double Df, const Vec& times) {
    double U0 = 1.0 - L.R, V0 = L.R, U2 = 0.0, V2 = 0.0;
    const auto exchange = [&](double s) {
        const double u0 = (1.0 - s * L.alpha) * U0 + s * L.rho * V0, v0 = s * L.alpha * U0 + (1.0 - s * L.rho) * V0;
        const double u2 = (1.0 - s * L.alpha) * U2 + s * L.rho * V2, v2 = s * L.alpha * U2 + (1.0 - s * L.rho) * V2;
        U0 = u0;
        V0 = v0;
        U2 = u2;
        V2 = v2;
    };
    std::vector<long long> want;
    for (const double t : times) want.push_back(std::max(1LL, std::llround(t / L.hl)));
    Curve out;
    std::size_t j = 0;  // next instant whose X is recorded
    Vec pendingX;       // X recorded at step k, waiting for m from step k + 1
    for (long long k = 1; out.t.size() < want.size(); ++k) {
        exchange(L.theta);
        const double mobileBefore = U0;  // m at t = (k - 1) h_l
        for (std::size_t i = out.t.size(); i < j && want[i] == k - 1; ++i) {
            out.t.push_back(static_cast<double>(k - 1) * L.hl);
            out.X.push_back(pendingX[i]);
            out.m.push_back(mobileBefore / L.Dt);
        }
        U2 += 2.0 * U0;
        exchange(1.0 - L.theta);
        while (j < want.size() && want[j] == k) {
            pendingX.push_back((U2 + V2) * Df * L.hl / L.Dt);
            ++j;
        }
    }
    return out;
}

// ----------------------------------------------------------------------------------------- F5c

// Eq. (15): <A>^ = m^/s, <A2>^ = 2 m^^2/s, from the mobile-fraction transform m^ at the nodes.
void time_in_motion(const Model& mobileModel, const Vec& core, const frac::fit::TalbotGrid& grid, Vec& A, Vec& A2) {
    const auto& s = grid.nodes();
    const std::vector<cplx> m = frac::fit::transform(mobileModel, core, s);
    std::vector<cplx> FA(s.size()), FA2(s.size());
    for (std::size_t k = 0; k < s.size(); ++k) {
        FA[k] = m[k] / s[k];
        FA2[k] = 2.0 * m[k] * m[k] / s[k];
    }
    A = grid.invert(FA);
    A2 = grid.invert(FA2);
}

void parallel_for(unsigned threads, std::size_t count, const std::function<void(std::size_t)>& f) {
    std::atomic<std::size_t> next{0};
    const auto worker = [&]() {
        for (std::size_t i = next++; i < count; i = next++) f(i);
    };
    std::vector<std::thread> pool;
    for (unsigned k = 1; k < threads; ++k) pool.emplace_back(worker);
    worker();
    for (auto& t : pool) t.join();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_f5 <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_f5", argv[1], argv[2]);
        const YAML::Node& cfg = run.config();
        const auto seed = cfg["seed"].as<std::uint64_t>();
        run.seed(std::to_string(seed));
        unsigned threads = cfg["threads"].as<unsigned>();
        if (threads == 0) threads = std::max(1u, std::thread::hardware_concurrency());
        run.info("threads", std::to_string(threads));
        run.info("tsom_commit", FRAC_TSOM_COMMIT);
        run.info("tsom_run", FRAC_TSOM_RUN);
        const fs::path fdir = fs::path(argv[1]).parent_path() / cfg["phase_f_results"].as<std::string>();
        run.info("phase_f_results", fdir.lexically_normal().string());
        const auto F = frac::fit::read_phase_f(fdir, {"F1", "F3"});
        const int M = F.laplaceNodes;

        // Fits of F1 with the given generator, t0 and L.
        const YAML::Node sel = cfg["F1_fits"];
        const auto selected = [&](const frac::fit::FitRecord& r) {
            const auto g = frac::fit::key_values(r.generator, ' ');
            return r.caseId == "F1" && g.at("gamma") == sel["gamma"].as<double>() && g.at("ka") == sel["ka"].as<double>() &&
                   r.t0 == sel["t0"].as<double>() && r.L == sel["L"].as<double>();
        };

        // ------------------------------------------------------------------ F5a
        {
            const YAML::Node a5 = cfg["F5a"];
            const Vec times = log_times(a5["t_min"].as<double>(), a5["t_max"].as<double>(), a5["t_count"].as<int>());
            const double tCompare = a5["compare_from_t"].as<double>();
            std::ofstream out(run.out_dir() / "tsom_figura.csv");
            out << std::setprecision(17)
                << "fit,source,theta,h_l,sigma,phi,Dt,t,X,m,X_eq12,m_eq12,rel_X,rel_m\n";
            const fs::path work = run.out_dir() / "work";
            for (const auto& r : F.fits) {
                if (!selected(r) || r.modelName != "N=1") continue;
                const double a = std::exp(r.p[0]), b = std::exp(r.p[1]);
                const double Df = r.quantity == Quantity::msd ? std::exp(r.p[2]) : 1.0;
                const Model mX{Kind::rates, 1, Quantity::msd, 0}, mM{Kind::rates, 1, Quantity::mobile, 0};
                const auto compare = [&](const std::string& source, const Lattice& L, const Curve& c) {
                    const frac::fit::TalbotGrid grid(c.t, M);
                    const Vec X12 = frac::fit::values(mX, {std::log(a), std::log(b), std::log(Df)}, grid);
                    const Vec m12 = frac::fit::values(mM, {std::log(a), std::log(b)}, grid);
                    double worstX = 0.0, worstM = 0.0;
                    for (std::size_t k = 0; k < c.t.size(); ++k) {
                        const double rx = c.X[k] / X12[k] - 1.0, rm = c.m[k] / m12[k] - 1.0;
                        out << r.quantityName << ',' << source << ',' << L.theta << ',' << L.hl << ',' << L.sigma << ','
                            << L.phi << ',' << L.Dt << ',' << c.t[k] << ',' << c.X[k] << ',' << c.m[k] << ',' << X12[k]
                            << ',' << m12[k] << ',' << rx << ',' << rm << '\n';
                        if (c.t[k] >= tCompare * (1.0 - 1e-12)) {
                            worstX = std::max(worstX, std::fabs(rx));
                            worstM = std::max(worstM, std::fabs(rm));
                        }
                    }
                    return std::pair{worstX, worstM};
                };
                const std::string where = "F5a fit of " + r.quantityName + " (a=" + fmt(a, 6) + " b=" + fmt(b, 6) +
                                          " Df=" + fmt(Df, 6) + ")";
                const Lattice L = lattice_constants(a, b, a5["theta"].as<double>(), a5["h_l"].as<double>());
                const auto [tx, tm] =
                    compare("tsom_run", L, tsom_curve(L, Df, a5["tsom"], times, false, work / ("fit_" + r.quantityName)));
                run.check_below(where + ": tsom_run vs Eq. (12), max relative X", tx, a5["tsom_tolerance"].as<double>() + 1e-15);
                run.check_below(where + ": tsom_run vs Eq. (12), max relative m", tm, a5["tsom_tolerance"].as<double>() + 1e-15);
                const auto [lx, lm] = compare("lattice", L, lattice_curve(L, Df, times));
                run.check_below(where + ": lattice rule vs Eq. (12), max relative X", lx,
                                a5["lattice_tolerance"].as<double>() + 1e-15);
                run.check_below(where + ": lattice rule vs Eq. (12), max relative m", lm,
                                a5["lattice_tolerance"].as<double>() + 1e-15);
                // planted error: V0 = 0 with theta = 0 and h_l = 1
                const YAML::Node pl = a5["planted"];
                const Lattice Lp = lattice_constants(a, b, pl["theta"].as<double>(), pl["h_l"].as<double>());
                const auto [px, pm] = compare("tsom_run V0=0 (planted)", Lp,
                                              tsom_curve(Lp, Df, a5["tsom"], times, true, work / ("planted_" + r.quantityName)));
                run.check_at_least(where + ": planted V0 = 0 (theta = 0, h_l = 1) detected, max relative X or m",
                                   std::max(px, pm), pl["min_difference"].as<double>() + 1e-15);
                std::cout << where << ": tsom " << tx << ' ' << tm << ", lattice " << lx << ' ' << lm << ", planted " << px
                          << ' ' << pm << std::endl;
            }
            fs::remove_all(work);
        }

        // ------------------------------------------------------------------ F5b
        std::vector<std::vector<std::string>> table;
        {
            const YAML::Node b5 = cfg["F5b"];
            const auto decades = b5["decades_after"].as<Vec>();
            const auto gens = b5["generators"].as<std::vector<std::string>>();
            for (const auto& r : F.fits) {
                if (r.caseId != "F3" || r.modelName != "fractional") continue;
                const std::string id = r.generator.substr(0, r.generator.find(':'));
                if (std::find(gens.begin(), gens.end(), id) == gens.end()) continue;
                Vec times;
                for (int k = 0; k < F.timePoints; ++k) times.push_back(r.t0 * std::pow(10.0, r.L * k / (F.timePoints - 1)));
                const double tf = times.back();
                for (const double d : decades) times.push_back(tf * std::pow(10.0, d));
                const frac::fit::TalbotGrid grid(times, M);
                const Vec gv = frac::fit::values(r.genModel, r.genP, grid), mv = frac::fit::values(r.model, r.p, grid);
                std::vector<std::string> row{r.caseId, r.generator, r.quantityName, r.t0Text, r.LText, r.modelName, fmt(r.E)};
                for (std::size_t j = 0; j < decades.size(); ++j) {
                    const std::size_t k = static_cast<std::size_t>(F.timePoints) + j;
                    row.push_back(fmt(mv[k] / gv[k] - 1.0));
                }
                table.push_back(row);
            }
        }

        // ------------------------------------------------------------------ F5c
        {
            const YAML::Node c5 = cfg["F5c"];
            const Vec times = log_times(c5["t_min"].as<double>(), c5["t_max"].as<double>(), c5["t_count"].as<int>());
            Vec all = times;
            for (const double t : times) all.push_back(t + c5["speed_lag"].as<double>());
            const frac::fit::TalbotGrid grid(all, M);
            std::ofstream out(run.out_dir() / "curvas_figura.csv");
            out << std::setprecision(17) << "source,model,fitted_to,t,X,m,v,A_mean,A2_mean,cv\n";
            const auto curve = [&](const std::string& source, const std::string& model, const std::string& to,
                                   const Model& base, const Vec& core, double D) {
                Model mm = base, mx = base;
                mm.quantity = Quantity::mobile;
                mx.quantity = Quantity::msd;
                Vec px = core;
                px.push_back(std::log(D));
                const Vec m = frac::fit::values(mm, core, grid), X = frac::fit::values(mx, px, grid);
                Vec A, A2;
                time_in_motion(mm, core, grid, A, A2);
                const std::size_t n = times.size();
                for (std::size_t k = 0; k < n; ++k) {
                    const double v = std::sqrt(X[n + k] - X[k]);
                    const double cv = std::sqrt(A2[k] / (A[k] * A[k]) - 1.0);
                    out << source << ',' << model << ',' << to << ',' << times[k] << ',' << X[k] << ',' << m[k] << ',' << v
                        << ',' << A[k] << ',' << A2[k] << ',' << cv << '\n';
                }
            };
            bool generatorDone = false;
            const auto models = c5["models"].as<std::vector<std::string>>();
            for (const auto& r : F.fits) {
                if (!selected(r)) continue;
                if (!generatorDone) {
                    const Vec core(r.genP.begin(), r.genP.begin() + 3);  // ln ka, ln kb, gamma
                    const auto g = frac::fit::key_values(r.generator, ' ');
                    curve("generator", "fractional", "", r.genModel, core, g.at("D"));
                    generatorDone = true;
                }
                if (std::find(models.begin(), models.end(), r.modelName) == models.end()) continue;
                const std::size_t nc = r.model.core_size();
                const Vec core(r.p.begin(), r.p.begin() + static_cast<std::ptrdiff_t>(nc));
                const double D = r.quantity == Quantity::msd ? std::exp(r.p.back()) : 1.0;  // Df = 1 for the fit of m
                curve("fit", r.modelName, r.quantityName, r.model, core, D);
            }

            // particle check: mean of x^4 = 12 D^2 <A2>
            const YAML::Node pc = c5["particle_check"];
            const Vec pt = log_times(pc["t_start"].as<double>(),
                                     pc["t_start"].as<double>() * std::pow(10.0, pc["L"].as<double>()),
                                     pc["time_points"].as<int>());
            const frac::fit::TalbotGrid pgrid(pt, M);
            const auto n = pc["particles"].as<std::size_t>();
            const auto chunk = pc["chunk_particles"].as<std::size_t>();
            std::ofstream ver(run.out_dir() / "verificacao.csv");
            ver << std::setprecision(17) << "generator,t,mean_x4,exact_12D2A2,standard_error,z\n";
            for (const auto& e : pc["generators"]) {
                const std::string id = e.first.as<std::string>();
                const YAML::Node g = e.second;
                const double D = g["D"].as<double>();
                frac::particles::Process proc;
                Model mm;
                Vec core;
                if (g["kind"].as<std::string>() == "fractional") {
                    proc = frac::particles::Process::mittag_leffler(g["ka"].as<double>(), g["kb"].as<double>(),
                                                                     g["gamma"].as<double>(), D);
                    mm = {Kind::fractional, 0, Quantity::mobile, 0};
                    core = {std::log(g["ka"].as<double>()), std::log(g["kb"].as<double>()), g["gamma"].as<double>()};
                } else {
                    const Vec a = g["a"].as<Vec>(), b = g["b"].as<Vec>();
                    proc = frac::particles::Process::rates(a, b, D);
                    mm = {Kind::rates, static_cast<int>(a.size()), Quantity::mobile, 0};
                    for (std::size_t i = 0; i < a.size(); ++i) {
                        core.push_back(std::log(a[i]));
                        core.push_back(std::log(b[i]));
                    }
                }
                const std::size_t K = pt.size(), chunks = (n + chunk - 1) / chunk;
                std::vector<double> x2(n * K);
                std::vector<unsigned char> mob(n * K);
                std::uint64_t label = 1469598103934665603ULL;  // FNV-1a of "x4 <id>": stream of this check
                for (const unsigned char ch : "x4 " + id) {
                    label ^= ch;
                    label *= 1099511628211ULL;
                }
                parallel_for(threads, chunks, [&](std::size_t c) {
                    frac::particles::Random rng(frac::particles::derive_seed(seed, label, c));
                    for (std::size_t i = c * chunk; i < std::min(n, (c + 1) * chunk); ++i)
                        proc.simulate(pt, rng, &x2[i * K], &mob[i * K]);
                });
                Vec A, A2;
                time_in_motion(mm, core, pgrid, A, A2);
                double zmax = 0.0;
                for (std::size_t j = 0; j < K; ++j) {
                    double s = 0.0, s2 = 0.0;
                    for (std::size_t i = 0; i < n; ++i) {
                        const double x4 = x2[i * K + j] * x2[i * K + j];
                        s += x4;
                    }
                    const double mean = s / static_cast<double>(n);
                    for (std::size_t i = 0; i < n; ++i) {
                        const double d = x2[i * K + j] * x2[i * K + j] - mean;
                        s2 += d * d;
                    }
                    const double se = std::sqrt(s2 / static_cast<double>(n - 1) / static_cast<double>(n));
                    const double exact = 12.0 * D * D * A2[j];
                    const double z = (mean - exact) / se;
                    zmax = std::max(zmax, std::fabs(z));
                    ver << id << ',' << pt[j] << ',' << mean << ',' << exact << ',' << se << ',' << z << '\n';
                }
                run.check_below("F5c particles, generator " + id + ": max |z| of the mean of x^4 vs 12 D^2 <A2>", zmax,
                                pc["z_max"].as<double>());
                std::cout << "F5c x^4 check " << id << ": max|z| " << zmax << std::endl;
            }
        }

        run.csv_name("previsao_inversa.csv");
        std::vector<std::string> head{"case", "generator", "quantity", "t0", "L", "model", "E_window"};
        for (const double d : cfg["F5b"]["decades_after"].as<Vec>()) head.push_back("error_" + fmt(d, 6) + "_decades_after");
        run.table(head, table);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_f5: " << e.what() << '\n';
        return 2;
    }
}
