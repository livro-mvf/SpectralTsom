// Phase J, part 1: TSOM lattice with one mobile state and N retained states (lattice.hpp, items 1 and 2).
//   J1  mass and positivity             J2  N = 1 against the TSOM rule of Phase F5; three equal states
//   J3  return to Fick (totals)         J4  S(k) of item 2 against particles; planted s_i = 1 - rho_i
//   J5  against the equation with N rates (order 1 in Dt)
//   J6  fractional limit with a geometric ladder of rates
//
//   frac_phase_j <config.yaml> <output_dir>
#include "fractional/fit.hpp"
#include "fractional/lattice.hpp"
#include "fractional/particles.hpp"
#include "fractional/record.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

using frac::lattice::Rule;
using Vec = std::vector<double>;
using frac::fit::Kind;
using frac::fit::Model;
using frac::fit::Quantity;

std::string fmt(double x, int digits = 17) {
    std::ostringstream s;
    s << std::setprecision(digits) << x;
    return s.str();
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

// TSOM rule with one retained state, in the form of Phase F5: exchange with fraction s,
// U' = (1 - s alpha) U + s rho V, V' = s alpha U + (1 - s rho) V; jump of U, half to each neighbour.
void f5_rule_step(double alpha, double rho, double theta, Vec& U, Vec& V) {
    const auto exchange = [&](double s) {
        for (std::size_t x = 0; x < U.size(); ++x) {
            const double u = (1.0 - s * alpha) * U[x] + s * rho * V[x], v = s * alpha * U[x] + (1.0 - s * rho) * V[x];
            U[x] = u;
            V[x] = v;
        }
    };
    exchange(theta);
    Vec un(U.size(), 0.0);
    for (std::size_t x = 1; x + 1 < U.size(); ++x) un[x] = 0.5 * (U[x - 1] + U[x + 1]);
    U.swap(un);
    exchange(1.0 - theta);
}

// m (mobile total at the end of the steps) and X/D (sum of 2 Dt u at each jump) at t = steps Dt.
std::pair<double, double> m_and_x(const Rule& R, double dt, long long steps) {
    frac::lattice::Totals T(R.size());
    for (long long n = 0; n < steps; ++n) frac::lattice::step(R, T);
    return {T.u, 2.0 * dt * T.M2};
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: frac_phase_j <config.yaml> <output_dir>\n";
        return 2;
    }
    try {
        frac::Run run("frac_phase_j", argv[1], argv[2]);
        run.csv_name("rede.csv");
        const YAML::Node& cfg = run.config();
        const auto seed = cfg["seed"].as<std::uint64_t>();
        run.seed(std::to_string(seed));
        unsigned threads = cfg["threads"].as<unsigned>();
        if (threads == 0) threads = std::max(1u, std::thread::hardware_concurrency());
        run.info("threads", std::to_string(threads));
        const int M = cfg["laplace_nodes"].as<int>();
        std::vector<std::vector<std::string>> table;
        const auto row = [&](const std::string& test, double theta, double dt, const std::string& q, double value,
                             double reference, double error, double order) {
            const auto cell = [](double x) { return std::isnan(x) ? std::string() : fmt(x); };
            table.push_back({test, cell(theta), cell(dt), q, cell(value), cell(reference), cell(error), cell(order)});
        };
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const Rule base{cfg["base"]["alpha"].as<Vec>(), cfg["base"]["rho"].as<Vec>(), 0.0};
        const auto thetas = cfg["thetas"].as<Vec>();

        // ------------------------------------------------------------------ J1 mass, positivity
        {
            const YAML::Node c = cfg["J1"];
            const auto steps = c["steps"].as<std::size_t>();
            for (const double th : thetas) {
                Rule R = base;
                R.theta = th;
                R.validate();
                frac::lattice::Field F(2 * steps + 5, R.size());
                double worst = 0.0, lowest = 0.0;
                for (std::size_t n = 1; n <= steps; ++n) {
                    frac::lattice::step(R, F);
                    double s = 0.0;
                    for (const double x : F.u) {
                        s += x;
                        lowest = std::min(lowest, x);
                    }
                    for (const double x : F.v) {
                        s += x;
                        lowest = std::min(lowest, x);
                    }
                    worst = std::max(worst, std::fabs(s - 1.0));
                }
                run.check_below("J1 theta=" + fmt(th, 6) + ": max |mass - 1| over " + std::to_string(steps) + " steps", worst,
                                c["tolerance"].as<double>());
                run.check_at_least("J1 theta=" + fmt(th, 6) + ": smallest value of u and v", lowest, 0.0);
                row("J1", th, nan, "max_abs_mass_minus_1", worst, nan, nan, nan);
                row("J1", th, nan, "smallest_value", lowest, nan, nan, nan);
            }
        }

        // ------------------------------------------------------------------ J2 N = 1 against the F5 rule
        {
            const YAML::Node c = cfg["J2"];
            const auto steps = c["steps"].as<std::size_t>();
            const double a = c["alpha"].as<double>(), rho = c["rho"].as<double>();
            for (const double th : c["thetas"].as<Vec>()) {
                const Rule one{{a}, {rho}, th};
                const Rule three{{a / 3.0, a / 3.0, a / 3.0}, {rho, rho, rho}, th};
                one.validate();
                three.validate();
                const std::size_t nodes = 2 * steps + 5;
                frac::lattice::Field F1(nodes, 1), F3(nodes, 3);
                Vec U(nodes, 0.0), V(nodes, 0.0);
                U[nodes / 2] = 1.0;
                double dF5 = 0.0, d3 = 0.0;
                for (std::size_t n = 1; n <= steps; ++n) {
                    frac::lattice::step(one, F1);
                    frac::lattice::step(three, F3);
                    f5_rule_step(a, rho, th, U, V);
                    for (std::size_t x = 0; x < nodes; ++x) {
                        dF5 = std::max({dF5, std::fabs(F1.u[x] - U[x]), std::fabs(F1.v[x] - V[x])});
                        const double v3 = F3.v[x] + F3.v[nodes + x] + F3.v[2 * nodes + x];
                        d3 = std::max({d3, std::fabs(F3.u[x] - F1.u[x]), std::fabs(v3 - F1.v[x])});
                    }
                }
                run.check_below("J2 theta=" + fmt(th, 6) + ": N = 1 against the F5 rule, max difference per node", dF5,
                                c["tolerance"].as<double>());
                run.check_below("J2 theta=" + fmt(th, 6) + ": three equal states (alpha/3) against one, max difference per node",
                                d3, c["tolerance"].as<double>());
                row("J2", th, nan, "max_difference_N1_vs_F5_rule", dF5, nan, nan, nan);
                row("J2", th, nan, "max_difference_three_equal_vs_one", d3, nan, nan, nan);
            }
        }

        // ------------------------------------------------------------------ J3 return to Fick
        {
            const YAML::Node c = cfg["J3"];
            const auto steps = c["steps"].as<long long>();
            double ratio = 0.0;
            for (std::size_t i = 0; i < base.size(); ++i) ratio += base.alpha[i] / base.rho[i];
            const double expected = 1.0 / (1.0 + ratio);
            run.check_below("J3: 1/(1 + sum alpha/rho) against the stated value, relative",
                            std::fabs(expected / c["stated"].as<double>() - 1.0), c["stated_tolerance"].as<double>());
            for (const double th : thetas) {
                Rule R = base;
                R.theta = th;
                frac::lattice::Totals T(R.size());
                double previous = 0.0;
                for (long long n = 1; n <= steps; ++n) {
                    previous = T.M2;
                    frac::lattice::step(R, T);
                }
                const double growth = T.M2 - previous, rel = std::fabs(growth / expected - 1.0);
                run.check_below("J3 theta=" + fmt(th, 6) + ": MSD growth per step after " + std::to_string(steps) +
                                    " steps against 1/(1 + sum alpha/rho), relative",
                                rel, c["tolerance"].as<double>());
                row("J3", th, nan, "msd_growth_per_step", growth, expected, rel, nan);
            }
        }

        // ------------------------------------------------------------------ J4 S(k) against particles
        {
            const YAML::Node c = cfg["J4"];
            const auto ks = c["k"].as<std::vector<std::size_t>>();
            const std::size_t kmax = *std::max_element(ks.begin(), ks.end());
            const auto particles = c["particles"].as<std::uint64_t>();
            const auto chunk = c["chunk"].as<std::uint64_t>();
            const double zMax = c["z_max"].as<double>();
            std::ofstream ver(run.out_dir() / "verificacao.csv");
            ver << std::setprecision(17) << "test,theta,k,S_item2,S_particles,standard_error,z\n";
            for (std::size_t it = 0; it < thetas.size(); ++it) {
                Rule R = base;
                R.theta = thetas[it];
                R.validate();
                // item 2 with theta = 0 or 1: G diagonal with s_i = 1 - rho_i
                if (R.theta == 0.0 || R.theta == 1.0) {
                    const auto G = frac::lattice::retained_matrix(R);
                    double d = 0.0;
                    for (std::size_t j = 0; j < R.size(); ++j)
                        for (std::size_t i = 0; i < R.size(); ++i)
                            d = std::max(d, std::fabs(G[j][i] - (i == j ? 1.0 - R.rho[i] : 0.0)));
                    run.check_below("J4 theta=" + fmt(R.theta, 6) + ": G = diag(1 - rho_i)", d, 1e-15);
                }
                // observed times -Dt/ln(eigenvalue), Dt = 1; sum of eigenvalues = trace of G
                const Vec lam = frac::lattice::retained_eigenvalues(R);
                const auto G = frac::lattice::retained_matrix(R);
                double tr = 0.0, sl = 0.0;
                for (std::size_t i = 0; i < R.size(); ++i) {
                    tr += G[i][i];
                    sl += lam[i];
                    row("J4", R.theta, 1.0, "observed_time_" + std::to_string(i + 1), -1.0 / std::log(lam[i]), nan, nan, nan);
                }
                run.check_below("J4 theta=" + fmt(R.theta, 6) + ": sum of eigenvalues - trace of G", std::fabs(sl - tr), 1e-13);
                const Vec S = frac::lattice::survival(R, kmax);
                const std::size_t chunks = (particles + chunk - 1) / chunk;
                std::vector<std::vector<std::uint64_t>> counts(chunks);
                parallel_for(threads, chunks, [&](std::size_t q) {
                    frac::particles::Random r(frac::particles::derive_seed(seed, it, q));
                    counts[q] = frac::lattice::survival_particles(R, kmax, std::min(chunk, particles - q * chunk), r);
                });
                std::vector<std::uint64_t> total(kmax + 1, 0);
                for (const auto& cq : counts)
                    for (std::size_t k = 0; k <= kmax; ++k) total[k] += cq[k];
                const auto zOf = [&](double exact, std::size_t k) {
                    const double p = static_cast<double>(total[k]) / static_cast<double>(particles);
                    const double se = std::sqrt(exact * (1.0 - exact) / static_cast<double>(particles));
                    return std::tuple{p, se, (p - exact) / se};
                };
                for (const std::size_t k : ks) {
                    const auto [p, se, z] = zOf(S[k], k);
                    ver << "J4," << R.theta << ',' << k << ',' << S[k] << ',' << p << ',' << se << ',' << z << '\n';
                    run.check_below("J4 theta=" + fmt(R.theta, 6) + " k=" + std::to_string(k) + ": |z| of S(k) against particles",
                                    std::fabs(z), zMax);
                    row("J4", R.theta, nan, "S(" + std::to_string(k) + ")", p, S[k], z, nan);
                }
                // planted error: s_i = 1 - rho_i
                if (R.theta == c["planted_theta"].as<double>()) {
                    const auto k = c["planted_k"].as<std::size_t>();
                    double Sp = 0.0;
                    for (std::size_t i = 0; i < R.size(); ++i)
                        Sp += R.alpha[i] / R.alpha_sum() * std::pow(1.0 - R.rho[i], static_cast<double>(k));
                    const auto [p, se, z] = zOf(Sp, k);
                    ver << "J4 planted s_i = 1 - rho_i," << R.theta << ',' << k << ',' << Sp << ',' << p << ',' << se << ','
                        << z << '\n';
                    run.check_at_least("J4 planted s_i = 1 - rho_i, theta=" + fmt(R.theta, 6) + " k=" + std::to_string(k) +
                                           ": |z| detected",
                                       std::fabs(z), zMax);
                }
            }
        }

        // ------------------------------------------------------------------ J5 against N rates
        {
            const YAML::Node c = cfg["J5"];
            const Vec a = c["a"].as<Vec>(), b = c["b"].as<Vec>();
            const double t = c["t"].as<double>();
            Vec pm, px;
            for (std::size_t i = 0; i < a.size(); ++i) {
                pm.push_back(std::log(a[i]));
                pm.push_back(std::log(b[i]));
            }
            px = pm;
            px.push_back(0.0);  // D = 1: X/D
            const frac::fit::TalbotGrid grid({t}, M);
            const int N = static_cast<int>(a.size());
            const double mL = frac::fit::values(Model{Kind::rates, N, Quantity::mobile, 0}, pm, grid)[0];
            const double xL = frac::fit::values(Model{Kind::rates, N, Quantity::msd, 0}, px, grid)[0];
            const double mE = c["m_exact"].as<double>(), xE = c["X_over_D_exact"].as<double>();
            run.check_below("J5: Laplace m against the stated value, relative", std::fabs(mL / mE - 1.0),
                            c["laplace_tolerance"].as<double>());
            run.check_below("J5: Laplace X/D against the stated value, relative", std::fabs(xL / xE - 1.0),
                            c["laplace_tolerance"].as<double>());
            row("J5", nan, nan, "m_laplace", mL, mE, mL / mE - 1.0, nan);
            row("J5", nan, nan, "X_over_D_laplace", xL, xE, xL / xE - 1.0, nan);
            const Vec dts = c["Dt"].as<Vec>();
            for (const double th : thetas) {
                Vec em, ex;
                for (std::size_t k = 0; k < dts.size(); ++k) {
                    const double dt = dts[k];
                    Rule R{{}, {}, th};
                    for (std::size_t i = 0; i < a.size(); ++i) {
                        R.alpha.push_back(a[i] * dt);
                        R.rho.push_back(b[i] * dt);
                    }
                    R.validate();
                    const auto [m, x] = m_and_x(R, dt, std::llround(t / dt));
                    em.push_back(m / mL - 1.0);
                    ex.push_back(x / xL - 1.0);
                    const double om = k ? std::log(std::fabs(em[k - 1] / em[k])) / std::log(dts[k - 1] / dt) : nan;
                    const double ox = k ? std::log(std::fabs(ex[k - 1] / ex[k])) / std::log(dts[k - 1] / dt) : nan;
                    row("J5", th, dt, "m", m, mL, em[k], om);
                    row("J5", th, dt, "X_over_D", x, xL, ex[k], ox);
                    if (k + 1 == dts.size()) {
                        for (const auto& [q, o] : {std::pair{"m", om}, std::pair{"X/D", ox}}) {
                            run.check_at_least("J5 theta=" + fmt(th, 6) + ": order of " + q + " at the last halving", o,
                                               c["order_min"].as<double>());
                            run.check_below("J5 theta=" + fmt(th, 6) + ": order of " + q + " at the last halving", o,
                                            c["order_max"].as<double>());
                        }
                    }
                }
            }
        }

        // ------------------------------------------------------------------ J6 fractional limit
        {
            const YAML::Node c = cfg["J6"];
            const double gamma = c["gamma"].as<double>(), ka = c["ka"].as<double>(), kb = c["kb"].as<double>();
            if (ka != 1.0 || kb != 1.0) throw std::invalid_argument("J6: the weights of item J6 are those of ka = kb = 1");
            const double t = c["t"].as<double>(), dt = c["Dt"].as<double>(), th = c["theta"].as<double>();
            const frac::fit::TalbotGrid grid({t}, M);
            const Vec pm{std::log(ka), std::log(kb), gamma}, px{std::log(ka), std::log(kb), gamma, 0.0};
            const double mL = frac::fit::values(Model{Kind::fractional, 0, Quantity::mobile, 0}, pm, grid)[0];
            const double xL = frac::fit::values(Model{Kind::fractional, 0, Quantity::msd, 0}, px, grid)[0];
            const double mE = c["m_exact"].as<double>(), xE = c["X_over_D_exact"].as<double>();
            run.check_below("J6: Laplace m against the stated value, relative", std::fabs(mL / mE - 1.0),
                            c["laplace_tolerance"].as<double>());
            run.check_below("J6: Laplace X/D against the stated value, relative", std::fabs(xL / xE - 1.0),
                            c["laplace_tolerance"].as<double>());
            std::ofstream out(run.out_dir() / "limite_fracionario.csv");
            out << std::setprecision(17) << "N,L,Dt,theta,m,m_exact,rel_error_m,X_over_D,X_over_D_exact,rel_error_X\n";
            const double pi = std::numbers::pi;
            for (const auto& e : c["cases"]) {
                const int N = e["N"].as<int>();
                const double L = e["L"].as<double>();
                const double q = 2.0 * std::log(L) / (N - 1);
                Rule R{{}, {}, th};
                for (int i = 0; i < N; ++i) {
                    const double x = std::exp(-std::log(L) + i * q);
                    const double xg = std::pow(x, gamma);
                    const double w = q / pi * xg * std::sin(gamma * pi) / (xg * xg + 2.0 * xg * std::cos(gamma * pi) + 1.0);
                    const double rho = -std::expm1(-x * dt);
                    R.rho.push_back(rho);
                    R.alpha.push_back(w * rho / x);
                }
                R.validate();
                const auto [m, x] = m_and_x(R, dt, std::llround(t / dt));
                const double rm = m / mL - 1.0, rx = x / xL - 1.0;
                out << N << ',' << L << ',' << dt << ',' << th << ',' << m << ',' << mL << ',' << rm << ',' << x << ',' << xL
                    << ',' << rx << '\n';
                const std::string id = "J6 N=" + std::to_string(N) + " L=" + fmt(L, 6);
                if (e["max_relative_error"]) {
                    run.check_below(id + ": |relative error| of m", std::fabs(rm), e["max_relative_error"].as<double>());
                    run.check_below(id + ": |relative error| of X/D", std::fabs(rx), e["max_relative_error"].as<double>());
                }
                if (e["min_relative_error_m"])
                    run.check_at_least(id + ": |relative error| of m (few times are not enough)", std::fabs(rm),
                                       e["min_relative_error_m"].as<double>());
                std::cout << id << ": rel error m " << rm << ", X/D " << rx << std::endl;
            }
        }

        run.table({"test", "theta", "Dt", "quantity", "value", "reference", "error", "order"}, table);
        return run.finish();
    } catch (const std::exception& e) {
        std::cerr << "frac_phase_j: " << e.what() << '\n';
        return 2;
    }
}
