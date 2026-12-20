// Phase I: residence times of CDX2 (Dryad doi 10.5061/dryad.19st68k), models of the chance S(t) of
// staying bound, and the deviance residual whose half squared norm is minus the log-likelihood.
//   Item 2: duration j = last image - first image (j >= 1); condition c with interval dt_c and limit J_c;
//           j >= J_c counts as "still bound at J_c".
//   Item 3: (a) TSOM  s = [1 - (1 - theta) rho](1 - theta rho) + (1 - theta) rho theta alpha
//               S(t) = s^k (1 - w + w s), k = floor(t/Dtau), w = t/Dtau - k;  T = -Dtau/ln s
//           (b) BGC   s = 1 - beta, S(t) and T as in (a)
//           (c) fractional  S(t) = E_gamma(-(t/tau)^gamma), S^ = s^(gamma-1)/(s^gamma + tau^-gamma)
//           (d) N rates     S(t) = sum w_i exp(-k_i t)
//           all: P_c(j) = S(j dt_c) exp(-a j) / [S(dt_c) exp(-a)], j >= 1
//   Item 4: classes j = 1..J-1 (left at j), mu = N_c [P(j) - P(j+1)]; class J (still bound), mu = N_c P(J);
//           neighbouring empty classes merged (never class J);
//           r = sign(mu - n) sqrt(2 [n ln(n/mu) - n + mu]), r = sqrt(2 mu) if n = 0;
//           lnL = lnL_sat - ||r||^2/2, lnL_sat = sum n ln(n/N_c).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace frac::dwell {

using Vec = std::vector<double>;
using cplx = std::complex<double>;
namespace fs = std::filesystem;

// ------------------------------------------------------------------------------------- SHA-256

// SHA-256 (FIPS 180-4) of a file, lower-case hexadecimal.
inline std::string sha256_file(const fs::path& path) {
    static constexpr std::array<std::uint32_t, 64> K{
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
    std::array<std::uint32_t, 8> h{0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                   0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    const auto rotr = [](std::uint32_t x, int n) { return (x >> n) | (x << (32 - n)); };
    const auto block = [&](const unsigned char* p) {
        std::array<std::uint32_t, 64> w{};
        for (int i = 0; i < 16; ++i)
            w[i] = (std::uint32_t(p[4 * i]) << 24) | (std::uint32_t(p[4 * i + 1]) << 16) |
                   (std::uint32_t(p[4 * i + 2]) << 8) | std::uint32_t(p[4 * i + 3]);
        for (int i = 16; i < 64; ++i) {
            const std::uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const std::uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        auto v = h;
        for (int i = 0; i < 64; ++i) {
            const std::uint32_t S1 = rotr(v[4], 6) ^ rotr(v[4], 11) ^ rotr(v[4], 25);
            const std::uint32_t ch = (v[4] & v[5]) ^ (~v[4] & v[6]);
            const std::uint32_t t1 = v[7] + S1 + ch + K[i] + w[i];
            const std::uint32_t S0 = rotr(v[0], 2) ^ rotr(v[0], 13) ^ rotr(v[0], 22);
            const std::uint32_t mj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
            const std::uint32_t t2 = S0 + mj;
            v[7] = v[6];
            v[6] = v[5];
            v[5] = v[4];
            v[4] = v[3] + t1;
            v[3] = v[2];
            v[2] = v[1];
            v[1] = v[0];
            v[0] = t1 + t2;
        }
        for (int i = 0; i < 8; ++i) h[i] += v[i];
    };
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path.string());
    std::vector<unsigned char> buf(1 << 16);
    std::uint64_t bytes = 0;
    std::vector<unsigned char> tail;
    while (in) {
        in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(buf.size()));
        const auto got = static_cast<std::size_t>(in.gcount());
        bytes += got;
        tail.insert(tail.end(), buf.begin(), buf.begin() + static_cast<std::ptrdiff_t>(got));
        std::size_t off = 0;
        for (; off + 64 <= tail.size(); off += 64) block(&tail[off]);
        tail.erase(tail.begin(), tail.begin() + static_cast<std::ptrdiff_t>(off));
    }
    tail.push_back(0x80);
    while (tail.size() % 64 != 56) tail.push_back(0);
    const std::uint64_t bits = bytes * 8;
    for (int i = 7; i >= 0; --i) tail.push_back(static_cast<unsigned char>(bits >> (8 * i)));
    for (std::size_t off = 0; off < tail.size(); off += 64) block(&tail[off]);
    std::ostringstream s;
    for (const auto x : h) {
        char cell[9];
        std::snprintf(cell, sizeof cell, "%08x", x);
        s << cell;
    }
    return s.str();
}

// ------------------------------------------------------------------------------------- data (item 2)

struct Condition {
    std::string name;
    double dt = 0.0;
    int J = 0;
    std::vector<long long> n;  // n[j], j = 1..J (n[J]: still bound at J); n[0] unused
    long long N = 0;
    long long cells = 0;
};

inline std::string read_file(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + p.string());
    std::ostringstream s;
    s << in.rdbuf();
    return s.str();
}

// Track files of a cell, ordered by their numeric id (TrackID<k>.txt).
inline std::vector<fs::path> track_files(const fs::path& cell) {
    std::vector<std::pair<long long, fs::path>> f;
    for (const auto& e : fs::directory_iterator(cell)) {
        const std::string name = e.path().filename().string();
        if (name.rfind("TrackID", 0) != 0 || e.path().extension() != ".txt") continue;
        f.emplace_back(std::stoll(name.substr(7, name.size() - 11)), e.path());
    }
    std::sort(f.begin(), f.end());
    std::vector<fs::path> out;
    for (auto& [k, p] : f) out.push_back(p);
    return out;
}

// Item 2: j = last image - first image of a track (first column).
inline long long track_duration(const fs::path& file) {
    std::ifstream in(file);
    std::string line;
    bool first = true;
    long long a = 0, b = 0;
    while (std::getline(in, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        const long long frame = std::llround(std::stod(line.substr(0, line.find(','))));
        if (first) a = frame;
        b = frame;
        first = false;
    }
    if (first) throw std::runtime_error("empty track " + file.string());
    return b - a;
}

// True when the two cells hold the same tracks, compared file by file in id order (contents only).
inline bool same_cells(const fs::path& a, const fs::path& b) {
    const auto fa = track_files(a), fb = track_files(b);
    if (fa.size() != fb.size()) return false;
    for (std::size_t i = 0; i < fa.size(); ++i)
        if (read_file(fa[i]) != read_file(fb[i])) return false;
    return true;
}

// Durations of a condition folder (cells NucID*), skipping the cells in `skip`.
inline Condition load_condition(const fs::path& folder, const std::string& name, double dt, int J,
                                const std::vector<std::string>& skip) {
    Condition c;
    c.name = name;
    c.dt = dt;
    c.J = J;
    c.n.assign(static_cast<std::size_t>(J) + 1, 0);
    std::vector<fs::path> cells;
    for (const auto& e : fs::directory_iterator(folder))
        if (e.is_directory() && std::find(skip.begin(), skip.end(), e.path().filename().string()) == skip.end())
            cells.push_back(e.path());
    std::sort(cells.begin(), cells.end());
    for (const auto& cell : cells) {
        ++c.cells;
        for (const auto& f : track_files(cell)) {
            const long long j = track_duration(f);
            if (j < 1) continue;
            ++c.n[static_cast<std::size_t>(std::min<long long>(j, J))];
            ++c.N;
        }
    }
    return c;
}

// ------------------------------------------------------------------------------------- classes (item 4)

struct Group {
    std::size_t cond = 0;
    int j1 = 0, j2 = 0;  // classes j1..j2; j2 = J only for the class "still bound"
    long long n = 0;
};

// Item 4: classes per condition, with neighbouring empty classes (j < J) merged into one.
inline std::vector<Group> merge_classes(const std::vector<Condition>& data) {
    std::vector<Group> g;
    for (std::size_t c = 0; c < data.size(); ++c) {
        const auto& C = data[c];
        for (int j = 1; j < C.J; ++j) {
            const long long n = C.n[static_cast<std::size_t>(j)];
            if (n == 0 && !g.empty() && g.back().cond == c && g.back().n == 0 && g.back().j2 == j - 1 && g.back().j2 < C.J)
                g.back().j2 = j;
            else
                g.push_back({c, j, j, n});
        }
        g.push_back({c, C.J, C.J, C.n[static_cast<std::size_t>(C.J)]});
    }
    return g;
}

inline double saturated_loglik(const std::vector<Condition>& data, const std::vector<Group>& g) {
    double s = 0.0;
    for (const auto& x : g)
        if (x.n > 0) s += static_cast<double>(x.n) * std::log(static_cast<double>(x.n) / static_cast<double>(data[x.cond].N));
    return s;
}

// Item 4: n ln(n/mu) - n + mu >= 0, written as mu h(d), d = n/mu - 1, h(d) = (1 + d) log1p(d) - d;
// series sum_{k>=2} (-1)^k d^k/(k(k-1)) for |d| < 0.1.
inline double deviance_term(double n, double mu) {
    if (n == 0.0) return mu;
    const double d = n / mu - 1.0;
    if (std::fabs(d) < 0.1) {
        double sum = 0.0, power = d;
        for (int k = 2; k <= 24; ++k) {
            power *= d;  // d^k
            sum += (k % 2 == 0 ? power : -power) / (k * (k - 1.0));
        }
        return mu * sum;
    }
    return n * std::log(n / mu) - n + mu;
}

// Item 4: deviance residual.
inline double deviance_residual(double n, double mu) {
    const double r = std::sqrt(2.0 * std::max(0.0, deviance_term(n, mu)));
    return mu >= n ? r : -r;
}

// ------------------------------------------------------------------------------------- models (item 3)

enum class Kind { tsom, bgc, fractional, rates };

struct Spec {
    Kind kind = Kind::tsom;
    int N = 0;                                          // rates
    double thetaFixed = std::numeric_limits<double>::quiet_NaN();  // TSOM with theta fixed
    std::string name;
    std::vector<std::string> names;  // parameters (registry order)
    Vec lo, hi;
    [[nodiscard]] std::size_t size() const { return names.size(); }
    [[nodiscard]] bool fixed_theta() const { return !std::isnan(thetaFixed); }
};

// Boxes of item 3 (b holds the configuration's numbers; see phase_i config).
struct Boxes {
    double alphaLo, alphaHi, lnRhoLo, lnRhoHi, thetaLo, thetaHi, lnDtauLo, lnDtauHi, lnBetaLo, lnBetaHi;
    double gammaLo, gammaHi, lnTauLo, lnTauHi, lnALo, lnAHi, lnK1Lo, lnK1Hi, lnKSlowLo, lnKSlowHi;
    double gapLo, gapHi2, gapHi3, lnWLo, lnWHi;
};

inline Spec make_spec(Kind kind, int N, double thetaFixed, const Boxes& b) {
    Spec s;
    s.kind = kind;
    s.N = N;
    s.thetaFixed = thetaFixed;
    const auto add = [&](const std::string& n, double lo, double hi) {
        s.names.push_back(n);
        s.lo.push_back(lo);
        s.hi.push_back(hi);
    };
    switch (kind) {
    case Kind::tsom:
        if (s.fixed_theta()) {
            std::ostringstream t;
            t << "TSOM theta=" << thetaFixed;
            s.name = t.str();
        } else {
            s.name = "TSOM";
        }
        add("alpha", b.alphaLo, b.alphaHi);
        add("ln_rho", b.lnRhoLo, b.lnRhoHi);
        if (!s.fixed_theta()) add("theta", b.thetaLo, b.thetaHi);
        add("ln_Dtau", b.lnDtauLo, b.lnDtauHi);
        break;
    case Kind::bgc:
        s.name = "BGC";
        add("ln_beta", b.lnBetaLo, b.lnBetaHi);
        add("ln_Dtau", b.lnDtauLo, b.lnDtauHi);
        break;
    case Kind::fractional:
        s.name = "fractional";
        add("gamma", b.gammaLo, b.gammaHi);
        add("ln_tau", b.lnTauLo, b.lnTauHi);
        break;
    case Kind::rates:
        s.name = "N=" + std::to_string(N);
        if (N == 1) {
            add("ln_k", b.lnK1Lo, b.lnK1Hi);
        } else {
            add("ln_k1", b.lnKSlowLo, b.lnKSlowHi);
            for (int i = 1; i < N; ++i) add("d" + std::to_string(i), b.gapLo, N == 2 ? b.gapHi2 : b.gapHi3);
            for (int i = 2; i <= N; ++i) add("ln_w" + std::to_string(i) + "_over_w1", b.lnWLo, b.lnWHi);
        }
        break;
    }
    add("ln_a", b.lnALo, b.lnAHi);
    return s;
}

// Item 3 (c): E_gamma(-x^gamma... ) on the Talbot contour of Eq. (3.3) of Trefethen, Weideman & Schmelzer,
// BIT 46 (2006) (laplace.hpp), M nodes. With s = (M/t) z, S^(s) ds = z^(gamma-1) dz / (z^gamma + y),
// y = (t/(M tau))^gamma, so S(t) = (2/M) sum_k Im[e^(M z_k) z'_k z_k^(gamma-1)/(z_k^gamma + y)] (nodes with theta > 0).
class MittagLeffler {
public:
    MittagLeffler(double gamma, int M) : gamma_(gamma), M_(M) {
        constexpr double a = -0.6122, b = 0.5017, c = 0.6407, d = 0.2645;
        for (int k = M / 2; k < M; ++k) {
            const double th = -std::numbers::pi + (2.0 * k + 1.0) * std::numbers::pi / M;
            const double ct = std::cos(c * th) / std::sin(c * th);
            const cplx z(a + b * th * ct, d * th);
            const cplx dz(b * ct - b * c * th / std::pow(std::sin(c * th), 2), d);
            A_.push_back(std::exp(static_cast<double>(M) * z) * dz * std::pow(z, gamma - 1.0));
            B_.push_back(std::pow(z, gamma));
        }
    }
    // S(t) for r = t/tau.
    [[nodiscard]] double operator()(double r) const {
        const double y = std::pow(r / M_, gamma_);
        double sum = 0.0;
        for (std::size_t k = 0; k < A_.size(); ++k) sum += (A_[k] / (B_[k] + y)).imag();
        return 2.0 * sum / M_;
    }

private:
    double gamma_;
    int M_;
    std::vector<cplx> A_, B_;
};

// Item 3 (a): 1 - s = rho [1 - theta (1 - theta)(rho + alpha)] (the same s, without cancellation).
inline double tsom_one_minus_s(double alpha, double rho, double theta) {
    return rho * (1.0 - theta * (1.0 - theta) * (rho + alpha));
}

// ln S(t) at the instants j dt_c, j = 1..J_c, per condition; out[c][j-1].
inline void log_survival(const Spec& s, const Vec& p, const std::vector<Condition>& data, int M,
                         std::vector<Vec>& out) {
    out.resize(data.size());
    const auto stepwise = [&](double q, double dtau, double t) {  // item 3 (a)/(b), q = 1 - s
        const double x = t / dtau, k = std::floor(x), w = x - k;
        return k * std::log1p(-q) + std::log1p(-w * q);
    };
    std::size_t i = 0;
    double q = 0.0, dtau = 0.0;
    if (s.kind == Kind::tsom) {
        const double alpha = p[i++], rho = std::exp(p[i++]);
        const double theta = s.fixed_theta() ? s.thetaFixed : p[i++];
        dtau = std::exp(p[i++]);
        q = tsom_one_minus_s(alpha, rho, theta);
    } else if (s.kind == Kind::bgc) {
        q = std::exp(p[i++]);  // beta
        dtau = std::exp(p[i++]);
    }
    for (std::size_t c = 0; c < data.size(); ++c) {
        const auto& C = data[c];
        out[c].assign(static_cast<std::size_t>(C.J), 0.0);
        if (s.kind == Kind::tsom || s.kind == Kind::bgc) {
            for (int j = 1; j <= C.J; ++j) out[c][static_cast<std::size_t>(j - 1)] = stepwise(q, dtau, j * C.dt);
        } else if (s.kind == Kind::fractional) {
            const MittagLeffler E(p[0], M);
            const double tau = std::exp(p[1]);
            for (int j = 1; j <= C.J; ++j)
                out[c][static_cast<std::size_t>(j - 1)] = std::log(std::max(E(j * C.dt / tau), 1e-300));
        } else {  // rates: k_1 = exp(ln k1), ln k_(i+1) = ln k_i + d_i; w_i proportional to exp(l_i), l_1 = 0
            const int N = s.N;
            Vec lnk(static_cast<std::size_t>(N)), lw(static_cast<std::size_t>(N), 0.0);
            lnk[0] = p[0];
            for (int m = 1; m < N; ++m) lnk[static_cast<std::size_t>(m)] = lnk[static_cast<std::size_t>(m - 1)] + p[static_cast<std::size_t>(m)];
            for (int m = 1; m < N; ++m) lw[static_cast<std::size_t>(m)] = p[static_cast<std::size_t>(N - 1 + m)];
            double lmax = lw[0];
            for (const double x : lw) lmax = std::max(lmax, x);
            double norm = 0.0;
            for (const double x : lw) norm += std::exp(x - lmax);
            const double lnorm = lmax + std::log(norm);
            for (int j = 1; j <= C.J; ++j) {
                const double t = j * C.dt;
                double best = -std::numeric_limits<double>::infinity();
                for (int m = 0; m < N; ++m) best = std::max(best, lw[static_cast<std::size_t>(m)] - std::exp(lnk[static_cast<std::size_t>(m)]) * t);
                double sum = 0.0;
                for (int m = 0; m < N; ++m) sum += std::exp(lw[static_cast<std::size_t>(m)] - std::exp(lnk[static_cast<std::size_t>(m)]) * t - best);
                out[c][static_cast<std::size_t>(j - 1)] = best + std::log(sum) - lnorm;
            }
        }
    }
}

// ln P_c(j), j = 1..J_c: ln S(j dt) - ln S(dt) - a (j - 1).
inline void log_curve(const Spec& s, const Vec& p, const std::vector<Condition>& data, int M, std::vector<Vec>& lnP) {
    log_survival(s, p, data, M, lnP);
    const double a = std::exp(p.back());
    for (auto& v : lnP) {
        const double first = v[0];
        for (std::size_t k = 0; k < v.size(); ++k) v[k] = v[k] - first - a * static_cast<double>(k);
    }
}

// Expected counts of the classes (item 4); mu below 1e-300 (round-off) is raised to 1e-300.
inline void class_means(const std::vector<Condition>& data, const std::vector<Group>& g, const std::vector<Vec>& lnP,
                        Vec& mu) {
    mu.resize(g.size());
    for (std::size_t k = 0; k < g.size(); ++k) {
        const auto& x = g[k];
        const auto& C = data[x.cond];
        const auto& v = lnP[x.cond];
        const double N = static_cast<double>(C.N);
        double m;
        if (x.j1 == C.J) {
            m = N * std::exp(v[static_cast<std::size_t>(C.J - 1)]);
        } else {  // N [P(j1) - P(j2 + 1)] = -N P(j1) expm1(lnP(j2 + 1) - lnP(j1))
            const double l1 = v[static_cast<std::size_t>(x.j1 - 1)], l2 = v[static_cast<std::size_t>(x.j2)];
            m = -N * std::exp(l1) * std::expm1(l2 - l1);
        }
        mu[k] = std::isfinite(m) ? std::max(m, 1e-300) : m;
    }
}

// Residual vector (item 4) and its log-likelihood.
inline void residuals(const Spec& s, const Vec& p, const std::vector<Condition>& data, const std::vector<Group>& g,
                      int M, Vec& r) {
    std::vector<Vec> lnP;
    log_curve(s, p, data, M, lnP);
    Vec mu;
    class_means(data, g, lnP, mu);
    r.resize(g.size());
    for (std::size_t k = 0; k < g.size(); ++k) r[k] = deviance_residual(static_cast<double>(g[k].n), mu[k]);
}

inline double squared_norm(const Vec& r) {
    double s = 0.0;
    for (const double x : r) s += x * x;
    return s;
}

// Typical times: TSOM and BGC -Dtau/ln s; fractional tau; N rates 1/k_i (slowest first).
inline Vec typical_times(const Spec& s, const Vec& p) {
    if (s.kind == Kind::tsom) {
        std::size_t i = 0;
        const double alpha = p[i++], rho = std::exp(p[i++]);
        const double theta = s.fixed_theta() ? s.thetaFixed : p[i++];
        const double dtau = std::exp(p[i++]);
        return {-dtau / std::log1p(-tsom_one_minus_s(alpha, rho, theta))};
    }
    if (s.kind == Kind::bgc) return {-std::exp(p[1]) / std::log1p(-std::exp(p[0]))};
    if (s.kind == Kind::fractional) return {std::exp(p[1])};
    Vec T;
    double lnk = p[0];
    T.push_back(std::exp(-lnk));
    for (int m = 1; m < s.N; ++m) {
        lnk += p[static_cast<std::size_t>(m)];
        T.push_back(std::exp(-lnk));
    }
    return T;
}

}  // namespace frac::dwell
