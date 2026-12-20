// Phase G: particles of the mobile-immobile process, everything mobile at x = 0 at t = 0.
//   mobile time: exponential with rate ka (N rates: ka = sum a_i)
//   retention:   N rates: rate i drawn with probability a_i/ka, time exponential with rate b_i;
//                Mittag-Leffler: Eq. (13)
//   motion:      only while mobile; normal increment of variance 2 D (mobile time since the last record)
// Records x^2 and the state (1 mobile, 0 retained) at given instants.
#pragma once

#include <cmath>
#include <cstdint>
#include <numbers>
#include <random>
#include <stdexcept>
#include <vector>

namespace frac::particles {

// SplitMix64 finaliser: derives independent seeds from (seed, stream, index).
inline std::uint64_t mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
inline std::uint64_t derive_seed(std::uint64_t seed, std::uint64_t stream, std::uint64_t index) {
    return mix(mix(mix(seed) ^ stream) ^ index);
}

// Uniform in (0, 1) and standard normal from std::mt19937_64, without the std distributions.
class Random {
public:
    explicit Random(std::uint64_t seed) : g_(seed) {}
    // (k + 1/2) 2^-53, k the 53 high bits: never 0 or 1.
    double open_unit() { return (static_cast<double>(g_() >> 11) + 0.5) * 0x1.0p-53; }
    // Box-Muller; the second value is kept for the next call.
    double normal() {
        if (hasSpare_) {
            hasSpare_ = false;
            return spare_;
        }
        const double r = std::sqrt(-2.0 * std::log(open_unit()));
        const double a = 2.0 * std::numbers::pi * open_unit();
        spare_ = r * std::sin(a);
        hasSpare_ = true;
        return r * std::cos(a);
    }
    double exponential(double rate) { return -std::log(open_unit()) / rate; }
    std::uint64_t raw() { return g_(); }

private:
    std::mt19937_64 g_;
    double spare_ = 0.0;
    bool hasSpare_ = false;
};

struct Process {
    enum class Kind { rates, mittag_leffler } kind = Kind::rates;
    std::vector<double> a, b;      // N rates
    double ka = 1.0, kb = 1.0, gamma = 1.0;  // Mittag-Leffler (and ka for both)
    double D = 1.0;
    bool plantedKbExponent = false;  // planted error of G0: kb^(-1) in place of kb^(-1/gamma) in (13)

    static Process rates(std::vector<double> a, std::vector<double> b, double D) {
        Process p;
        p.kind = Kind::rates;
        p.ka = 0.0;
        for (const double x : a) p.ka += x;
        p.a = std::move(a);
        p.b = std::move(b);
        p.D = D;
        return p;
    }
    static Process mittag_leffler(double ka, double kb, double gamma, double D) {
        Process p;
        p.kind = Kind::mittag_leffler;
        p.ka = ka;
        p.kb = kb;
        p.gamma = gamma;
        p.D = D;
        return p;
    }

    // Eq. (13): T = -ln(U1) [sin(g pi)/tan(g pi U2) - cos(g pi)]^(1/g) kb^(-1/g); gamma = 1: T = -ln(U1)/kb.
    // The bracket is evaluated as sin(g pi (1 - U2))/sin(g pi U2), the same quantity without cancellation
    // (sin(g pi) cos(g pi U2) - cos(g pi) sin(g pi U2) = sin(g pi (1 - U2))); it is positive for U2 in (0,1).
    double mittag_leffler_time(Random& r) const {
        const double u1 = r.open_unit();
        if (gamma == 1.0) return -std::log(u1) / kb;
        const double u2 = r.open_unit();
        const double g = gamma;
        const double bracket = std::sin(g * std::numbers::pi * (1.0 - u2)) / std::sin(g * std::numbers::pi * u2);
        const double scale = plantedKbExponent ? 1.0 / kb : std::pow(kb, -1.0 / g);
        return -std::log(u1) * std::pow(bracket, 1.0 / g) * scale;
    }

    double retention_time(Random& r) const {
        if (kind == Kind::mittag_leffler) return mittag_leffler_time(r);
        double u = r.open_unit() * ka;
        std::size_t i = 0;
        while (i + 1 < a.size() && u >= a[i]) {
            u -= a[i];
            ++i;
        }
        return r.exponential(b[i]);
    }

    // One particle; x2[j] and mobile[j] at times[j] (increasing). Returns the number of periods drawn.
    std::uint64_t simulate(const std::vector<double>& times, Random& r, double* x2, unsigned char* mobile) const {
        double t = 0.0, cursor = 0.0, x = 0.0, mobileTime = 0.0;
        bool isMobile = true;
        std::size_t j = 0;
        std::uint64_t periods = 0;
        while (j < times.size()) {
            const double end = t + (isMobile ? r.exponential(ka) : retention_time(r));
            ++periods;
            while (j < times.size() && times[j] < end) {
                if (isMobile) mobileTime += times[j] - cursor;
                x += std::sqrt(2.0 * D * mobileTime) * r.normal();
                mobileTime = 0.0;
                cursor = times[j];
                x2[j] = x * x;
                mobile[j] = isMobile ? 1 : 0;
                ++j;
            }
            if (isMobile) mobileTime += end - cursor;
            cursor = end;
            t = end;
            isMobile = !isMobile;
        }
        return periods;
    }
};

}  // namespace frac::particles
