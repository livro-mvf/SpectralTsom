// Conversion of the TSOM lattice constants to the fractional model with gamma = 1 (Phase D, item 3):
//   alpha = sigma (1 - phi), rho = sigma phi, C = 1 - sigma theta (1 - theta), D = 1 - alpha C,
//   Lambda = sigma C / dtau_l, R = alpha (1 - theta),
//   ka = Lambda (1 - phi/D), kb = Lambda phi/D,  u = M/D, v = Psi - M/D.
#pragma once

#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace frac {

struct Refused : std::runtime_error {
    using std::runtime_error::runtime_error;
};

struct Conversion {
    double sigma, phi, theta, alpha, rho, C, D, Lambda, R, ka, kb;
};

// Refuses ka < 0 (and D <= 0) before anything is run.
inline Conversion convert(double sigma, double phi, double theta, double dtauL) {
    Conversion c{};
    c.sigma = sigma;
    c.phi = phi;
    c.theta = theta;
    c.alpha = sigma * (1.0 - phi);
    c.rho = sigma * phi;
    c.C = 1.0 - sigma * theta * (1.0 - theta);
    c.D = 1.0 - c.alpha * c.C;
    c.Lambda = sigma * c.C / dtauL;
    c.R = c.alpha * (1.0 - theta);
    c.ka = c.Lambda * (1.0 - phi / c.D);
    c.kb = c.Lambda * phi / c.D;
    if (!(c.D > 0.0)) throw Refused("D = " + std::to_string(c.D) + " <= 0");
    if (c.ka < 0.0) {
        std::ostringstream s;
        s << std::setprecision(17) << "ka = Lambda (1 - phi/D) = " << c.ka << " < 0 (phi = " << phi << ", D = " << c.D
          << "): the fractional model has no equivalent of this TSOM";
        throw Refused(s.str());
    }
    return c;
}

}  // namespace frac
