#pragma once

// TSOMCompact model tag, traits, parameters, and lattice-parameter mapping.
//
// TSOMCompact is the canonical (Psi, M) form of the operator-ordering TSOM
// family. In dimensionless variables:
//
//   Psi_t = M_xx
//   M_t   = D M_xx - Lambda (M - phi Psi)
//
// where Psi = U + V is the total population and M = (1 - alpha theta) U +
// rho theta V is the transport-active field. Only three constants enter the
// equations:
//
//   D      = 1 - alpha C_theta,  C_theta = 1 - (alpha + rho) theta (1 - theta)
//   Lambda = (alpha + rho) C_theta / dtau
//   phi    = rho / (alpha + rho)            (equilibrium mobile fraction)
//
// The rank-one diffusion matrix of the (U, V) system means that both equations
// are driven by M_xx only. Consequently the model takes a single boundary
// condition per side, imposed on M. Psi has no spatial operator of its own.
//
// theta does not appear as a separate coefficient: it enters through D and
// Lambda (via C_theta) and through the definition of M, which is needed to
// build initial states and to recover U, V. ModelConstants bundles alpha, rho,
// theta, and the exchange rate (Lambda or dtau) and derives everything else.

#include <array>
#include <cmath>
#include <stdexcept>
#include <string_view>

#include <petsc.h>

#include <bgclib/Core/Types.hpp>

namespace bgc::models::tsomcompact {

struct Tag {};

struct Constants {
    // Transport-active diffusivity D_theta = 1 - alpha C_theta.
    PetscReal diffusion {1.0};

    // Total dimensionless exchange rate Lambda_theta.
    PetscReal lambda {1.0};

    // Equilibrium mobile fraction phi = rho / (alpha + rho).
    PetscReal phi {0.5};
};

using Parameters = Constants;

// Discrete lattice fractions of the operator-ordering family.
struct LatticeParameters {
    // Mobile -> retained fraction.
    PetscReal alpha {0.5};

    // Retained -> mobile fraction.
    PetscReal rho {0.5};

    // Operator-ordering parameter: 0 = transport then exchange (Model A),
    // 1 = exchange then transport (Model B).
    PetscReal theta {0.5};
};

// Coefficients of M = p Psi - q V.
struct PartitionCoefficients {
    PetscReal p {1.0};
    PetscReal q {1.0};
};

[[nodiscard]] constexpr bool latticeIsValid(const LatticeParameters& lattice) noexcept {
    return lattice.alpha >= 0.0 && lattice.alpha <= 1.0 &&
           lattice.rho >= 0.0 && lattice.rho <= 1.0 &&
           lattice.theta >= 0.0 && lattice.theta <= 1.0;
}

// C_theta: exchange factor produced by composing the two partial exchanges.
[[nodiscard]] constexpr PetscReal orderingFactor(const LatticeParameters& lattice) noexcept {
    return 1.0 - (lattice.alpha + lattice.rho) * lattice.theta * (1.0 - lattice.theta);
}

// D_theta = A P + B R = 1 - alpha C_theta.
[[nodiscard]] constexpr PetscReal compactDiffusion(const LatticeParameters& lattice) noexcept {
    return 1.0 - lattice.alpha * orderingFactor(lattice);
}

// phi = rho / (alpha + rho). Without exchange (alpha + rho = 0) phi does not
// enter the equations because Lambda = 0; 1 is returned by convention.
[[nodiscard]] constexpr PetscReal equilibriumMobileFraction(
    const LatticeParameters& lattice) noexcept {
    const PetscReal sigma = lattice.alpha + lattice.rho;
    return sigma > 0.0 ? lattice.rho / sigma : 1.0;
}

// Lambda_theta = (alpha + rho) C_theta / dtau, where dtau is the dimensionless
// duration of one lattice step.
[[nodiscard]] inline PetscReal exchangeRateFromStep(const LatticeParameters& lattice,
                                                    const PetscReal dtau) {
    if (!(dtau > 0.0)) {
        throw std::invalid_argument("TSOMCompact: lattice step dtau must be positive.");
    }
    return (lattice.alpha + lattice.rho) * orderingFactor(lattice) / dtau;
}

[[nodiscard]] constexpr PartitionCoefficients partitionCoefficients(
    const LatticeParameters& lattice) noexcept {
    return {
        .p = 1.0 - lattice.alpha * lattice.theta,
        .q = 1.0 - (lattice.alpha + lattice.rho) * lattice.theta,
    };
}

// Builds the canonical constants with Lambda supplied directly.
[[nodiscard]] inline Constants makeConstants(const LatticeParameters& lattice,
                                             const PetscReal lambda) {
    if (!latticeIsValid(lattice)) {
        throw std::invalid_argument("TSOMCompact: alpha, rho, theta must lie in [0, 1].");
    }
    return {
        .diffusion = compactDiffusion(lattice),
        .lambda = lambda,
        .phi = equilibriumMobileFraction(lattice),
    };
}

// Builds the canonical constants with Lambda derived from the lattice step.
[[nodiscard]] inline Constants makeConstantsFromStep(const LatticeParameters& lattice,
                                                     const PetscReal dtau) {
    return makeConstants(lattice, exchangeRateFromStep(lattice, dtau));
}

// Exchange groups Lambda_c = (1 - phi) Lambda and Lambda_r = phi Lambda.
[[nodiscard]] constexpr PetscReal captureRate(const Constants& constants) noexcept {
    return (1.0 - constants.phi) * constants.lambda;
}

[[nodiscard]] constexpr PetscReal releaseRate(const Constants& constants) noexcept {
    return constants.phi * constants.lambda;
}

// How the exchange rate of a case is specified.
enum class ExchangeInput {
    // Lambda_theta given directly.
    Lambda,

    // Dimensionless lattice step dtau given; Lambda = sigma C_theta / dtau.
    StepDuration,
};

// Complete specification of a TSOMCompact case: lattice fractions, ordering,
// and exchange rate. Every derived quantity (D, Lambda, phi, C_theta, p, q)
// comes from here, so drivers only need to carry this one object.
struct ModelConstants {
    PetscReal alpha {0.5};
    PetscReal rho {0.5};
    PetscReal theta {0.5};

    ExchangeInput exchangeInput {ExchangeInput::Lambda};

    // Lambda_theta when exchangeInput == Lambda, dtau when StepDuration.
    PetscReal exchangeValue {1.0};

    [[nodiscard]] static constexpr ModelConstants withLambda(const PetscReal alpha,
                                                             const PetscReal rho,
                                                             const PetscReal theta,
                                                             const PetscReal lambda) noexcept {
        return {alpha, rho, theta, ExchangeInput::Lambda, lambda};
    }

    [[nodiscard]] static constexpr ModelConstants withStep(const PetscReal alpha,
                                                           const PetscReal rho,
                                                           const PetscReal theta,
                                                           const PetscReal dtau) noexcept {
        return {alpha, rho, theta, ExchangeInput::StepDuration, dtau};
    }

    [[nodiscard]] constexpr LatticeParameters lattice() const noexcept {
        return {.alpha = alpha, .rho = rho, .theta = theta};
    }

    [[nodiscard]] constexpr bool isValid() const noexcept {
        const bool exchangeOk = exchangeInput == ExchangeInput::Lambda ? exchangeValue >= 0.0
                                                                        : exchangeValue > 0.0;
        return latticeIsValid(lattice()) && exchangeOk;
    }

    // sigma = alpha + rho.
    [[nodiscard]] constexpr PetscReal sigma() const noexcept { return alpha + rho; }

    [[nodiscard]] constexpr PetscReal orderingFactor() const noexcept {
        return tsomcompact::orderingFactor(lattice());
    }

    [[nodiscard]] constexpr PetscReal diffusion() const noexcept {
        return compactDiffusion(lattice());
    }

    [[nodiscard]] constexpr PetscReal phi() const noexcept {
        return equilibriumMobileFraction(lattice());
    }

    [[nodiscard]] PetscReal lambda() const {
        return exchangeInput == ExchangeInput::Lambda ? exchangeValue
                                                      : exchangeRateFromStep(lattice(), exchangeValue);
    }

    // dtau implied by the exchange rate; infinite without exchange.
    [[nodiscard]] PetscReal stepDuration() const {
        if (exchangeInput == ExchangeInput::StepDuration) {
            return exchangeValue;
        }
        const PetscReal rate = sigma() * orderingFactor();
        return exchangeValue > 0.0 ? rate / exchangeValue : HUGE_VAL;
    }

    [[nodiscard]] PetscReal captureRate() const { return (1.0 - phi()) * lambda(); }
    [[nodiscard]] PetscReal releaseRate() const { return phi() * lambda(); }

    // Coefficients of M = p Psi - q V.
    [[nodiscard]] constexpr PartitionCoefficients partition() const noexcept {
        return partitionCoefficients(lattice());
    }

    // U, V are recoverable from (Psi, M) only when q != 0.
    [[nodiscard]] constexpr bool partitionIsInvertible() const noexcept {
        const PetscReal q = partition().q;
        return q > 1.0e-12 || q < -1.0e-12;
    }

    // Canonical constants (D, Lambda, phi) used by the coefficient builders.
    [[nodiscard]] Constants canonical() const {
        if (!isValid()) {
            throw std::invalid_argument(
                "TSOMCompact: alpha, rho, theta must lie in [0, 1], Lambda >= 0, dtau > 0.");
        }
        return {.diffusion = diffusion(), .lambda = lambda(), .phi = phi()};
    }
};

} // namespace bgc::models::tsomcompact

namespace bgc {

template <>
struct ModelTraits<models::tsomcompact::Tag> {
    using Constants = models::tsomcompact::Constants;
    using Parameters = models::tsomcompact::Parameters;

    static constexpr std::string_view id {"TSOMCompact"};
    static constexpr std::string_view name {"Two-State One-Dimensional Model, compact (Psi, M) form"};
    static constexpr PetscInt fieldCount {2};
    static constexpr std::array<std::string_view, fieldCount> fieldNames {"Psi", "M"};

    [[nodiscard]] static constexpr bool constantsAreValid(const Constants& constants) noexcept {
        return constants.diffusion >= 0.0 && constants.diffusion <= 1.0 &&
               constants.lambda >= 0.0 &&
               constants.phi >= 0.0 && constants.phi <= 1.0;
    }

    [[nodiscard]] static constexpr bool parametersAreValid(const Parameters& parameters) noexcept {
        return constantsAreValid(parameters);
    }
};

} // namespace bgc
