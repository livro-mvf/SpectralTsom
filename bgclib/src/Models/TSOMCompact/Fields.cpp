#include <bgclib/Models/TSOMCompact/Fields.hpp>

#include <cmath>
#include <stdexcept>

namespace bgc::models::tsomcompact {

std::vector<PetscReal> makeCompactState(const LatticeParameters& lattice,
                                        std::span<const PetscReal> psi,
                                        std::span<const PetscReal> v) {
    if (psi.size() != v.size()) {
        throw std::invalid_argument("makeCompactState(TSOMCompact): Psi and V sizes differ.");
    }

    const PartitionCoefficients pq = partitionCoefficients(lattice);
    const std::size_t n = psi.size();
    std::vector<PetscReal> state(2 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        state[i] = psi[i];
        state[n + i] = pq.p * psi[i] - pq.q * v[i];
    }
    return state;
}

PhysicalFields recoverPhysicalFields(const LatticeParameters& lattice,
                                     std::span<const PetscReal> state) {
    if (state.size() % 2 != 0) {
        throw std::invalid_argument("recoverPhysicalFields(TSOMCompact): odd state size.");
    }

    const PartitionCoefficients pq = partitionCoefficients(lattice);
    if (std::abs(pq.q) < 1.0e-12) {
        throw std::runtime_error(
            "recoverPhysicalFields(TSOMCompact): q = 1 - (alpha + rho) theta vanishes; "
            "U and V are not recoverable from (Psi, M).");
    }

    const std::size_t n = state.size() / 2;
    PhysicalFields fields {
        .psi = std::vector<PetscReal>(n, 0.0),
        .u = std::vector<PetscReal>(n, 0.0),
        .v = std::vector<PetscReal>(n, 0.0),
    };
    for (std::size_t i = 0; i < n; ++i) {
        const PetscReal psi = state[i];
        const PetscReal v = (pq.p * psi - state[n + i]) / pq.q;
        fields.psi[i] = psi;
        fields.v[i] = v;
        fields.u[i] = psi - v;
    }
    return fields;
}

PetscReal totalMass(std::span<const PetscReal> state, const PetscReal h) {
    const std::size_t n = state.size() / 2;
    PetscReal mass = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        mass += state[i];
    }
    return h * mass;
}

} // namespace bgc::models::tsomcompact
