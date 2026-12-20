#pragma once

// Conversions between the TSOMCompact state [Psi ... M] and the physical
// mobile/retained fields U and V.
//
//   M = p Psi - q V,   p = 1 - alpha theta,   q = 1 - (alpha + rho) theta
//   V = (p Psi - M) / q,   U = Psi - V
//
// The inverse is singular when q = 0, i.e. (alpha + rho) theta = 1. In that
// case M = phi Psi identically and U, V cannot be recovered from (Psi, M).

#include <span>
#include <vector>

#include <petsc.h>

#include <bgclib/Models/TSOMCompact/Model.hpp>

namespace bgc::models::tsomcompact {

struct PhysicalFields {
    std::vector<PetscReal> psi;
    std::vector<PetscReal> u;
    std::vector<PetscReal> v;
};

// Builds the flattened state [Psi_0 ... Psi_{N-1}  M_0 ... M_{N-1}] from Psi, V.
[[nodiscard]] std::vector<PetscReal> makeCompactState(const LatticeParameters& lattice,
                                                      std::span<const PetscReal> psi,
                                                      std::span<const PetscReal> v);

// Recovers Psi, U, V from a flattened compact state. Throws when q = 0.
[[nodiscard]] PhysicalFields recoverPhysicalFields(const LatticeParameters& lattice,
                                                   std::span<const PetscReal> state);

// Same conversions taking the complete case specification.
[[nodiscard]] inline std::vector<PetscReal> makeCompactState(const ModelConstants& model,
                                                             std::span<const PetscReal> psi,
                                                             std::span<const PetscReal> v) {
    return makeCompactState(model.lattice(), psi, v);
}

[[nodiscard]] inline PhysicalFields recoverPhysicalFields(const ModelConstants& model,
                                                          std::span<const PetscReal> state) {
    return recoverPhysicalFields(model.lattice(), state);
}

// Finite-volume total mass sum_i h Psi_i of a flattened compact state.
[[nodiscard]] PetscReal totalMass(std::span<const PetscReal> state, PetscReal h);

} // namespace bgc::models::tsomcompact
