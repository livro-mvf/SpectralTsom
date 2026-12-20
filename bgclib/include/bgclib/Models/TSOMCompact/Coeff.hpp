#pragma once

// TSOMCompact coefficient data and coefficient-building functions.
//
// Cell-centered finite volumes with implicit Euler in time. Each control
// volume equation is multiplied by h:
//
//   [ A11 A12 ] [ Psi ] = [ b1 ]
//   [ A21 A22 ] [ M   ]   [ b2 ]
//
//   A11 = h/dt I                      A12 = -L
//   A21 = -Lambda phi h I             A22 = (h/dt + Lambda h) I - D L
//
// where L is the flux-difference operator of M. The boundary condition
//
//   alpha_b M + beta_b dM/dx = gamma(t)
//
// is read from boundaries.west[0] and boundaries.east[0]; the second slot of
// each side is unused. The boundary face gradient comes from a quadratic
// through the boundary value and the first two cell centers, so the closure
// is second-order. Because both equations share the face flux dM/dx, the
// boundary condition alters A12, A22, b1, and b2 only.

#include <petsc.h>

#include <bgclib/Core/BoundarySet.hpp>
#include <bgclib/Core/Grid1D.hpp>
#include <bgclib/Core/TimeConfig.hpp>
#include <bgclib/Models/TSOMCompact/Model.hpp>
#include <bgclib/Numerics/DiscreteRHS.hpp>
#include <bgclib/Numerics/Stencil.hpp>

namespace bgc::models::tsomcompact {

struct StencilSet {
    // First control-volume row.
    StencilRow first;

    // Reusable interior row with columns stored as relative offsets.
    StencilRow interior;

    // Last control-volume row.
    StencilRow last;
};

struct Coefficients {
    // Psi equation, coefficients multiplying Psi.
    StencilSet A11;

    // Psi equation, coefficients multiplying M.
    StencilSet A12;

    // M equation, coefficients multiplying Psi.
    StencilSet A21;

    // M equation, coefficients multiplying M.
    StencilSet A22;
};

struct BoundaryRHS {
    // Source contribution added to the first control-volume equation.
    PetscReal first {0.0};

    // Source contribution added to the last control-volume equation.
    PetscReal last {0.0};
};

struct RHSCoefficients {
    // Boundary source contributions for the Psi equation.
    BoundaryRHS b1;

    // Boundary source contributions for the M equation.
    BoundaryRHS b2;
};

// Finite-volume spacing h = length / nx.
[[nodiscard]] PetscReal controlVolumeSpacing(const Grid1D& grid) noexcept;

// Builds all coefficient blocks for the given M boundary conditions.
[[nodiscard]] Coefficients computeCoefficients(const Grid1D& grid,
                                               const TimeConfig& time,
                                               const Constants& constants,
                                               const BoundarySet& boundaries);

// Same, building the canonical constants from the complete case specification.
[[nodiscard]] inline Coefficients computeCoefficients(const Grid1D& grid,
                                                      const TimeConfig& time,
                                                      const ModelConstants& model,
                                                      const BoundarySet& boundaries) {
    return computeCoefficients(grid, time, model.canonical(), boundaries);
}

// Builds boundary source terms at time t.
[[nodiscard]] RHSCoefficients computeBoundaryRHS(const Grid1D& grid,
                                                 const Constants& constants,
                                                 const BoundarySet& boundaries,
                                                 PetscReal t);

[[nodiscard]] inline RHSCoefficients computeBoundaryRHS(const Grid1D& grid,
                                                        const ModelConstants& model,
                                                        const BoundarySet& boundaries,
                                                        const PetscReal t) {
    return computeBoundaryRHS(grid, model.canonical(), boundaries, t);
}

// Converts boundary RHS coefficients into flattened row/value entries.
[[nodiscard]] DiscreteRHS buildBoundaryRHS(const Grid1D& grid,
                                           const RHSCoefficients& rhs);

} // namespace bgc::models::tsomcompact
