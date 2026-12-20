#include <bgclib/Models/TSOMCompact/Coeff.hpp>

#include <stdexcept>

// TSOMCompact coefficient assembly is split by responsibility:
//
//   computeInteriorCoefficients -> rows of interior control volumes
//   applyBoundaryCoefficients   -> first/last rows from the M boundary closure
//   computeBoundaryRHS          -> gamma(t) terms of the M boundary closure
//
// West face gradient, from the quadratic through M_b (x = 0), M_0 (h/2), and
// M_1 (3h/2), after eliminating M_b with alpha M_b + beta M_x = gamma:
//
//   M_x(0) = (9 alpha M_0 - alpha M_1 - 8 gamma) / (3 alpha h - 8 beta)
//
// East face gradient, symmetric:
//
//   M_x(L) = (alpha M_{n-2} - 9 alpha M_{n-1} + 8 gamma) / (3 alpha h + 8 beta)

namespace bgc::models::tsomcompact {

namespace {

struct CoefficientWorkData {
    PetscInt n {0};
    PetscReal h {0.0};
    PetscReal hinv {0.0};
    PetscReal dhdt {0.0};
    PetscReal diffusion {0.0};
    PetscReal lambda {0.0};
    PetscReal phi {0.0};
    PetscReal alphaw {0.0};
    PetscReal betaw {0.0};
    PetscReal alphae {0.0};
    PetscReal betae {0.0};
};

// Coefficients of the flux difference in a boundary row. The first row holds
// -(F_{3/2} - F_{1/2}) and the last row holds -(F_{n} - F_{n-1/2}), F = dM/dx.
struct BoundaryFluxRow {
    PetscReal self {0.0};
    PetscReal neighbor {0.0};
};

CoefficientWorkData makeWorkData(const Grid1D& grid,
                                 const TimeConfig& time,
                                 const Constants& constants,
                                 const BoundarySet& boundaries) {
    if (grid.nx < 3) {
        throw std::runtime_error("computeCoefficients(TSOMCompact): nx must be at least 3.");
    }
    if (!(time.dt > 0.0)) {
        throw std::runtime_error("computeCoefficients(TSOMCompact): dt must be positive.");
    }

    const BoundaryCondition& west = boundaries.west[0];
    const BoundaryCondition& east = boundaries.east[0];

    CoefficientWorkData w {
        .n = grid.nx,
        .h = controlVolumeSpacing(grid),
        .diffusion = constants.diffusion,
        .lambda = constants.lambda,
        .phi = constants.phi,
        .alphaw = west.alpha(),
        .betaw = west.beta(),
        .alphae = east.alpha(),
        .betae = east.beta(),
    };
    w.hinv = 1.0 / w.h;
    w.dhdt = w.h / time.dt;

    if (3.0 * w.alphaw * w.h - 8.0 * w.betaw == 0.0) {
        throw std::runtime_error("computeCoefficients(TSOMCompact): invalid west M boundary.");
    }
    if (3.0 * w.alphae * w.h + 8.0 * w.betae == 0.0) {
        throw std::runtime_error("computeCoefficients(TSOMCompact): invalid east M boundary.");
    }
    return w;
}

BoundaryFluxRow westFluxRow(const CoefficientWorkData& w) {
    const PetscReal denow = 1.0 / (3.0 * w.alphaw * w.h - 8.0 * w.betaw);
    return {
        .self = w.hinv + 9.0 * w.alphaw * denow,
        .neighbor = -w.hinv - w.alphaw * denow,
    };
}

BoundaryFluxRow eastFluxRow(const CoefficientWorkData& w) {
    const PetscReal denoe = 1.0 / (3.0 * w.alphae * w.h + 8.0 * w.betae);
    return {
        .self = w.hinv + 9.0 * w.alphae * denoe,
        .neighbor = -w.hinv - w.alphae * denoe,
    };
}

void setDiagonalBlock(StencilSet& A, const PetscInt n, const PetscReal value) {
    A.first.ncols = 1;
    A.first.col[0] = 0;
    A.first.coef[0] = value;

    A.interior.ncols = 1;
    A.interior.col[0] = 0;
    A.interior.coef[0] = value;

    A.last.ncols = 1;
    A.last.col[0] = n - 1;
    A.last.coef[0] = value;
}

// Interior row of diagonal + weight * (-M_{i-1} + 2 M_i - M_{i+1}) / h.
void setInteriorRow(StencilRow& row,
                    const CoefficientWorkData& w,
                    const PetscReal weight,
                    const PetscReal diagonal) {
    row.ncols = 3;
    row.col[0] = -1;
    row.coef[0] = -weight * w.hinv;
    row.col[1] = 0;
    row.coef[1] = diagonal + 2.0 * weight * w.hinv;
    row.col[2] = 1;
    row.coef[2] = -weight * w.hinv;
}

void computeInteriorCoefficients(Coefficients& tc, const CoefficientWorkData& w) {
    // Psi equation: h/dt Psi - (F_{i+1/2} - F_{i-1/2}) = h/dt Psi_old.
    setDiagonalBlock(tc.A11, w.n, w.dhdt);
    setInteriorRow(tc.A12.interior, w, 1.0, 0.0);

    // M equation: (h/dt + Lambda h) M - D (F_{i+1/2} - F_{i-1/2})
    //             - Lambda phi h Psi = h/dt M_old.
    setDiagonalBlock(tc.A21, w.n, -w.lambda * w.phi * w.h);
    setInteriorRow(tc.A22.interior, w, w.diffusion, w.dhdt + w.lambda * w.h);
}

void applyBoundaryCoefficients(Coefficients& tc, const CoefficientWorkData& w) {
    const BoundaryFluxRow west = westFluxRow(w);
    const BoundaryFluxRow east = eastFluxRow(w);
    const PetscReal mDiagonal = w.dhdt + w.lambda * w.h;

    {
        StencilSet& A = tc.A12;
        A.first.ncols = 2;
        A.first.col[0] = 0;
        A.first.coef[0] = west.self;
        A.first.col[1] = 1;
        A.first.coef[1] = west.neighbor;

        A.last.ncols = 2;
        A.last.col[0] = w.n - 2;
        A.last.coef[0] = east.neighbor;
        A.last.col[1] = w.n - 1;
        A.last.coef[1] = east.self;
    }

    {
        StencilSet& A = tc.A22;
        A.first.ncols = 2;
        A.first.col[0] = 0;
        A.first.coef[0] = mDiagonal + w.diffusion * west.self;
        A.first.col[1] = 1;
        A.first.coef[1] = w.diffusion * west.neighbor;

        A.last.ncols = 2;
        A.last.col[0] = w.n - 2;
        A.last.coef[0] = w.diffusion * east.neighbor;
        A.last.col[1] = w.n - 1;
        A.last.coef[1] = mDiagonal + w.diffusion * east.self;
    }
}

} // namespace

PetscReal controlVolumeSpacing(const Grid1D& grid) noexcept {
    return grid.nx > 0 ? grid.length / static_cast<PetscReal>(grid.nx) : 0.0;
}

Coefficients computeCoefficients(const Grid1D& grid,
                                 const TimeConfig& time,
                                 const Constants& constants,
                                 const BoundarySet& boundaries) {
    Coefficients tc {};
    const CoefficientWorkData w = makeWorkData(grid, time, constants, boundaries);

    computeInteriorCoefficients(tc, w);
    applyBoundaryCoefficients(tc, w);

    return tc;
}

RHSCoefficients computeBoundaryRHS(const Grid1D& grid,
                                   const Constants& constants,
                                   const BoundarySet& boundaries,
                                   const PetscReal t) {
    const PetscReal h = controlVolumeSpacing(grid);
    const BoundaryCondition& west = boundaries.west[0];
    const BoundaryCondition& east = boundaries.east[0];

    // The constant part of the boundary face flux, moved to the RHS. West:
    // +F_{1/2} contains -8 gamma / (3 alpha h - 8 beta). East: -F_{n} contains
    // -8 gamma / (3 alpha h + 8 beta).
    const PetscReal westFluxSource =
        8.0 * west.gamma(t) / (3.0 * west.alpha() * h - 8.0 * west.beta());
    const PetscReal eastFluxSource =
        8.0 * east.gamma(t) / (3.0 * east.alpha() * h + 8.0 * east.beta());

    return {
        .b1 = {
            .first = westFluxSource,
            .last = eastFluxSource,
        },
        .b2 = {
            .first = constants.diffusion * westFluxSource,
            .last = constants.diffusion * eastFluxSource,
        },
    };
}

DiscreteRHS buildBoundaryRHS(const Grid1D& grid, const RHSCoefficients& rhs) {
    const PetscInt n = grid.nx;
    return {
        .size = 2 * n,
        .entries = {
            {.row = 0, .value = rhs.b1.first},
            {.row = n - 1, .value = rhs.b1.last},
            {.row = n, .value = rhs.b2.first},
            {.row = 2 * n - 1, .value = rhs.b2.last},
        },
    };
}

} // namespace bgc::models::tsomcompact
