// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// Delhommeau_integrals — mirrors Delhommeau_integrals.f90
// Simpson-rule integration, Lagrange interpolation, tabulation construction
#pragma once

#include <vector>
#include "constants.hpp"

namespace capytaine {

template <typename Real>
void numerical_integration(
    Real r,
    Real z,
    int nb_integration_points,
    Real* integrals  // shape (NB_TABULATED_VALUES,)
);

template <typename Real>
void asymptotic_approximations(
    Real r,
    Real z,
    Real* integrals
);

template <typename Real>
void construct_tabulation(
    const Real* r_range,   int nr,
    const Real* z_range,   int nz,
    int nb_integration_points,
    Real* tabulated_integrals  // shape (nr, nz, NB_TABULATED_VALUES)
);

template <typename Real>
void default_r_spacing(
    int nr,
    Real rmax,
    int grid_shape,
    Real* r_range  // shape (nr,)
);

template <typename Real>
void default_z_spacing(
    int nz,
    Real zmin,
    int grid_shape,
    Real* z_range  // shape (nz,)
);

template <typename Real>
void pick_in_default_tabulation(
    Real r,
    Real z,
    int grid_shape,
    const Real* r_range,   int nr,
    const Real* z_range,   int nz,
    const Real* tabulated_integrals,
    Real* integrals
);

template <typename Real>
int nearest_r_index(Real r, const Real* r_range, int nr, int method);

template <typename Real>
int nearest_z_index(Real z, const Real* z_range, int nz, int method);

} // namespace capytaine
