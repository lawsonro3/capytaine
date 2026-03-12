// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
/// @file Delhommeau_integrals.hpp
/// @brief Tabulation construction, numerical integration, and Lagrange
///        interpolation for the Delhommeau Green function integrals.
///
/// The five tabulated quantities (NB_TABULATED_VALUES = 5) correspond to
/// the real and imaginary parts of Z₁ and Z₂ and the value Z₃, which
/// together describe the free-surface wave part of the infinite-depth
/// Green function.  See Delhommeau's thesis (1987) for details.
#pragma once

#include <vector>
#include "constants.hpp"

namespace capytaine {

/// Compute the five Delhommeau integrals at a single (r, z) point by
/// Simpson-rule quadrature over the angle θ.
///
/// @param[in]  r   Non-dimensional horizontal distance (≥ 0).
/// @param[in]  z   Non-dimensional vertical coordinate (≤ 0).
/// @param[in]  nb_integration_points  Number of quadrature points.
/// @param[out] integrals  Array of length NB_TABULATED_VALUES to receive the results.
template <typename Real>
void numerical_integration(
    Real r,
    Real z,
    int nb_integration_points,
    Real* integrals  // shape (NB_TABULATED_VALUES,)
);

/// Compute the five Delhommeau integrals using asymptotic (large-distance)
/// approximations, valid when r or |z| is large.
///
/// @param[in]  r   Non-dimensional horizontal distance (should be > 0).
/// @param[in]  z   Non-dimensional vertical coordinate (≤ 0).
/// @param[out] integrals  Array of length NB_TABULATED_VALUES.
template <typename Real>
void asymptotic_approximations(
    Real r,
    Real z,
    Real* integrals
);

/// Precompute the tabulation of Delhommeau integrals on a 2-D (r, z) grid.
///
/// @param[in]  r_range  Array of r values (length nr).
/// @param[in]  nr       Number of r values.
/// @param[in]  z_range  Array of z values (length nz, all ≤ 0).
/// @param[in]  nz       Number of z values.
/// @param[in]  nb_integration_points  Quadrature points per (r,z) evaluation.
/// @param[out] tabulated_integrals  Output array of shape (nr, nz, NB_TABULATED_VALUES),
///             stored in column-major order.
template <typename Real>
void construct_tabulation(
    const Real* r_range,   int nr,
    const Real* z_range,   int nz,
    int nb_integration_points,
    Real* tabulated_integrals  // shape (nr, nz, NB_TABULATED_VALUES)
);

/// Generate the default r-coordinate spacing for tabulation.
///
/// Two grid layouts are supported: LEGACY_GRID (Nemoh 2 spacing) and
/// SCALED_NEMOH3_GRID (improved log-linear spacing up to rmax).
///
/// @param[in]  nr          Number of grid points.
/// @param[in]  rmax        Maximum r value (used only for SCALED_NEMOH3_GRID).
/// @param[in]  grid_shape  Grid type enum (LEGACY_GRID or SCALED_NEMOH3_GRID).
/// @param[out] r_range     Output array of length nr.
template <typename Real>
void default_r_spacing(
    int nr,
    Real rmax,
    int grid_shape,
    Real* r_range  // shape (nr,)
);

/// Generate the default z-coordinate spacing for tabulation.
///
/// @param[in]  nz          Number of grid points.
/// @param[in]  zmin        Most-negative z value.
/// @param[in]  grid_shape  Grid type enum.
/// @param[out] z_range     Output array of length nz (all values ≤ 0).
template <typename Real>
void default_z_spacing(
    int nz,
    Real zmin,
    int grid_shape,
    Real* z_range  // shape (nz,)
);

/// Look up the five Delhommeau integrals at an arbitrary (r, z) point by
/// bi-quadratic Lagrange interpolation in the precomputed tabulation.
///
/// @param[in]  r, z        Query point.
/// @param[in]  grid_shape  Grid type enum (determines index-finding strategy).
/// @param[in]  r_range, nr  Tabulation r-axis.
/// @param[in]  z_range, nz  Tabulation z-axis.
/// @param[in]  tabulated_integrals  Tabulation data (nr × nz × 5).
/// @param[out] integrals   Output array of length NB_TABULATED_VALUES.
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

/// Find the nearest tabulation index along the r-axis for a given value.
///
/// @param[in] r        Query r value.
/// @param[in] r_range  Tabulation r-axis.
/// @param[in] nr       Length of r_range.
/// @param[in] method   Grid type enum.
/// @return             0-based index into r_range.
template <typename Real>
int nearest_r_index(Real r, const Real* r_range, int nr, int method);

/// Find the nearest tabulation index along the z-axis for a given value.
///
/// @param[in] z        Query z value (≤ 0).
/// @param[in] z_range  Tabulation z-axis.
/// @param[in] nz       Length of z_range.
/// @param[in] method   Grid type enum.
/// @return             0-based index into z_range.
template <typename Real>
int nearest_z_index(Real z, const Real* z_range, int nz, int method);

} // namespace capytaine
