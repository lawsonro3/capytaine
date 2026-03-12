// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
/// @file Green_wave.hpp
/// @brief Wave part of the free-surface Green function for infinite and finite depth.
///
/// These functions compute the oscillatory (wave) contribution to the
/// Green function G(x, ξ) = G_Rankine + G_wave, where G_wave encodes
/// the free-surface boundary condition.  Both point-evaluation and panel-
/// integrated forms are provided.
///
/// Infinite-depth methods:
///   - Tabulated Delhommeau integrals (LEGACY_GRID or SCALED_NEMOH3_GRID)
///   - Liang-Wu-Noblesse analytical formula (LIANG_WU_NOBLESSE)
///
/// Finite-depth methods:
///   - Delhommeau's method of images + Prony decomposition (LEGACY / NEWER)
///   - FinGreen3D library (FINGREEN3D_METHOD)
#pragma once

#include <complex>
#include "constants.hpp"

namespace capytaine {

/// Evaluate the wave part of the infinite-depth Green function at a single
/// pair of source and field points.
///
/// @param[in]  x0i  Field point (3,).
/// @param[in]  x0j  Source point (3,).
/// @param[in]  wavenumber  Free-surface wave number k.
/// @param[in]  tabulation_nb_integration_points  Quadrature order for on-the-fly integration.
/// @param[in]  tabulation_grid_shape  Grid type enum (or LIANG_WU_NOBLESSE).
/// @param[in]  tabulated_r_range, nr, tabulated_z_range, nz  Tabulation axes.
/// @param[in]  tabulated_integrals  Precomputed tabulation data.
/// @param[in]  gf_singularities  Singularity extraction strategy enum.
/// @param[out] g       Complex Green function value.
/// @param[out] nablag  Complex gradient (3,).
template <typename Real>
void wave_part_infinite_depth(
    const Real* x0i,           // shape (3,)
    const Real* x0j,           // shape (3,)
    Real wavenumber,
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range,   int nr,
    const Real* tabulated_z_range,   int nz,
    const Real* tabulated_integrals,
    int gf_singularities,
    std::complex<Real>& g,
    std::complex<Real>* nablag  // shape (3,)
);

/// Integrate the wave part of the infinite-depth Green function over a
/// quadrilateral panel using numerical quadrature.
///
/// Self-interaction on the free surface (r ≈ 0, z ≈ 0) is handled
/// analytically via integral_of_singularity_on_free_surface().
///
/// @param[in]  collocation_point  Field point (3,).
/// @param[in]  face_center        Panel centroid (3,).
/// @param[in]  face_area          Panel area.
/// @param[in]  quad_points        Quadrature nodes on the panel (nb_quad_points × 3).
/// @param[in]  quad_weights       Quadrature weights (nb_quad_points,).
/// @param[in]  nb_quad_points     Number of quadrature points.
/// @param[in]  wavenumber         Free-surface wave number k.
/// @param[in]  tabulation_nb_integration_points  Quadrature order for tabulation lookup.
/// @param[in]  tabulation_grid_shape  Grid type enum.
/// @param[in]  tabulated_r_range, nr, tabulated_z_range, nz  Tabulation axes.
/// @param[in]  tabulated_integrals  Precomputed tabulation data.
/// @param[in]  gf_singularities  Singularity extraction strategy.
/// @param[in]  derivative_wrt_first_variable  Gradient direction flag.
/// @param[out] int_G_wave         Panel-integrated Green function.
/// @param[out] int_nablaG_wave    Panel-integrated gradient (3,).
template <typename Real>
void integral_of_wave_part_infinite_depth(
    const Real* collocation_point,
    const Real* face_center,
    Real face_area,
    const Real* quad_points,     // shape (nb_quad_points, 3)
    const Real* quad_weights,    // shape (nb_quad_points,)
    int nb_quad_points,
    Real wavenumber,
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range,   int nr,
    const Real* tabulated_z_range,   int nz,
    const Real* tabulated_integrals,
    int gf_singularities,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave
);

/// Compute the wave part for finite depth using Delhommeau's method of
/// images (4 reflected infinite-depth problems).
///
/// The four image problems correspond to reflections through:
///   1. Original (x, face)
///   2. Reflected x through the sea bottom (x_sym, face)
///   3. Reflected face through the sea bottom (x, face_sym)
///   4. Both reflected (x_sym, face_sym)
///
/// Results are scaled by the finite-depth coefficient A(kh).
///
/// @param[in]  collocation_point  Field point (3,).
/// @param[in]  face_center, face_area  Panel geometry.
/// @param[in]  quad_points, quad_weights, nb_quad_points  Panel quadrature.
/// @param[in]  wavenumber, depth  Physical parameters.
/// @param[in]  tabulation_*  Tabulation data (same as infinite depth).
/// @param[in]  gf_singularities  Singularity extraction strategy.
/// @param[in]  derivative_wrt_first_variable  Gradient direction flag.
/// @param[out] int_G_wave, int_nablaG_wave  Integrated results.
template <typename Real>
void integral_of_wave_parts_finite_depth(
    const Real* collocation_point,
    const Real* face_center,
    Real face_area,
    const Real* quad_points,
    const Real* quad_weights,
    int nb_quad_points,
    Real wavenumber,
    Real depth,
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range,   int nr,
    const Real* tabulated_z_range,   int nz,
    const Real* tabulated_integrals,
    int gf_singularities,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave
);

/// Compute the Prony-decomposition contribution to the finite-depth
/// Green function, integrated over a panel.
///
/// The Prony decomposition approximates part of the finite-depth kernel
/// as a sum of exponentials: Σ aₖ exp(λₖ · z_reflected).  Each term is
/// evaluated as a reflected Rankine integral with 4 reflection cases
/// (combinations of free-surface and sea-bottom reflections).
///
/// @param[in]  collocation_point  Field point (3,).
/// @param[in]  face_vertices      Panel vertices (4×3, row-major).
/// @param[in]  face_center, face_normal, face_area, face_radius  Panel geometry.
/// @param[in]  depth              Water depth.
/// @param[in]  prony_decomposition  Coefficients (2 × nexp): row 0 = λ, row 1 = a.
/// @param[in]  nexp               Number of exponential terms.
/// @param[in]  derivative_wrt_first_variable  Gradient direction flag.
/// @param[out] int_G_wave, int_nablaG_wave  Integrated results.
template <typename Real>
void integral_of_prony_decomp_finite_depth(
    const Real* collocation_point,
    const Real* face_vertices,   // shape (4, 3)
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    Real depth,
    const Real* prony_decomposition,  // shape (2, nexp)
    int nexp,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave
);

/// Compute the wave part of the finite-depth Green function using the
/// FinGreen3D library, integrated over a panel via quadrature.
///
/// @param[in]  collocation_point  Field point (3,).
/// @param[in]  quad_points        Quadrature nodes (nb_quad_points × 3, row-major).
/// @param[in]  quad_weights       Quadrature weights (nb_quad_points,).
/// @param[in]  nb_quad_points     Number of quadrature points.
/// @param[in]  wavenumber, depth  Physical parameters.
/// @param[in]  dispersion_roots   Dispersion relation roots (n_roots,).
/// @param[in]  n_roots            Number of roots.
/// @param[in]  derivative_wrt_first_variable  Gradient direction flag.
/// @param[out] int_G_wave, int_nablaG_wave  Integrated results.
template <typename Real>
void integral_of_wave_part_fingreen3D(
    const Real* collocation_point,    // shape (3,)
    const Real* quad_points,          // shape (nb_quad_points, 3), row-major
    const Real* quad_weights,         // shape (nb_quad_points,)
    int nb_quad_points,
    Real wavenumber,
    Real depth,
    const Real* dispersion_roots,     // shape (n_roots,)
    int n_roots,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave  // shape (3,)
);

/// Compute the roots of the finite-depth dispersion relation using
/// FinGreen3D's dispersion() routine.
///
/// @param[in]  nk             Number of roots to compute.
/// @param[in]  omega2_over_g  ω²/g.
/// @param[in]  depth          Water depth.
/// @param[out] roots          Output array of length nk.
template <typename Real>
void compute_dispersion_roots(
    int nk,
    Real omega2_over_g,
    Real depth,
    Real* roots  // shape (nk,)
);

} // namespace capytaine
