// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// Green_wave — mirrors Green_wave.f90
// Orchestrates Green's function computation (infinite + finite depth)
#pragma once

#include <complex>
#include "constants.hpp"

namespace capytaine {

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

// Compute dispersion roots using FinGreen3D's dispersion() routine.
// Returns a vector of nk roots.
template <typename Real>
void compute_dispersion_roots(
    int nk,
    Real omega2_over_g,
    Real depth,
    Real* roots  // shape (nk,)
);

} // namespace capytaine
