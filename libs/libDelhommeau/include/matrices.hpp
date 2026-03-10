// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// matrices — mirrors matrices.f90
// Performance-critical BEM matrix assembly with OpenMP parallelization
#pragma once

#include <complex>
#include "constants.hpp"

namespace capytaine {

/// Build the S and K influence matrices.
/// This is the main computational kernel.
template <typename Real>
void build_matrices(
    // Mesh data
    int nb_collocation_points,
    const Real* collocation_points,     // shape (nb_collocation_points, 3)
    const Real* dot_product_normals,    // shape (n, 3) where n depends on adjoint_double_layer
    int nb_vertices,
    int nb_faces,
    const Real* vertices,               // shape (nb_vertices, 3)
    const int* faces,                   // shape (nb_faces, 4), 0-based indexing
    const Real* centers,                // shape (nb_faces, 3)
    const Real* normals,                // shape (nb_faces, 3)
    const Real* areas,                  // shape (nb_faces,)
    const Real* radiuses,               // shape (nb_faces,)
    int nb_quad_points,
    const Real* quad_points,            // shape (nb_faces, nb_quad_points, 3)
    const Real* quad_weights,           // shape (nb_faces, nb_quad_points)
    // Solver parameters
    Real wavenumber,
    Real depth,
    // Tabulated data
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range,   int nr,
    const Real* tabulated_z_range,   int nz,
    const Real* tabulated_integrals,
    // Finite depth
    int finite_depth_method,
    const Real* prony_decomposition,  int nexp,
    const Real* dispersion_roots,     int n_roots,
    // Method selection
    int gf_singularities,
    bool adjoint_double_layer,
    // Outputs (in-place modification)
    std::complex<Real>* S,           // shape (nb_collocation_points, nb_faces)
    std::complex<Real>* K,           // shape (nb_collocation_points, nb_faces, k3) where k3 is 1 or 3
    int K_third_dim                  // 1 for early_dot_product, 3 otherwise
);

/// Add the diagonal +1/2 or +1 term to the K matrix.
template <typename Real>
void add_diagonal_term(
    const Real* centers,                // shape (centers_n, 3)
    const Real* dot_product_normals,    // shape (centers_n, 3)
    Real free_surface,
    std::complex<Real>* K,              // shape (n, m, k3)
    int centers_n,                      // number of rows in centers/dot_product_normals
    int n, int m, int k3
);

/// Build S and K using only the Rankine kernel (no wave term).
template <typename Real>
void add_rankine_term_only(
    int nb_collocation_points,
    const Real* collocation_points,
    const Real* dot_product_normals,
    int nb_vertices,
    int nb_faces,
    const Real* vertices,
    const int* faces,
    const Real* centers,
    const Real* normals,
    const Real* areas,
    const Real* radiuses,
    int nb_quad_points,
    const Real* quad_points,
    const Real* quad_weights,
    bool adjoint_double_layer,
    std::complex<Real>* S,
    std::complex<Real>* K,
    int K_third_dim
);

} // namespace capytaine
