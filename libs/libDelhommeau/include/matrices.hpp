// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
/// @file matrices.hpp
/// @brief Performance-critical BEM influence-matrix assembly with OpenMP.
///
/// The main computational kernel is build_matrices(), which assembles the
/// single-layer (S) and double-layer (K) influence matrices of the
/// Boundary Element Method.  Each matrix element is the integral of the
/// Green function (and its gradient) over a panel, summing Rankine,
/// reflected Rankine, and wave contributions.
///
/// The outer loop over panels is parallelized with OpenMP using dynamic
/// scheduling to balance load across panels of varying distance.
#pragma once

#include <complex>
#include "constants.hpp"

namespace capytaine {

/// Build the single-layer (S) and double-layer (K) BEM influence matrices.
///
/// This is the main computational kernel.  For each (collocation point, panel)
/// pair, it evaluates:
///   - The Rankine integral (1/r kernel)
///   - The reflected Rankine integral (free-surface image)
///   - The wave part (infinite or finite depth)
///   - The Prony-decomposition correction (finite depth only)
/// and stores the results scaled by -1/(4π) into S and K.
///
/// @param[in]  nb_collocation_points  Number of field points.
/// @param[in]  collocation_points     Field point coordinates (n × 3, column-major).
/// @param[in]  dot_product_normals    Normals for the K dot product (n × 3, column-major).
/// @param[in]  nb_vertices, nb_faces  Mesh dimensions.
/// @param[in]  vertices               Vertex coordinates (nb_vertices × 3, column-major).
/// @param[in]  faces                  Face connectivity (nb_faces × 4, column-major, 0-based).
/// @param[in]  centers, normals, areas, radiuses  Panel geometry arrays.
/// @param[in]  nb_quad_points         Quadrature points per panel.
/// @param[in]  quad_points            Quadrature nodes (nb_faces × nb_quad_points × 3, col-major).
/// @param[in]  quad_weights           Quadrature weights (nb_faces × nb_quad_points, col-major).
/// @param[in]  wavenumber, depth      Physical parameters (depth = ∞ for infinite depth).
/// @param[in]  tabulation_*           Delhommeau tabulation data.
/// @param[in]  finite_depth_method    Method enum for finite depth.
/// @param[in]  prony_decomposition, nexp   Prony coefficients (2 × nexp).
/// @param[in]  dispersion_roots, n_roots   FinGreen3D dispersion roots.
/// @param[in]  gf_singularities       Singularity extraction strategy enum.
/// @param[in]  adjoint_double_layer   If true, ∇G is w.r.t. field point.
/// @param[in,out] S                   Output S matrix (n × m, column-major).
/// @param[in,out] K                   Output K matrix (n × m [× 3], column-major).
/// @param[in]  K_third_dim            1 if early dot product, 3 otherwise.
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

/// Add the +½ (body) or +1 (free surface) diagonal term to the K matrix.
///
/// Panels whose z-coordinate is on the free surface receive +1;
/// all others receive +½.  When K_third_dim > 1 the diagonal is
/// multiplied by the corresponding normal component.
///
/// @param[in]  centers               Panel centroids (centers_n × 3, column-major).
/// @param[in]  dot_product_normals   Normals (centers_n × 3, column-major).
/// @param[in]  free_surface          z-coordinate of the free surface.
/// @param[in,out] K                  K matrix to modify in-place.
/// @param[in]  centers_n, n, m, k3   Dimensions.
template <typename Real>
void add_diagonal_term(
    const Real* centers,                // shape (centers_n, 3)
    const Real* dot_product_normals,    // shape (centers_n, 3)
    Real free_surface,
    std::complex<Real>* K,              // shape (n, m, k3)
    int centers_n,                      // number of rows in centers/dot_product_normals
    int n, int m, int k3
);

/// Build S and K using only the Rankine (1/r) kernel, without any wave term.
///
/// Used for problems with no free surface (e.g., rigid-wall or infinite domain).
///
/// @param[in]  nb_collocation_points  Number of field points.
/// @param[in]  collocation_points     Field point coordinates.
/// @param[in]  dot_product_normals    Normals for K.
/// @param[in]  nb_vertices, nb_faces  Mesh dimensions.
/// @param[in]  vertices, faces, centers, normals, areas, radiuses  Mesh data.
/// @param[in]  nb_quad_points, quad_points, quad_weights  Panel quadrature.
/// @param[in]  adjoint_double_layer   Gradient direction flag.
/// @param[in,out] S, K               Output matrices (accumulated, not zeroed).
/// @param[in]  K_third_dim            1 or 3.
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
