// matrices.cpp
// Performance-critical BEM influence-matrix assembly.
//
// The outer loop over panels (j) is parallelized with OpenMP using
// dynamic scheduling.  For each (i, j) pair the full Green function
// is assembled: Rankine + reflected Rankine + wave term + (optionally)
// Prony decomposition + FinGreen3D.  Results are stored column-major
// into the S and K matrices, scaled by -1/(4π).

#include "matrices.hpp"
#include "Green_Rankine.hpp"
#include "Green_wave.hpp"
#include <cmath>
#include <complex>
#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace capytaine {

// =====================================================================
// Helper: extract row-major local arrays from column-major big arrays
// =====================================================================

// Extract point (i) from column-major (n, 3) array
template <typename T>
static inline void extract_point(const T* data, int n, int i, T* out) {
    out[0] = data[i];
    out[1] = data[i + n];
    out[2] = data[i + 2*n];
}

// Extract face_vertices for face j (4 vertices, 3 coords each) into row-major (4, 3)
template <typename Real>
static inline void extract_face_vertices(
    const int* faces, int nb_faces,
    const Real* vertices, int nb_vertices,
    int j, Real* face_verts)
{
    for (int v = 0; v < 4; v++) {
        int vi = faces[j + nb_faces * v]; // 0-based vertex index
        face_verts[v*3 + 0] = vertices[vi];
        face_verts[v*3 + 1] = vertices[vi + nb_vertices];
        face_verts[v*3 + 2] = vertices[vi + 2*nb_vertices];
    }
}

// Extract quad_points for face j: (nb_quad_points, 3) row-major from (nb_faces, nb_quad_points, 3) column-major
template <typename Real>
static inline void extract_quad_points(
    const Real* quad_points, int nb_faces, int nb_quad_points,
    int j, Real* local_qp)
{
    for (int q = 0; q < nb_quad_points; q++) {
        for (int d = 0; d < 3; d++) {
            local_qp[q*3 + d] = quad_points[j + nb_faces * (q + nb_quad_points * d)];
        }
    }
}

// Extract quad_weights for face j: (nb_quad_points,) from (nb_faces, nb_quad_points) column-major
template <typename Real>
static inline void extract_quad_weights(
    const Real* quad_weights, int nb_faces, int nb_quad_points,
    int j, Real* local_qw)
{
    for (int q = 0; q < nb_quad_points; q++) {
        local_qw[q] = quad_weights[j + nb_faces * q];
    }
}

// =====================================================================
// build_matrices
// =====================================================================

template <typename Real>
void build_matrices(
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
    Real wavenumber, Real depth,
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range, int nr,
    const Real* tabulated_z_range, int nz,
    const Real* tabulated_integrals,
    int finite_depth_method,
    const Real* prony_decomposition, int nexp,
    const Real* dispersion_roots, int n_roots,
    int gf_singularities,
    bool adjoint_double_layer,
    std::complex<Real>* S,
    std::complex<Real>* K,
    int K_third_dim)
{
    using C = Constants<Real>;

    bool derivative_wrt_first = adjoint_double_layer;
    bool finite_depth = !C::is_infinity(depth);
    bool finite_wavenumber = (C::ZERO < wavenumber) && !C::is_infinity(wavenumber);

    Real sign_reflected_Rankine = (gf_singularities == C::HIGH_FREQ) ? -C::ONE : C::ONE;

    // Determine the row count for dot_product_normals
    int dpn_rows = adjoint_double_layer ? nb_collocation_points : nb_faces;

    // The outer loop is over panels (j).  OpenMP dynamic scheduling
    // balances load because nearby panels require the expensive exact
    // Rankine formula while distant panels use the cheap one-point
    // approximation.
    #pragma omp parallel for schedule(dynamic)
    for (int j = 0; j < nb_faces; j++) {
        // Extract face-j data (local to this thread)
        Real face_center[3], face_normal[3];
        extract_point(centers, nb_faces, j, face_center);
        extract_point(normals, nb_faces, j, face_normal);
        Real face_area = areas[j];
        Real face_radius = radiuses[j];

        Real face_verts[12]; // 4 vertices * 3 coords
        extract_face_vertices(faces, nb_faces, vertices, nb_vertices, j, face_verts);

        Real* local_qp = new Real[nb_quad_points * 3];
        Real* local_qw = new Real[nb_quad_points];
        extract_quad_points(quad_points, nb_faces, nb_quad_points, j, local_qp);
        extract_quad_weights(quad_weights, nb_faces, nb_quad_points, j, local_qw);

        for (int i = 0; i < nb_collocation_points; i++) {
            Real coll_pt[3];
            extract_point(collocation_points, nb_collocation_points, i, coll_pt);

            std::complex<Real> int_G = C::CZERO;
            std::complex<Real> int_nablaG[3] = { C::CZERO, C::CZERO, C::CZERO };

            // ==================
            //  Rankine part
            // ==================
            Real int_G_rankine;
            Real int_nablaG_rankine[3];

            integral_of_Rankine<Real>(
                coll_pt, face_verts, face_center, face_normal,
                face_area, face_radius,
                derivative_wrt_first,
                int_G_rankine, int_nablaG_rankine);

            int_G += int_G_rankine;
            for (int d = 0; d < 3; d++) int_nablaG[d] += int_nablaG_rankine[d];

            // ===========================
            //  Reflected Rankine part
            // ===========================
            if (finite_depth && (finite_depth_method == C::LEGACY_FINITE_DEPTH)) {
                Real reflection_coeffs[2] = { -C::ONE, C::ZERO };
                one_point_integral_of_reflected_Rankine<Real>(
                    coll_pt, face_center, face_area,
                    derivative_wrt_first, reflection_coeffs,
                    int_G_rankine, int_nablaG_rankine);
            } else {
                Real reflection_coeffs[2] = { -C::ONE, C::ZERO };
                integral_of_reflected_Rankine<Real>(
                    coll_pt, face_verts, face_center, face_normal,
                    face_area, face_radius,
                    derivative_wrt_first, reflection_coeffs,
                    int_G_rankine, int_nablaG_rankine);
            }
            int_G += sign_reflected_Rankine * int_G_rankine;
            for (int d = 0; d < 3; d++)
                int_nablaG[d] += sign_reflected_Rankine * int_nablaG_rankine[d];

            if (gf_singularities == C::LOW_FREQ_WITH_RANKINE_PART) {
                int_nablaG[2] += Real(2) * wavenumber * int_G_rankine;
            }

            if (!finite_depth) {
                // ==============================
                //  Infinite depth wave part
                // ==============================
                if (finite_wavenumber) {
                    std::complex<Real> int_G_wave;
                    std::complex<Real> int_nablaG_wave[3];

                    integral_of_wave_part_infinite_depth<Real>(
                        coll_pt, face_center, face_area,
                        local_qp, local_qw, nb_quad_points,
                        wavenumber,
                        tabulation_nb_integration_points, tabulation_grid_shape,
                        tabulated_r_range, nr, tabulated_z_range, nz,
                        tabulated_integrals, gf_singularities,
                        derivative_wrt_first,
                        int_G_wave, int_nablaG_wave);

                    int_G += int_G_wave;
                    for (int d = 0; d < 3; d++) int_nablaG[d] += int_nablaG_wave[d];
                }
            } else {
                // ===========================
                //  FinGreen3D wave part
                // ===========================
                if (finite_depth_method == C::FINGREEN3D_METHOD) {
                    std::complex<Real> int_G_wave;
                    std::complex<Real> int_nablaG_wave[3];

                    integral_of_wave_part_fingreen3D<Real>(
                        coll_pt,
                        local_qp, local_qw, nb_quad_points,
                        wavenumber, depth,
                        dispersion_roots, n_roots,
                        derivative_wrt_first,
                        int_G_wave, int_nablaG_wave);

                    int_G += int_G_wave;
                    for (int d = 0; d < 3; d++) int_nablaG[d] += int_nablaG_wave[d];

                } else {
                    // Delhommeau's finite depth method

                    // ============================================
                    //  Supplementary Rankine parts in finite depth
                    // ============================================

                    // 1. Reflection through sea bottom
                    {
                        Real rc[2] = { -C::ONE, Real(-2)*depth };
                        integral_of_reflected_Rankine<Real>(
                            coll_pt, face_verts, face_center, face_normal,
                            face_area, face_radius,
                            derivative_wrt_first, rc,
                            int_G_rankine, int_nablaG_rankine);
                        int_G += int_G_rankine;  // Not sign_reflected_Rankine!
                        for (int d = 0; d < 3; d++) int_nablaG[d] += int_nablaG_rankine[d];
                    }

                    // 2. Reflection through sea bottom and free surface
                    {
                        Real rc[2] = { C::ONE, Real(-2)*depth };
                        one_point_integral_of_reflected_Rankine<Real>(
                            coll_pt, face_center, face_area,
                            derivative_wrt_first, rc,
                            int_G_rankine, int_nablaG_rankine);
                        int_G += sign_reflected_Rankine * int_G_rankine;
                        for (int d = 0; d < 3; d++)
                            int_nablaG[d] += sign_reflected_Rankine * int_nablaG_rankine[d];
                    }

                    // 3. Reflection through free surface and sea bottom
                    {
                        Real rc[2] = { C::ONE, Real(2)*depth };
                        one_point_integral_of_reflected_Rankine<Real>(
                            coll_pt, face_center, face_area,
                            derivative_wrt_first, rc,
                            int_G_rankine, int_nablaG_rankine);
                        int_G += sign_reflected_Rankine * int_G_rankine;
                        for (int d = 0; d < 3; d++)
                            int_nablaG[d] += sign_reflected_Rankine * int_nablaG_rankine[d];
                    }

                    // 4. Reflection through sea bottom, free surface, and sea bottom
                    {
                        Real rc[2] = { -C::ONE, Real(-4)*depth };
                        one_point_integral_of_reflected_Rankine<Real>(
                            coll_pt, face_center, face_area,
                            derivative_wrt_first, rc,
                            int_G_rankine, int_nablaG_rankine);
                        int_G += sign_reflected_Rankine * int_G_rankine;
                        for (int d = 0; d < 3; d++)
                            int_nablaG[d] += sign_reflected_Rankine * int_nablaG_rankine[d];
                    }

                    // ======================================
                    //  Delhommeau's finite depth wave term
                    // ======================================
                    if (finite_wavenumber) {
                        std::complex<Real> int_G_wave;
                        std::complex<Real> int_nablaG_wave[3];

                        integral_of_wave_parts_finite_depth<Real>(
                            coll_pt, face_center, face_area,
                            local_qp, local_qw, nb_quad_points,
                            wavenumber, depth,
                            tabulation_nb_integration_points, tabulation_grid_shape,
                            tabulated_r_range, nr, tabulated_z_range, nz,
                            tabulated_integrals, gf_singularities,
                            derivative_wrt_first,
                            int_G_wave, int_nablaG_wave);

                        int_G += int_G_wave;
                        for (int d = 0; d < 3; d++) int_nablaG[d] += int_nablaG_wave[d];
                    }

                    // Prony decomposition part
                    {
                        std::complex<Real> int_G_wave;
                        std::complex<Real> int_nablaG_wave[3];

                        integral_of_prony_decomp_finite_depth<Real>(
                            coll_pt, face_verts, face_center, face_normal,
                            face_area, face_radius,
                            depth,
                            prony_decomposition, nexp,
                            derivative_wrt_first,
                            int_G_wave, int_nablaG_wave);

                        int_G += int_G_wave;
                        for (int d = 0; d < 3; d++) int_nablaG[d] += int_nablaG_wave[d];
                    }
                }
            }

            // ===================
            //  Store in matrices
            // ===================
            // S is column-major (nb_collocation_points, nb_faces)
            S[i + nb_collocation_points * j] = C::MINUS_ONE_OVER_FOURPI * int_G;

            if (K_third_dim == 1) {
                // early_dot_product=True
                Real dpn[3];
                if (adjoint_double_layer) {
                    extract_point(dot_product_normals, nb_collocation_points, i, dpn);
                } else {
                    extract_point(dot_product_normals, nb_faces, j, dpn);
                }
                std::complex<Real> dot = dpn[0]*int_nablaG[0] + dpn[1]*int_nablaG[1] + dpn[2]*int_nablaG[2];
                K[i + nb_collocation_points * j] = C::MINUS_ONE_OVER_FOURPI * dot;
            } else {
                // K is column-major (nb_collocation_points, nb_faces, 3)
                for (int d = 0; d < 3; d++) {
                    K[i + nb_collocation_points * (j + nb_faces * d)] = C::MINUS_ONE_OVER_FOURPI * int_nablaG[d];
                }
            }
        }

        delete[] local_qp;
        delete[] local_qw;
    }
}

// =====================================================================
// add_diagonal_term
// =====================================================================

template <typename Real>
void add_diagonal_term(
    const Real* centers,
    const Real* dot_product_normals,
    Real free_surface,
    std::complex<Real>* K,
    int centers_n, int n, int m, int k3)
{
    using C = Constants<Real>;

    int nm = std::min(n, m);

    #pragma omp parallel for
    for (int i = 0; i < nm; i++) {
        // centers is column-major (centers_n, 3): z-coordinate at centers[i + 2*centers_n]
        Real diagonal_coef;
        if (std::abs(centers[i + 2*centers_n] - free_surface) < Real(1e-8)) {
            diagonal_coef = C::ONE;
        } else {
            diagonal_coef = C::ONE / Real(2);
        }

        if (k3 == 1) {
            // early_dot_product: K is (n, m) column-major
            K[i + n * i] += diagonal_coef;
        } else {
            // K is (n, m, k3) column-major
            for (int d = 0; d < k3; d++) {
                // dot_product_normals is column-major (centers_n, 3)
                Real dpn_d = dot_product_normals[i + centers_n * d];
                K[i + n * (i + m * d)] += diagonal_coef * dpn_d;
            }
        }
    }
}

// =====================================================================
// add_rankine_term_only
// =====================================================================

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
    int K_third_dim)
{
    using C = Constants<Real>;

    bool derivative_wrt_first = adjoint_double_layer;

    #pragma omp parallel for schedule(dynamic)
    for (int j = 0; j < nb_faces; j++) {
        Real face_center[3], face_normal[3];
        extract_point(centers, nb_faces, j, face_center);
        extract_point(normals, nb_faces, j, face_normal);
        Real face_area = areas[j];
        Real face_radius = radiuses[j];

        Real face_verts[12];
        extract_face_vertices(faces, nb_faces, vertices, nb_vertices, j, face_verts);

        for (int i = 0; i < nb_collocation_points; i++) {
            Real coll_pt[3];
            extract_point(collocation_points, nb_collocation_points, i, coll_pt);

            Real int_G_rankine;
            Real int_nablaG_rankine[3];

            integral_of_Rankine<Real>(
                coll_pt, face_verts, face_center, face_normal,
                face_area, face_radius,
                derivative_wrt_first,
                int_G_rankine, int_nablaG_rankine);

            S[i + nb_collocation_points * j] += C::MINUS_ONE_OVER_FOURPI * int_G_rankine;

            if (K_third_dim == 1) {
                Real dpn[3];
                if (adjoint_double_layer) {
                    extract_point(dot_product_normals, nb_collocation_points, i, dpn);
                } else {
                    extract_point(dot_product_normals, nb_faces, j, dpn);
                }
                std::complex<Real> dot = dpn[0]*int_nablaG_rankine[0]
                                       + dpn[1]*int_nablaG_rankine[1]
                                       + dpn[2]*int_nablaG_rankine[2];
                K[i + nb_collocation_points * j] += C::MINUS_ONE_OVER_FOURPI * dot;
            } else {
                for (int d = 0; d < 3; d++) {
                    K[i + nb_collocation_points * (j + nb_faces * d)] +=
                        C::MINUS_ONE_OVER_FOURPI * int_nablaG_rankine[d];
                }
            }
        }
    }
}

// =====================================================================
// Explicit template instantiations
// =====================================================================

template void build_matrices<double>(int, const double*, const double*, int, int, const double*, const int*, const double*, const double*, const double*, const double*, int, const double*, const double*, double, double, int, int, const double*, int, const double*, int, const double*, int, const double*, int, const double*, int, int, bool, std::complex<double>*, std::complex<double>*, int);
template void build_matrices<float>(int, const float*, const float*, int, int, const float*, const int*, const float*, const float*, const float*, const float*, int, const float*, const float*, float, float, int, int, const float*, int, const float*, int, const float*, int, const float*, int, const float*, int, int, bool, std::complex<float>*, std::complex<float>*, int);

template void add_diagonal_term<double>(const double*, const double*, double, std::complex<double>*, int, int, int, int);
template void add_diagonal_term<float>(const float*, const float*, float, std::complex<float>*, int, int, int, int);

template void add_rankine_term_only<double>(int, const double*, const double*, int, int, const double*, const int*, const double*, const double*, const double*, const double*, int, const double*, const double*, bool, std::complex<double>*, std::complex<double>*, int);
template void add_rankine_term_only<float>(int, const float*, const float*, int, int, const float*, const int*, const float*, const float*, const float*, const float*, int, const float*, const float*, bool, std::complex<float>*, std::complex<float>*, int);

} // namespace capytaine
