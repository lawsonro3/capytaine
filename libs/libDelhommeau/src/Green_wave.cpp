// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// Green_wave.cpp
// Wave part of the free-surface Green function.
//
// This file orchestrates the computation of G_wave for both infinite
// and finite depth.  The infinite-depth wave part is obtained either
// from tabulated Delhommeau integrals or the Liang-Wu-Noblesse
// analytical formula.  For finite depth, Delhommeau's method of images
// combines four reflected infinite-depth problems plus a Prony-
// decomposition correction, or alternatively the FinGreen3D library.

#include "Green_wave.hpp"
#include "Delhommeau_integrals.hpp"
#include "Green_Rankine.hpp"
#include "LiangWuNoblesseWaveTerm.hpp"
#include "FinGreen3D.hpp"
#include <cmath>
#include <complex>
#include <cstring>

namespace capytaine {

// =====================================================================
// Helper: integral_of_singularity_on_free_surface
// =====================================================================

// Analytical formula for the self-interaction term when the collocation
// point lies on the free surface (r ≈ 0, z ≈ 0).  The logarithmic
// singularity of the Green function is integrated analytically.
template <typename Real>
static void integral_of_singularity_on_free_surface(
    Real face_area, Real wavenumber,
    std::complex<Real>& int_G,
    std::complex<Real>* int_nablaG)
{
    using C = Constants<Real>;
    int_G = wavenumber * face_area * (
        (Real(1) - std::log(wavenumber * wavenumber * face_area / C::PI))
        + Real(2) * (C::EULER_GAMMA - C::LOG_2) - Real(2) * C::PI * C::II
    );
    int_nablaG[0] = C::CZERO;
    int_nablaG[1] = C::CZERO;
    int_nablaG[2] = wavenumber * (int_G + Real(4) * std::sqrt(C::PI * face_area));
}

// =====================================================================
// wave_part_infinite_depth
// =====================================================================

template <typename Real>
void wave_part_infinite_depth(
    const Real* x0i, const Real* x0j,
    Real wavenumber,
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range, int nr,
    const Real* tabulated_z_range, int nz,
    const Real* tabulated_integrals,
    int gf_singularities,
    std::complex<Real>& G,
    std::complex<Real>* nablaG)
{
    using C = Constants<Real>;

    Real dx1 = x0i[0] - x0j[0];
    Real dx2 = x0i[1] - x0j[1];
    Real r = wavenumber * std::sqrt(dx1*dx1 + dx2*dx2);
    Real z = wavenumber * (x0i[2] + x0j[2]);
    Real r1 = std::hypot(r, z);

    Real drdx1, drdx2, dzdx3;
    if (std::abs(r) > Real(16) * std::numeric_limits<Real>::epsilon()) {
        drdx1 = wavenumber * wavenumber * dx1 / r;
        drdx2 = wavenumber * wavenumber * dx2 / r;
    } else {
        drdx1 = C::ZERO;
        drdx2 = C::ZERO;
    }
    dzdx3 = wavenumber;

    if (tabulation_grid_shape == C::LIANG_WU_NOBLESSE) {
        std::complex<Real> G_, dGdr_;
        HavelockGF<Real>(r, z, G_, dGdr_);
        G = -G_;
        std::complex<Real> dGdr = -dGdr_;
        nablaG[0] = drdx1 * dGdr;
        nablaG[1] = drdx2 * dGdr;
        nablaG[2] = dzdx3 * (G + Real(2)/r1);
    } else {
        Real integrals[C::NB_TABULATED_VALUES];

        if (nz <= 1 || nr <= 1) {
            numerical_integration<Real>(r, z, tabulation_nb_integration_points, integrals);
        } else {
            if ((std::abs(z) < std::abs(tabulated_z_range[nz - 1]))
                && (r < tabulated_r_range[nr - 1])) {
                pick_in_default_tabulation<Real>(
                    r, z, tabulation_grid_shape,
                    tabulated_r_range, nr,
                    tabulated_z_range, nz,
                    tabulated_integrals, integrals);
            } else {
                asymptotic_approximations<Real>(std::max(r, Real(1e-10)), z, integrals);
            }
        }

        std::complex<Real> dGdr;
        if (gf_singularities == C::LOW_FREQ || gf_singularities == C::LOW_FREQ_WITH_RANKINE_PART) {
            G = std::complex<Real>(integrals[0], integrals[2]);
            dGdr = std::complex<Real>(integrals[3], integrals[4]);
            nablaG[0] = drdx1 * dGdr;
            nablaG[1] = drdx2 * dGdr;
            if (gf_singularities == C::LOW_FREQ) {
                nablaG[2] = dzdx3 * (G + Real(2)/r1);
            } else {
                nablaG[2] = dzdx3 * G;
            }
        } else { // HIGH_FREQ
            G = std::complex<Real>(integrals[1], integrals[2]);
            dGdr = std::complex<Real>(integrals[3], integrals[4]);
            nablaG[0] = drdx1 * dGdr - Real(2)*drdx1*r/(r1*r1*r1);
            nablaG[1] = drdx2 * dGdr - Real(2)*drdx2*r/(r1*r1*r1);
            nablaG[2] = dzdx3 * G    - Real(2)*dzdx3*z/(r1*r1*r1);
        }
    }

    G = wavenumber * G;
    nablaG[0] = wavenumber * nablaG[0];
    nablaG[1] = wavenumber * nablaG[1];
    nablaG[2] = wavenumber * nablaG[2];
}

// =====================================================================
// integral_of_wave_part_infinite_depth
// =====================================================================

template <typename Real>
void integral_of_wave_part_infinite_depth(
    const Real* collocation_point,
    const Real* face_center, Real face_area,
    const Real* quad_points, const Real* quad_weights, int nb_quad_points,
    Real wavenumber,
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range, int nr,
    const Real* tabulated_z_range, int nz,
    const Real* tabulated_integrals,
    int gf_singularities,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave)
{
    using C = Constants<Real>;

    Real dx1 = collocation_point[0] - face_center[0];
    Real dx2 = collocation_point[1] - face_center[1];
    Real r = wavenumber * std::sqrt(dx1*dx1 + dx2*dx2);
    Real z = wavenumber * (collocation_point[2] + face_center[2]);

    if ((std::abs(r) < Real(1e-10)) && (std::abs(z) < Real(1e-10))) {
        // Self-interaction on free surface
        integral_of_singularity_on_free_surface<Real>(
            face_area, wavenumber, int_G_wave, int_nablaG_wave);
    } else {
        // Numerical quadrature
        int_G_wave = C::CZERO;
        int_nablaG_wave[0] = C::CZERO;
        int_nablaG_wave[1] = C::CZERO;
        int_nablaG_wave[2] = C::CZERO;

        for (int q = 0; q < nb_quad_points; q++) {
            // quad_points is row-major (nb_quad_points, 3)
            Real qp[3] = { quad_points[q*3], quad_points[q*3+1], quad_points[q*3+2] };

            std::complex<Real> G_at_point;
            std::complex<Real> nablaG_at_point[3];

            wave_part_infinite_depth<Real>(
                collocation_point, qp, wavenumber,
                tabulation_nb_integration_points, tabulation_grid_shape,
                tabulated_r_range, nr, tabulated_z_range, nz,
                tabulated_integrals, gf_singularities,
                G_at_point, nablaG_at_point);

            int_G_wave += G_at_point * quad_weights[q];
            int_nablaG_wave[0] += nablaG_at_point[0] * quad_weights[q];
            int_nablaG_wave[1] += nablaG_at_point[1] * quad_weights[q];
            int_nablaG_wave[2] += nablaG_at_point[2] * quad_weights[q];
        }
    }

    if (!derivative_wrt_first_variable) {
        int_nablaG_wave[0] = -int_nablaG_wave[0];
        int_nablaG_wave[1] = -int_nablaG_wave[1];
    }
}

// =====================================================================
// Helper functions for finite depth symmetries
// =====================================================================

// Reflect a point through the sea bottom at the given depth:
// x_sym = (x, y, -z - 2h)
template <typename Real>
static void sea_bottom_symmetric_of_point(const Real* x, Real depth, Real* x_sym) {
    x_sym[0] = x[0];
    x_sym[1] = x[1];
    x_sym[2] = -x[2] - Real(2)*depth;
}

template <typename Real>
static void symmetric_of_vector(const std::complex<Real>* n, std::complex<Real>* n_sym) {
    n_sym[0] = n[0];
    n_sym[1] = n[1];
    n_sym[2] = -n[2];
}

// =====================================================================
// integral_of_wave_parts_finite_depth
// =====================================================================

template <typename Real>
void integral_of_wave_parts_finite_depth(
    const Real* collocation_point,
    const Real* face_center, Real face_area,
    const Real* quad_points, const Real* quad_weights, int nb_quad_points,
    Real wavenumber, Real depth,
    int tabulation_nb_integration_points,
    int tabulation_grid_shape,
    const Real* tabulated_r_range, int nr,
    const Real* tabulated_z_range, int nz,
    const Real* tabulated_integrals,
    int gf_singularities,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave)
{
    using C = Constants<Real>;

    int_G_wave = C::CZERO;
    int_nablaG_wave[0] = C::CZERO;
    int_nablaG_wave[1] = C::CZERO;
    int_nablaG_wave[2] = C::CZERO;

    // Compute symmetries
    Real x_sym[3];
    sea_bottom_symmetric_of_point<Real>(collocation_point, depth, x_sym);

    Real face_center_sym[3];
    sea_bottom_symmetric_of_point<Real>(face_center, depth, face_center_sym);

    // Symmetric quad points
    Real* quad_points_sym = new Real[nb_quad_points * 3];
    for (int q = 0; q < nb_quad_points; q++) {
        Real pt[3] = { quad_points[q*3], quad_points[q*3+1], quad_points[q*3+2] };
        Real pt_sym[3];
        sea_bottom_symmetric_of_point<Real>(pt, depth, pt_sym);
        quad_points_sym[q*3]   = pt_sym[0];
        quad_points_sym[q*3+1] = pt_sym[1];
        quad_points_sym[q*3+2] = pt_sym[2];
    }

    std::complex<Real> int_G_term;
    std::complex<Real> int_nablaG_term[3];

    // 1.a First infinite depth problem: x with face
    integral_of_wave_part_infinite_depth<Real>(
        collocation_point, face_center, face_area,
        quad_points, quad_weights, nb_quad_points,
        wavenumber,
        tabulation_nb_integration_points, tabulation_grid_shape,
        tabulated_r_range, nr, tabulated_z_range, nz,
        tabulated_integrals, gf_singularities,
        derivative_wrt_first_variable,
        int_G_term, int_nablaG_term);
    int_G_wave += int_G_term;
    for (int d = 0; d < 3; d++) int_nablaG_wave[d] += int_nablaG_term[d];

    // 1.b Reflect x: x_sym with face
    integral_of_wave_part_infinite_depth<Real>(
        x_sym, face_center, face_area,
        quad_points, quad_weights, nb_quad_points,
        wavenumber,
        tabulation_nb_integration_points, tabulation_grid_shape,
        tabulated_r_range, nr, tabulated_z_range, nz,
        tabulated_integrals, gf_singularities,
        derivative_wrt_first_variable,
        int_G_term, int_nablaG_term);
    int_G_wave += int_G_term;
    if (derivative_wrt_first_variable) {
        std::complex<Real> sym[3];
        symmetric_of_vector<Real>(int_nablaG_term, sym);
        for (int d = 0; d < 3; d++) int_nablaG_wave[d] += sym[d];
    } else {
        for (int d = 0; d < 3; d++) int_nablaG_wave[d] += int_nablaG_term[d];
    }

    // 1.c Reflect face: x with face_sym
    integral_of_wave_part_infinite_depth<Real>(
        collocation_point, face_center_sym, face_area,
        quad_points_sym, quad_weights, nb_quad_points,
        wavenumber,
        tabulation_nb_integration_points, tabulation_grid_shape,
        tabulated_r_range, nr, tabulated_z_range, nz,
        tabulated_integrals, gf_singularities,
        derivative_wrt_first_variable,
        int_G_term, int_nablaG_term);
    int_G_wave += int_G_term;
    if (derivative_wrt_first_variable) {
        for (int d = 0; d < 3; d++) int_nablaG_wave[d] += int_nablaG_term[d];
    } else {
        std::complex<Real> sym[3];
        symmetric_of_vector<Real>(int_nablaG_term, sym);
        for (int d = 0; d < 3; d++) int_nablaG_wave[d] += sym[d];
    }

    // 1.d Reflect both: x_sym with face_sym
    integral_of_wave_part_infinite_depth<Real>(
        x_sym, face_center_sym, face_area,
        quad_points_sym, quad_weights, nb_quad_points,
        wavenumber,
        tabulation_nb_integration_points, tabulation_grid_shape,
        tabulated_r_range, nr, tabulated_z_range, nz,
        tabulated_integrals, gf_singularities,
        derivative_wrt_first_variable,
        int_G_term, int_nablaG_term);
    int_G_wave += int_G_term;
    {
        std::complex<Real> sym[3];
        symmetric_of_vector<Real>(int_nablaG_term, sym);
        for (int d = 0; d < 3; d++) int_nablaG_wave[d] += sym[d];
    }

    delete[] quad_points_sym;

    // Apply coefficient
    Real AMH = wavenumber * depth;
    Real AKH = AMH * std::tanh(AMH);
    Real A = (AMH + AKH) * (AMH + AKH) / (Real(4) * AMH * (AMH*AMH - AKH*AKH + AKH));

    int_G_wave = A * int_G_wave;
    for (int d = 0; d < 3; d++) int_nablaG_wave[d] = A * int_nablaG_wave[d];
}

// =====================================================================
// integral_of_prony_decomp_finite_depth
// =====================================================================

template <typename Real>
void integral_of_prony_decomp_finite_depth(
    const Real* collocation_point,
    const Real* face_vertices, const Real* face_center,
    const Real* face_normal, Real face_area, Real face_radius,
    Real depth,
    const Real* prony_decomposition, int nexp,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave)
{
    using C = Constants<Real>;

    int_G_wave = C::CZERO;
    int_nablaG_wave[0] = C::CZERO;
    int_nablaG_wave[1] = C::CZERO;
    int_nablaG_wave[2] = C::CZERO;

    // prony_decomposition is column-major (2, nexp):
    // lambda_k = prony_decomposition[2*ke]     (row 0)
    // a_k      = prony_decomposition[1 + 2*ke] (row 1)
    for (int ke = 0; ke < nexp; ke++) {
        Real lambda_k = prony_decomposition[2*ke];
        Real a_k = prony_decomposition[1 + 2*ke];

        Real int_G_term;
        Real int_nablaG_term[3];
        Real reflection_coeffs[2];

        // 2.a
        reflection_coeffs[0] = C::ONE;
        reflection_coeffs[1] = depth * lambda_k - Real(2) * depth;
        integral_of_reflected_Rankine<Real>(
            collocation_point, face_vertices, face_center, face_normal,
            face_area, face_radius,
            derivative_wrt_first_variable, reflection_coeffs,
            int_G_term, int_nablaG_term);
        int_G_wave += a_k / Real(2) * int_G_term;
        for (int d = 0; d < 3; d++)
            int_nablaG_wave[d] += a_k / Real(2) * int_nablaG_term[d];

        // 2.b
        reflection_coeffs[0] = -C::ONE;
        reflection_coeffs[1] = -depth * lambda_k;
        integral_of_reflected_Rankine<Real>(
            collocation_point, face_vertices, face_center, face_normal,
            face_area, face_radius,
            derivative_wrt_first_variable, reflection_coeffs,
            int_G_term, int_nablaG_term);
        int_G_wave += a_k / Real(2) * int_G_term;
        for (int d = 0; d < 3; d++)
            int_nablaG_wave[d] += a_k / Real(2) * int_nablaG_term[d];

        // 2.c
        reflection_coeffs[0] = -C::ONE;
        reflection_coeffs[1] = depth * lambda_k - Real(4) * depth;
        integral_of_reflected_Rankine<Real>(
            collocation_point, face_vertices, face_center, face_normal,
            face_area, face_radius,
            derivative_wrt_first_variable, reflection_coeffs,
            int_G_term, int_nablaG_term);
        int_G_wave += a_k / Real(2) * int_G_term;
        for (int d = 0; d < 3; d++)
            int_nablaG_wave[d] += a_k / Real(2) * int_nablaG_term[d];

        // 2.d
        reflection_coeffs[0] = C::ONE;
        reflection_coeffs[1] = -depth * lambda_k + Real(2) * depth;
        integral_of_reflected_Rankine<Real>(
            collocation_point, face_vertices, face_center, face_normal,
            face_area, face_radius,
            derivative_wrt_first_variable, reflection_coeffs,
            int_G_term, int_nablaG_term);
        int_G_wave += a_k / Real(2) * int_G_term;
        for (int d = 0; d < 3; d++)
            int_nablaG_wave[d] += a_k / Real(2) * int_nablaG_term[d];
    }
}

// =====================================================================
// compute_dispersion_roots
// =====================================================================

template <typename Real>
void compute_dispersion_roots(
    int nk,
    Real omega2_over_g,
    Real depth,
    Real* roots)
{
    Real omega = std::sqrt(omega2_over_g * Real(9.81));
    dispersion<Real>(roots, nk, omega, depth);
}

// =====================================================================
// integral_of_wave_part_fingreen3D
// =====================================================================

template <typename Real>
void integral_of_wave_part_fingreen3D(
    const Real* collocation_point,
    const Real* quad_points, const Real* quad_weights, int nb_quad_points,
    Real wavenumber, Real depth,
    const Real* dispersion_roots, int n_roots,
    bool derivative_wrt_first_variable,
    std::complex<Real>& int_G_wave,
    std::complex<Real>* int_nablaG_wave)
{
    using C = Constants<Real>;
    const int nk = 200;

    Real omega2_over_g = wavenumber * std::tanh(wavenumber * depth);

    int_G_wave = C::CZERO;
    int_nablaG_wave[0] = C::CZERO;
    int_nablaG_wave[1] = C::CZERO;
    int_nablaG_wave[2] = C::CZERO;

    for (int q = 0; q < nb_quad_points; q++) {
        Real xi_q[3] = { quad_points[q*3], quad_points[q*3+1], quad_points[q*3+2] };

        Real dx1 = collocation_point[0] - xi_q[0];
        Real dx2 = collocation_point[1] - xi_q[1];
        Real r = std::sqrt(dx1*dx1 + dx2*dx2);

        std::complex<Real> reduced_G_nablaG[3];

        if (!derivative_wrt_first_variable) {
            // Direct method (as in HAMS): fingreen3d(r, x(3), xi_q(3), ...)
            fingreen3d_routine<Real>(r, collocation_point[2], xi_q[2],
                                     omega2_over_g, dispersion_roots, nk, depth,
                                     reduced_G_nablaG);
        } else {
            // Switched inputs
            fingreen3d_routine<Real>(r, xi_q[2], collocation_point[2],
                                     omega2_over_g, dispersion_roots, nk, depth,
                                     reduced_G_nablaG);
        }

        std::complex<Real> G_at_point = reduced_G_nablaG[0];
        std::complex<Real> nablaG_at_point[3];

        Real drdx1, drdx2;
        if (std::abs(r) > Real(16) * std::numeric_limits<Real>::epsilon()) {
            if (derivative_wrt_first_variable) {
                drdx1 = dx1 / r;
                drdx2 = dx2 / r;
            } else {
                drdx1 = -dx1 / r;
                drdx2 = -dx2 / r;
            }
        } else {
            drdx1 = C::ZERO;
            drdx2 = C::ZERO;
        }
        nablaG_at_point[0] = drdx1 * reduced_G_nablaG[1];
        nablaG_at_point[1] = drdx2 * reduced_G_nablaG[1];
        nablaG_at_point[2] = reduced_G_nablaG[2];

        int_G_wave += G_at_point * quad_weights[q];
        int_nablaG_wave[0] += nablaG_at_point[0] * quad_weights[q];
        int_nablaG_wave[1] += nablaG_at_point[1] * quad_weights[q];
        int_nablaG_wave[2] += nablaG_at_point[2] * quad_weights[q];
    }
}

// =====================================================================
// Explicit template instantiations
// =====================================================================

template void wave_part_infinite_depth<double>(const double*, const double*, double, int, int, const double*, int, const double*, int, const double*, int, std::complex<double>&, std::complex<double>*);
template void wave_part_infinite_depth<float>(const float*, const float*, float, int, int, const float*, int, const float*, int, const float*, int, std::complex<float>&, std::complex<float>*);

template void integral_of_wave_part_infinite_depth<double>(const double*, const double*, double, const double*, const double*, int, double, int, int, const double*, int, const double*, int, const double*, int, bool, std::complex<double>&, std::complex<double>*);
template void integral_of_wave_part_infinite_depth<float>(const float*, const float*, float, const float*, const float*, int, float, int, int, const float*, int, const float*, int, const float*, int, bool, std::complex<float>&, std::complex<float>*);

template void integral_of_wave_parts_finite_depth<double>(const double*, const double*, double, const double*, const double*, int, double, double, int, int, const double*, int, const double*, int, const double*, int, bool, std::complex<double>&, std::complex<double>*);
template void integral_of_wave_parts_finite_depth<float>(const float*, const float*, float, const float*, const float*, int, float, float, int, int, const float*, int, const float*, int, const float*, int, bool, std::complex<float>&, std::complex<float>*);

template void integral_of_prony_decomp_finite_depth<double>(const double*, const double*, const double*, const double*, double, double, double, const double*, int, bool, std::complex<double>&, std::complex<double>*);
template void integral_of_prony_decomp_finite_depth<float>(const float*, const float*, const float*, const float*, float, float, float, const float*, int, bool, std::complex<float>&, std::complex<float>*);

template void integral_of_wave_part_fingreen3D<double>(const double*, const double*, const double*, int, double, double, const double*, int, bool, std::complex<double>&, std::complex<double>*);
template void integral_of_wave_part_fingreen3D<float>(const float*, const float*, const float*, int, float, float, const float*, int, bool, std::complex<float>&, std::complex<float>*);

template void compute_dispersion_roots<double>(int, double, double, double*);
template void compute_dispersion_roots<float>(int, float, float, float*);

} // namespace capytaine
