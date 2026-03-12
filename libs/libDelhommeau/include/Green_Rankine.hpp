// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
/// @file Green_Rankine.hpp
/// @brief Exact and approximate panel integrals of the Rankine (1/r) kernel
///        and its image (reflected) counterpart.
///
/// The Rankine kernel G(x,ξ) = 1/|x−ξ| is the fundamental solution of the
/// Laplace equation.  For panels far from the collocation point the
/// one-point approximation (area/distance) is used; otherwise an exact
/// analytical formula based on a contour integral around the quadrilateral
/// panel is evaluated (see Delhommeau's thesis, Chapter 2).
#pragma once

#include <array>
#include "constants.hpp"

namespace capytaine {

/// Compute ∫∫ G dS and ∫∫ ∇G dS over a quadrilateral panel, automatically
/// choosing the exact or one-point formula based on distance.
///
/// @param[in]  collocation_point  Evaluation point (3,).
/// @param[in]  face_vertices      Panel vertex coordinates (4×3, row-major).
/// @param[in]  face_center        Panel centroid (3,).
/// @param[in]  face_normal        Outward unit normal (3,).
/// @param[in]  face_area          Panel area.
/// @param[in]  face_radius        Characteristic panel radius.
/// @param[in]  derivative_wrt_first_variable
///             If true, gradient is w.r.t. the collocation point;
///             if false, w.r.t. the integration variable.
/// @param[out] int_G              Scalar integral of G.
/// @param[out] int_nablaG         Gradient integral (3,).
template <typename Real>
void integral_of_Rankine(
    const Real* collocation_point,       // shape (3,)
    const Real* face_vertices,           // shape (4, 3), row-major
    const Real* face_center,             // shape (3,)
    const Real* face_normal,             // shape (3,)
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    Real& int_G,
    Real* int_nablaG                     // shape (3,)
);

/// Exact analytical integral of the Rankine kernel over a quadrilateral panel.
///
/// Uses the contour-integral method of Delhommeau (solid-angle integration
/// around each edge of the quad).
///
/// @param[in]  collocation_point  Evaluation point (3,).
/// @param[in]  face_vertices      Panel vertices (4×3, row-major).
/// @param[in]  face_center, face_normal, face_area, face_radius  Panel geometry.
/// @param[in]  derivative_wrt_first_variable  Gradient direction flag.
/// @param[out] int_G, int_nablaG  Integral results.
template <typename Real>
void exact_integral_of_Rankine(
    const Real* collocation_point,
    const Real* face_vertices,           // shape (4, 3)
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    Real& int_G,
    Real* int_nablaG
);

/// One-point (far-field) approximation of the Rankine panel integral.
///
/// Valid when the distance from the collocation point to the panel centroid
/// is much larger than the panel radius (heuristic: > 7 × face_radius).
///
/// @param[in]  collocation_point  Evaluation point (3,).
/// @param[in]  face_center        Panel centroid (3,).
/// @param[in]  face_area          Panel area.
/// @param[in]  derivative_wrt_first_variable  Gradient direction flag.
/// @param[out] int_G, int_nablaG  Integral results.
template <typename Real>
void one_point_integral_of_Rankine(
    const Real* collocation_point,
    const Real* face_center,
    Real face_area,
    bool derivative_wrt_first_variable,
    Real& int_G,
    Real* int_nablaG
);

/// Integral of the reflected Rankine kernel over a quadrilateral panel.
///
/// The reflected point is computed as:
///   x_reflected = (x, y, sign·z + offset)
/// where reflection_coeffs = {sign, offset}.  This handles reflections
/// through the free surface (sign = −1, offset = 0) and through the
/// sea bottom at depth h (sign = −1, offset = −2h), etc.
///
/// @param[in]  collocation_point  Evaluation point (3,).
/// @param[in]  face_vertices      Panel vertices (4×3, row-major).
/// @param[in]  face_center, face_normal, face_area, face_radius  Panel geometry.
/// @param[in]  derivative_wrt_first_variable  Gradient direction flag.
/// @param[in]  reflection_coeffs  {sign, offset} for z-coordinate reflection (2,).
/// @param[out] int_G, int_nablaG  Integral results.
template <typename Real>
void integral_of_reflected_Rankine(
    const Real* collocation_point,
    const Real* face_vertices,           // shape (4, 3)
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    const Real* reflection_coeffs,       // shape (2,) [sign, offset]
    Real& int_G,
    Real* int_nablaG
);

/// Exact integral of the reflected Rankine kernel.
///
/// Reflects the collocation point through the z-plane defined by
/// reflection_coeffs, then delegates to exact_integral_of_Rankine().
template <typename Real>
void exact_integral_of_reflected_Rankine(
    const Real* collocation_point,
    const Real* face_vertices,           // shape (4, 3)
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    const Real* reflection_coeffs,
    Real& int_G,
    Real* int_nablaG
);

/// One-point approximation of the reflected Rankine integral.
template <typename Real>
void one_point_integral_of_reflected_Rankine(
    const Real* collocation_point,
    const Real* face_center,
    Real face_area,
    bool derivative_wrt_first_variable,
    const Real* reflection_coeffs,
    Real& int_G,
    Real* int_nablaG
);

} // namespace capytaine
