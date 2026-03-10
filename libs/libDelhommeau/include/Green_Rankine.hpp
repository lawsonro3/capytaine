// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// Green_Rankine — mirrors Green_Rankine.f90
// Exact/asymptotic Rankine panel integrals
#pragma once

#include <array>
#include "constants.hpp"

namespace capytaine {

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

template <typename Real>
void one_point_integral_of_Rankine(
    const Real* collocation_point,
    const Real* face_center,
    Real face_area,
    bool derivative_wrt_first_variable,
    Real& int_G,
    Real* int_nablaG
);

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
