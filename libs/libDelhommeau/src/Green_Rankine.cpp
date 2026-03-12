// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// Green_Rankine.cpp
// Exact and approximate panel integrals of the Rankine (1/r) kernel.
//
// The exact formula integrates 1/|x-ξ| over each edge of the
// quadrilateral panel using a solid-angle decomposition
// (contour integral method from Delhommeau's thesis, Chapter 2).
// For distant panels (distance > 7 × panel radius), the cheaper
// one-point approximation (area / distance) is used instead.

#include "Green_Rankine.hpp"
#include <cmath>

namespace capytaine {

// Helper: 3-vector norm
template <typename Real>
static inline Real norm3(const Real* v) {
    return std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
}

// Helper: dot product of 3-vectors
template <typename Real>
static inline Real dot3(const Real* a, const Real* b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

// Index of the next node going around a quad face (0-based)
static const int next_node[4] = {1, 2, 3, 0};

// =====================================================================

template <typename Real>
void integral_of_Rankine(
    const Real* M,
    const Real* face_vertices,      // (4,3) row-major
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    Real& int_G,
    Real* int_nablaG)
{
    Real diff[3];
    for (int d = 0; d < 3; d++) diff[d] = M[d] - face_center[d];
    Real r0 = norm3(diff);

    if (r0 > Real(7) * face_radius) {
        one_point_integral_of_Rankine(M, face_center, face_area,
            derivative_wrt_first_variable, int_G, int_nablaG);
    } else {
        exact_integral_of_Rankine(M, face_vertices, face_center, face_normal,
            face_area, face_radius, derivative_wrt_first_variable, int_G, int_nablaG);
    }
}

// =====================================================================

template <typename Real>
void exact_integral_of_Rankine(
    const Real* M,
    const Real* face_vertices,      // (4,3) row-major: vertex v coord d = face_vertices[v*3+d]
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    Real& int_G,
    Real* int_nablaG)
{
    const Real ZERO = Real(0);
    const Real ONE  = Real(1);

    // GZ = dot(M - face_center, face_normal)
    Real diff_c[3];
    for (int d = 0; d < 3; d++) diff_c[d] = M[d] - face_center[d];
    Real GZ = dot3(diff_c, face_normal);

    // Distance and normed direction from each vertex to M
    Real RR[4];
    Real DRX[4][3];  // DRX[L][d]
    for (int L = 0; L < 4; L++) {
        Real dv[3];
        for (int d = 0; d < 3; d++) dv[d] = M[d] - face_vertices[L*3 + d];
        RR[L] = norm3(dv);
        for (int d = 0; d < 3; d++) DRX[L][d] = dv[d] / RR[L];
    }

    int_G = ZERO;
    int_nablaG[0] = int_nablaG[1] = int_nablaG[2] = ZERO;

    for (int L = 0; L < 4; L++) {
        int Lnext = next_node[L];

        // Distance between two consecutive vertices
        Real edge[3];
        for (int d = 0; d < 3; d++) edge[d] = face_vertices[Lnext*3 + d] - face_vertices[L*3 + d];
        Real DK = norm3(edge);

        if (DK >= Real(1e-3) * face_radius) {
            // Normed edge vector PJ
            Real PJ[3];
            for (int d = 0; d < 3; d++) PJ[d] = edge[d] / DK;

            // GYX = face_normal × PJ (cross product), called (a,b,c) in [Del]
            Real GYX[3];
            GYX[0] = face_normal[1]*PJ[2] - face_normal[2]*PJ[1];
            GYX[1] = face_normal[2]*PJ[0] - face_normal[0]*PJ[2];
            GYX[2] = face_normal[0]*PJ[1] - face_normal[1]*PJ[0];

            // GY = dot(M - face_vertices[L], GYX)
            Real dv[3];
            for (int d = 0; d < 3; d++) dv[d] = M[d] - face_vertices[L*3 + d];
            Real GY = dot3(dv, GYX);

            Real ANT = Real(2) * GY * DK;
            Real DNT = (RR[Lnext] + RR[L]) * (RR[Lnext] + RR[L]) - DK*DK
                       + Real(2) * std::abs(GZ) * (RR[Lnext] + RR[L]);
            Real ANL = RR[Lnext] + RR[L] + DK;
            Real DNL = RR[Lnext] + RR[L] - DK;
            Real ALDEN = std::log(ANL / DNL);

            Real AT;
            if (std::abs(GZ) >= Real(1e-4) * face_radius) {
                AT = std::atan2(ANT, DNT);
            } else {
                AT = ZERO;
            }

            Real ANLX[3], ANTX[3], DNTX[3];
            Real sign_GZ = (GZ >= ZERO) ? ONE : -ONE;

            for (int d = 0; d < 3; d++) {
                ANLX[d] = DRX[Lnext][d] + DRX[L][d];
                ANTX[d] = Real(2) * DK * GYX[d];
                DNTX[d] = Real(2) * (RR[Lnext] + RR[L] + std::abs(GZ)) * ANLX[d]
                         + Real(2) * sign_GZ * (RR[Lnext] + RR[L]) * face_normal[d];
            }

            if (std::abs(GY) < Real(1e-5)) {
                // Edge case: singularity on boundary of face
                int_G = int_G - Real(2) * AT * std::abs(GZ);
            } else {
                int_G = int_G + GY * ALDEN - Real(2) * AT * std::abs(GZ);
            }

            Real denom_nl = (DNL - ANL) / (ANL * DNL);
            Real denom_t  = ANT*ANT + DNT*DNT;
            for (int d = 0; d < 3; d++) {
                int_nablaG[d] += ALDEN * GYX[d]
                    - Real(2) * sign_GZ * AT * face_normal[d]
                    + GY * denom_nl * ANLX[d]
                    - Real(2) * std::abs(GZ) * (ANTX[d]*DNT - DNTX[d]*ANT) / denom_t;
            }
        }
    }

    if (!derivative_wrt_first_variable) {
        for (int d = 0; d < 3; d++) int_nablaG[d] = -int_nablaG[d];
    }
}

// =====================================================================

template <typename Real>
void one_point_integral_of_Rankine(
    const Real* M,
    const Real* face_center,
    Real face_area,
    bool derivative_wrt_first_variable,
    Real& int_G,
    Real* int_nablaG)
{
    const Real ZERO = Real(0);

    Real vo[3];
    for (int d = 0; d < 3; d++) vo[d] = face_center[d] - M[d];
    Real ro = norm3(vo);

    if (ro > Real(1e-7)) {
        int_G = face_area / ro;
        Real coeff = int_G / (ro * ro);
        for (int d = 0; d < 3; d++) int_nablaG[d] = vo[d] * coeff;
    } else {
        int_G = ZERO;
        int_nablaG[0] = int_nablaG[1] = int_nablaG[2] = ZERO;
    }

    if (!derivative_wrt_first_variable) {
        for (int d = 0; d < 3; d++) int_nablaG[d] = -int_nablaG[d];
    }
}

// =====================================================================

template <typename Real>
void integral_of_reflected_Rankine(
    const Real* M,
    const Real* face_vertices,
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    const Real* reflection_coeffs,
    Real& int_G,
    Real* int_nablaG)
{
    Real dx = M[0] - face_center[0];
    Real dy = M[1] - face_center[1];
    Real dz = reflection_coeffs[0] * M[2] + reflection_coeffs[1] - face_center[2];
    Real r1 = std::sqrt(dx*dx + dy*dy + dz*dz);

    if (r1 > Real(7) * face_radius) {
        one_point_integral_of_reflected_Rankine(M, face_center, face_area,
            derivative_wrt_first_variable, reflection_coeffs, int_G, int_nablaG);
    } else {
        exact_integral_of_reflected_Rankine(M, face_vertices, face_center, face_normal,
            face_area, face_radius, derivative_wrt_first_variable, reflection_coeffs, int_G, int_nablaG);
    }
}

// =====================================================================

template <typename Real>
void exact_integral_of_reflected_Rankine(
    const Real* M,
    const Real* face_vertices,
    const Real* face_center,
    const Real* face_normal,
    Real face_area,
    Real face_radius,
    bool derivative_wrt_first_variable,
    const Real* reflection_coeffs,
    Real& int_G,
    Real* int_nablaG)
{
    Real reflected_M[3];
    reflected_M[0] = M[0];
    reflected_M[1] = M[1];
    reflected_M[2] = reflection_coeffs[0] * M[2] + reflection_coeffs[1];

    exact_integral_of_Rankine(reflected_M, face_vertices, face_center, face_normal,
        face_area, face_radius, true, int_G, int_nablaG);

    // Mirror the z-gradient
    int_nablaG[2] = reflection_coeffs[0] * int_nablaG[2];

    if (!derivative_wrt_first_variable) {
        int_nablaG[0] = -int_nablaG[0];
        int_nablaG[1] = -int_nablaG[1];
        if (reflection_coeffs[0] > Real(0)) {
            int_nablaG[2] = -int_nablaG[2];
        }
    }
}

// =====================================================================

template <typename Real>
void one_point_integral_of_reflected_Rankine(
    const Real* M,
    const Real* face_center,
    Real face_area,
    bool derivative_wrt_first_variable,
    const Real* reflection_coeffs,
    Real& int_G,
    Real* int_nablaG)
{
    Real reflected_M[3];
    reflected_M[0] = M[0];
    reflected_M[1] = M[1];
    reflected_M[2] = reflection_coeffs[0] * M[2] + reflection_coeffs[1];

    one_point_integral_of_Rankine(reflected_M, face_center, face_area, true, int_G, int_nablaG);

    int_nablaG[2] = reflection_coeffs[0] * int_nablaG[2];

    if (!derivative_wrt_first_variable) {
        int_nablaG[0] = -int_nablaG[0];
        int_nablaG[1] = -int_nablaG[1];
        if (reflection_coeffs[0] > Real(0)) {
            int_nablaG[2] = -int_nablaG[2];
        }
    }
}

// =====================================================================

// Explicit template instantiations
template void integral_of_Rankine<double>(const double*, const double*, const double*, const double*, double, double, bool, double&, double*);
template void integral_of_Rankine<float>(const float*, const float*, const float*, const float*, float, float, bool, float&, float*);

template void exact_integral_of_Rankine<double>(const double*, const double*, const double*, const double*, double, double, bool, double&, double*);
template void exact_integral_of_Rankine<float>(const float*, const float*, const float*, const float*, float, float, bool, float&, float*);

template void one_point_integral_of_Rankine<double>(const double*, const double*, double, bool, double&, double*);
template void one_point_integral_of_Rankine<float>(const float*, const float*, float, bool, float&, float*);

template void integral_of_reflected_Rankine<double>(const double*, const double*, const double*, const double*, double, double, bool, const double*, double&, double*);
template void integral_of_reflected_Rankine<float>(const float*, const float*, const float*, const float*, float, float, bool, const float*, float&, float*);

template void exact_integral_of_reflected_Rankine<double>(const double*, const double*, const double*, const double*, double, double, bool, const double*, double&, double*);
template void exact_integral_of_reflected_Rankine<float>(const float*, const float*, const float*, const float*, float, float, bool, const float*, float&, float*);

template void one_point_integral_of_reflected_Rankine<double>(const double*, const double*, double, bool, const double*, double&, double*);
template void one_point_integral_of_reflected_Rankine<float>(const float*, const float*, float, bool, const float*, float&, float*);

} // namespace capytaine
