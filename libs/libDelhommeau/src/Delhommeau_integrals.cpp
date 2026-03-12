// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// Delhommeau_integrals.cpp
// Numerical integration via Simpson's rule, asymptotic approximations,
// tabulation construction, and bi-quadratic Lagrange interpolation
// for the five Delhommeau integrals (Z₁ Re/Im, Z₂ Re/Im, Z₃).

#include "Delhommeau_integrals.hpp"
#include <cmath>
#include <complex>
#include <algorithm>
#include <limits>

namespace capytaine {

// Helper: compute exp(z)·E₁(z) via rational approximations.
// Four regions of the complex plane are handled separately
// (see Delhommeau's thesis, p.367-369).
// Computed in single precision following the original Nemoh code.
template <typename Real>
static std::complex<Real> exp_e1(std::complex<Real> zz) {
    using std::complex;
    using CF = std::complex<float>;

    CF z(static_cast<float>(zz.real()), static_cast<float>(zz.imag()));
    CF g;

    if (z.real() < -16.0f) {
        // case 1 p.368
        CF y = CF(1.0f) / z;
        g = y * (1.0f + y * (-1.0f + y * (2.0f + y * (-6.0f + y * (24.0f + y * (-120.0f))))));
    } else if (std::abs(z.imag()) > 10.0f) {
        // case 3 p.368
        g = CF(0.711093f, 0.0f) / (z + CF(0.415775f, 0.0f))
          + CF(0.278518f, 0.0f) / (z + CF(2.29428f, 0.0f))
          + CF(0.010389f, 0.0f) / (z + CF(6.2900f, 0.0f));
    } else if (z.real() > -0.5f) {
        // case 2 p.368
        g = -(std::log(z) * (0.1e+01f + z * (0.23721365e+00f + z * (0.206543e-01f + z * (0.763297e-03f +
          z * 0.97087007e-05f)))) + 0.5772156649e+00f * (0.99999207e+00f +
          z * (-0.149545886e+01f + z * (0.41806426e-01f + z * (-0.3000591e-01f +
          z * (0.19387339e-02f + z * (-0.51801555e-03f))))))) / (0.1e+01f +
          z * (-0.76273617e+00f + z * (0.28388363e+00f + z * (-0.66786033e-01f + z * (0.12982719e-01f
          + z * (-0.8700861e-03f + z * 0.2989204e-03f))))));
    } else {
        // case 4 p.369
        if (z.imag() < 0) {
            g = ((((((( CF(1.000000f, 1.3935496e-06f)*z + CF(15.82958f, -20.14222f))
              *z + CF(-70.52863f, -227.9511f))*z + CF(-985.4221f, -226.6272f))*z
              + CF(-1202.318f, 1580.907f))*z + CF(953.2441f, 1342.447f))*z
              + CF(417.3716f, -196.6665f))*z + CF(-9.881266f, -24.24952f)) /
              (((((((( CF(1.000000f, 0.0000000e+00f)*z + CF(16.83184f, -20.14481f))*z
              + CF(-55.66969f, -248.1167f))*z + CF(-1068.640f, -434.4707f))*z
              + CF(-2082.250f, 1522.471f))*z + CF(383.3455f, 2730.378f))*z
              + CF(1216.791f, 351.7189f))*z + CF(115.3926f, -161.2647f))*z
              + CF(-3.777369f, -4.510900f));
        } else {
            g = ((((((( CF(1.000000f, -1.3935496e-06f)*z + CF(15.82958f, 20.14222f))
              *z + CF(-70.52863f, 227.9511f))*z + CF(-985.4221f, 226.6272f))*z
              + CF(-1202.318f, -1580.907f))*z + CF(953.2441f, -1342.447f))*z
              + CF(417.3716f, 196.6665f))*z + CF(-9.881266f, 24.24952f)) /
              (((((((( CF(1.000000f, 0.0000000e+00f)*z + CF(16.83184f, 20.14481f))*z
              + CF(-55.66969f, 248.1167f))*z + CF(-1068.640f, 434.4707f))*z
              + CF(-2082.250f, -1522.471f))*z + CF(383.3455f, -2730.378f))*z
              + CF(1216.791f, -351.7189f))*z + CF(115.3926f, 161.2647f))*z
              + CF(-3.777369f, 4.510900f));
        }
    }
    return std::complex<Real>(static_cast<Real>(g.real()), static_cast<Real>(g.imag()));
}

// =====================================================================

template <typename Real>
void numerical_integration(
    Real r, Real z,
    int nb_integration_points,
    Real* integrals)
{
    const Real PI = Real(3.141592653588979);
    const std::complex<Real> II(Real(0), Real(1));

    for (int k = 0; k < Constants<Real>::NB_TABULATED_VALUES; k++)
        integrals[k] = Real(0);

    // Odd number of points for Simpson rule
    int n = (nb_integration_points % 2 == 0) ? nb_integration_points + 1 : nb_integration_points;

    for (int k = 0; k < n; k++) {
        Real theta = -PI / Real(2) + PI * Real(k) / Real(n - 1);

        // Simpson rule weight
        Real delta_theta;
        if (k == 0 || k == n - 1) {
            delta_theta = PI / (Real(3) * Real(n - 1));
        } else if (k % 2 == 1) {
            delta_theta = Real(4) * PI / (Real(3) * Real(n - 1));
        } else {
            delta_theta = Real(2) * PI / (Real(3) * Real(n - 1));
        }

        Real cos_theta = std::cos(theta);
        std::complex<Real> zeta(z, r * cos_theta);
        std::complex<Real> exp_zeta;
        if (zeta.real() <= Real(-30)) {
            exp_zeta = std::complex<Real>(Real(0), Real(0));
        } else {
            exp_zeta = std::exp(zeta);
        }

        std::complex<Real> jzeta = exp_e1(zeta) + II * PI * exp_zeta;

        integrals[0] += delta_theta * jzeta.real();
        integrals[1] += delta_theta * (jzeta - Real(1) / zeta).real();
        integrals[2] += delta_theta * exp_zeta.real();
        integrals[3] -= delta_theta * cos_theta * (jzeta - Real(1) / zeta).imag();
        integrals[4] -= delta_theta * cos_theta * exp_zeta.imag();
    }

    integrals[0] /= PI;
    integrals[1] /= PI;
    integrals[3] /= PI;
    for (int k = 0; k < Constants<Real>::NB_TABULATED_VALUES; k++)
        integrals[k] *= Real(2);
}

// =====================================================================

template <typename Real>
void asymptotic_approximations(
    Real r, Real z,
    Real* integrals)
{
    const Real PI = Real(3.141592653588979);

    Real r1 = std::hypot(r, z);
    Real expz_sqr = std::exp(z) * std::sqrt(Real(2) * PI / r);
    Real cos_kr = std::cos(r - PI / Real(4));
    Real sin_kr = std::sin(r - PI / Real(4));

    integrals[0] = -expz_sqr * sin_kr + z / (r1*r1*r1) - Real(1) / r1;
    integrals[1] = -expz_sqr * sin_kr + z / (r1*r1*r1);
    integrals[2] =  expz_sqr * cos_kr;
    integrals[3] = -expz_sqr * (cos_kr - sin_kr / (Real(2) * r)) + r / (r1*r1*r1);
    integrals[4] = -expz_sqr * (sin_kr + cos_kr / (Real(2) * r));

    for (int k = 0; k < Constants<Real>::NB_TABULATED_VALUES; k++)
        integrals[k] *= Real(2);
}

// =====================================================================

template <typename Real>
void construct_tabulation(
    const Real* r_range, int nr,
    const Real* z_range, int nz,
    int nb_integration_points,
    Real* tabulated_integrals)
{
    const int NB = Constants<Real>::NB_TABULATED_VALUES;

    for (int j = 0; j < nz; j++) {
        for (int i = 0; i < nr; i++) {
            Real integrals[5];
            numerical_integration(r_range[i], z_range[j], nb_integration_points, integrals);
            for (int k = 0; k < NB; k++) {
                // Column-major: (nr, nz, NB)
                tabulated_integrals[i + nr * (j + nz * k)] = integrals[k];
            }
        }
    }
}

// =====================================================================

template <typename Real>
void default_r_spacing(
    int nr, Real rmax,
    int grid_shape,
    Real* r_range)
{
    const int nr_ref = 676;
    const int index_of_1_ref = 81;

    r_range[0] = Real(0);

    if (grid_shape == Constants<Real>::LEGACY_GRID) {
        for (int i = 1; i < nr; i++) {
            Real val1 = std::pow(Real(10), Real(i) / Real(5) - Real(6));
            Real val2 = std::abs(Real(i) - Real(31)) / Real(3) + Real(4) / Real(3);
            r_range[i] = std::min(val1, val2);
        }
    } else {
        int index_of_1 = static_cast<int>(std::round(Real(nr) / Real(nr_ref) * Real(index_of_1_ref)));
        for (int i = 0; i < nr; i++) {
            if (i < index_of_1) {
                r_range[i] = std::pow(Real(10), Real(-10) * (Real(1) - Real(i) / Real(index_of_1 - 1)));
            } else {
                r_range[i] = (rmax - Real(1)) / Real(nr - index_of_1) * Real(i - index_of_1 + 1) + Real(1);
            }
        }
    }
}

// =====================================================================

template <typename Real>
void default_z_spacing(
    int nz, Real zmin,
    int grid_shape,
    Real* z_range)
{
    if (grid_shape == Constants<Real>::LEGACY_GRID) {
        for (int j = 0; j < nz; j++) {
            // Fortran uses 1-based j; here j+1
            Real val1 = std::pow(Real(10), Real(j + 1) / Real(5) - Real(6));
            Real val2 = std::pow(Real(10), Real(j + 1) / Real(8) - Real(4.5));
            z_range[j] = -std::min(val1, val2);
        }
        if (nz == 46) {
            z_range[45] = Real(-16);
        }
    } else {
        Real dz = (std::log10(std::abs(zmin)) + Real(10)) / Real(nz);
        for (int j = 0; j < nz; j++) {
            z_range[j] = -std::min(std::pow(Real(10), dz * Real(j + 1) - Real(10)), std::abs(zmin));
        }
    }
}

// =====================================================================

// Lagrange basis polynomial for 3-point interpolation.
// Returns the value of the basis function through point (u3, 1)
// that vanishes at u1 and u2, evaluated at xu.
template <typename Real>
static inline Real pl2(Real u1, Real u2, Real u3, Real xu) {
    return ((xu - u1) * (xu - u2)) / ((u3 - u1) * (u3 - u2));
}

// Helper: nearest r index for tabulation lookup
template <typename Real>
int nearest_r_index(Real r, const Real* r_range, int nr, int method) {
    const int nr_ref = 676;
    const int index_of_1_ref = 81;

    if (method == Constants<Real>::LEGACY_GRID) {
        if (r < Real(1e-6)) {
            return 0; // 0-based (Fortran returns 1)
        } else if (r < Real(1)) {
            return static_cast<int>(Real(5) * (std::log10(r) + Real(6)) + Real(1)) - 1;
        } else {
            return static_cast<int>(Real(3) * r + Real(28)) - 1;
        }
    } else {
        int index_of_1 = static_cast<int>(std::round(Real(nr * index_of_1_ref) / Real(nr_ref)));
        Real rmax = r_range[nr - 1];

        if (r < Real(1e-10)) {
            return 0;
        } else if (r < Real(1)) {
            return static_cast<int>(std::round((std::log10(r) / Real(10) + Real(1)) * Real(index_of_1 - 1))) ;
        } else {
            return static_cast<int>(std::round((r - Real(1)) * Real(nr - index_of_1) / (rmax - Real(1)) + Real(index_of_1))) - 1;
        }
    }
}

// Helper: nearest z index for tabulation lookup
template <typename Real>
int nearest_z_index(Real z, const Real* z_range, int nz, int method) {
    Real absz = std::abs(z);

    // Guard against log10(0) = -inf which would cause integer overflow
    if (absz < std::numeric_limits<Real>::min()) {
        return 0;
    }

    if (method == Constants<Real>::LEGACY_GRID) {
        if (absz > Real(1e-2)) {
            return static_cast<int>(Real(8) * (std::log10(absz) + Real(4.5))) - 1;
        } else {
            return static_cast<int>(Real(5) * (std::log10(absz) + Real(6))) - 1;
        }
    } else {
        Real dz = (std::log10(std::abs(z_range[nz - 1])) + Real(10)) / Real(nz);
        return static_cast<int>(std::round((std::log10(absz) + Real(10)) / dz)) - 1;
    }
}

template <typename Real>
void pick_in_default_tabulation(
    Real r, Real z,
    int grid_shape,
    const Real* r_range, int nr,
    const Real* z_range, int nz,
    const Real* tabulated_integrals,
    Real* integrals)
{
    const int NB = Constants<Real>::NB_TABULATED_VALUES;

    // Find nearest indices (0-based), clamp to [1, nr-2] and [1, nz-2] for 3-point stencil
    int i = nearest_r_index(r, r_range, nr, grid_shape);
    i = std::max(1, std::min(nr - 2, i));
    int j = nearest_z_index(z, z_range, nz, grid_shape);
    j = std::max(1, std::min(nz - 2, j));

    // Local 3x3 r and z ranges
    Real local_r[3] = {r_range[i-1], r_range[i], r_range[i+1]};
    Real local_z[3] = {z_range[j-1], z_range[j], z_range[j+1]};

    // Lagrange basis values
    Real xl[3], zl[3];
    xl[0] = pl2(local_r[1], local_r[2], local_r[0], r);
    xl[1] = pl2(local_r[2], local_r[0], local_r[1], r);
    xl[2] = pl2(local_r[0], local_r[1], local_r[2], r);
    zl[0] = pl2(local_z[1], local_z[2], local_z[0], z);
    zl[1] = pl2(local_z[2], local_z[0], local_z[1], z);
    zl[2] = pl2(local_z[0], local_z[1], local_z[2], z);

    for (int k = 0; k < NB; k++) {
        // Extract local_tab(3,3) for integral k, then compute xl^T * local_tab * zl
        // local_tab[ii][jj] = tabulated_integrals[(i-1+ii) + nr*((j-1+jj) + nz*k)]
        Real result = Real(0);
        for (int ii = 0; ii < 3; ii++) {
            Real row_dot = Real(0);
            for (int jj = 0; jj < 3; jj++) {
                row_dot += tabulated_integrals[(i-1+ii) + nr * ((j-1+jj) + nz * k)] * zl[jj];
            }
            result += xl[ii] * row_dot;
        }
        integrals[k] = result;
    }
}

// =====================================================================

// Explicit template instantiations
template void numerical_integration<double>(double, double, int, double*);
template void numerical_integration<float>(float, float, int, float*);

template void asymptotic_approximations<double>(double, double, double*);
template void asymptotic_approximations<float>(float, float, float*);

template void construct_tabulation<double>(const double*, int, const double*, int, int, double*);
template void construct_tabulation<float>(const float*, int, const float*, int, int, float*);

template void default_r_spacing<double>(int, double, int, double*);
template void default_r_spacing<float>(int, float, int, float*);

template void default_z_spacing<double>(int, double, int, double*);
template void default_z_spacing<float>(int, float, int, float*);

template void pick_in_default_tabulation<double>(double, double, int, const double*, int, const double*, int, const double*, double*);
template void pick_in_default_tabulation<float>(float, float, int, const float*, int, const float*, int, const float*, float*);

template int nearest_r_index<double>(double, const double*, int, int);
template int nearest_r_index<float>(float, const float*, int, int);

template int nearest_z_index<double>(double, const double*, int, int);
template int nearest_z_index<float>(float, const float*, int, int);

} // namespace capytaine
