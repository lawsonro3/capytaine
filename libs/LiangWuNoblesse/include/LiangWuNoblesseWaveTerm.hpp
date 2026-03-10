// Liang-Wu-Noblesse wave term — mirrors LiangWuNoblesseWaveTerm.f90
// 26 mathematical functions including custom Bessel/Struve approximations
#pragma once

#include <complex>

namespace capytaine {

// Main entry point: compute the Havelock Green function
// hh = horizontal distance (dimensionless, scaled by wavenumber)
// vv = z + z' (dimensionless, scaled by wavenumber)
// GF = Green function value (complex, output)
// GFh = derivative of GF with respect to hh (complex, output)
template <typename Real>
void HavelockGF(
    Real hh,
    Real vv,
    std::complex<Real>& GF,
    std::complex<Real>& GFh
);

// Bessel function approximations (custom implementations for portability)
template <typename Real> Real BesselJ0(Real x);
template <typename Real> Real BesselJ1(Real x);
template <typename Real> Real BesselY0(Real x);
template <typename Real> Real BesselY1(Real x);

// Struve function approximations (no standard library equivalent)
template <typename Real> Real StruveH0(Real x);
template <typename Real> Real StruveH1(Real x);

} // namespace capytaine
