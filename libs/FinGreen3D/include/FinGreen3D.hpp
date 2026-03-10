// FinGreen3D — mirrors FinGreen3D.f90
// Eigenfunction expansion for finite-depth Green's function
#pragma once

#include <complex>

namespace capytaine {

// Compute the 3D finite-depth free-surface Green function
// RR = horizontal distance between field and source point
// ZF = z-coordinate of the field point (z <= 0)
// ZP = z-coordinate of the source point (z' <= 0)
// V  = omega^2/g (deep water wavenumber)
// WVN = array of dispersion relation roots, WVN[0] = positive real root
// NK = number of elements in WVN
// H  = water depth (h > 0)
// GRN = output array of 3 complex values: {G, dG/dR, dG/dz}
template <typename Real>
void fingreen3d_routine(
    Real RR, Real ZF, Real ZP,
    Real V,
    const Real* WVN, int NK,
    Real H,
    std::complex<Real>* GRN  // shape (3,)
);

// Compute dispersion relation roots
// WVN = output array of roots (size NK)
// NK = number of roots to compute
// W = wave frequency (omega)
// H = water depth
template <typename Real>
void dispersion(
    Real* WVN, int NK,
    Real W, Real H
);

} // namespace capytaine
