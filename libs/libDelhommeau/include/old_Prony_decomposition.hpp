// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
/// @file old_Prony_decomposition.hpp
/// @brief Legacy Prony decomposition for the finite-depth Green function.
///
/// Approximates the finite-depth correction function F₂(K) (Delhommeau's
/// thesis, eq. 3.47) as a sum of exponentials:  Σ aₖ exp(λₖ x).
///
/// The algorithm proceeds in three stages:
///   1. Tabulate F₂ on a uniform grid.
///   2. Fit a polynomial whose roots give the exponential rates λₖ
///      (Prony's method: over-determined system → Householder QR → root finding).
///   3. Compute the amplitudes aₖ by least squares (MCAS).
///
/// The number of exponentials is adaptively increased (from 4 up to 31)
/// until the approximation error drops below a tolerance of 1e-2.
///
/// @note Internal computations are performed in single precision (float)
///       to match the original Nemoh Fortran code.  The output is cast to
///       the template precision (float or double).
#pragma once

#include "constants.hpp"

namespace capytaine {

/// Compute Prony decomposition of the finite-depth Green function
/// correction for a given dimensionless wavenumber kh.
///
/// @param[in]   omega2_h_over_g   Dimensionless parameter ω²h/g = kh·tanh(kh).
/// @param[in]   kh                Dimensionless wavenumber k·h.
/// @param[out]  nexp              Number of exponential terms found.
/// @param[out]  pr_d              Output array of shape (2, max_nexp):
///                                 - pr_d[0..nexp-1]          = rates λₖ
///                                 - pr_d[max_nexp..max_nexp+nexp-1] = amplitudes aₖ
/// @param[in]   max_nexp          Maximum number of exponentials (array size).
template <typename Real>
void lisc(
    Real omega2_h_over_g,
    Real kh,
    int& nexp,
    Real* pr_d,    // shape (2, max_nexp)
    int max_nexp
);

} // namespace capytaine
