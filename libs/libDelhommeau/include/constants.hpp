// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
/// @file constants.hpp
/// @brief Compile-time constants and method enum values for the Delhommeau Green function library.
///
/// The Constants struct is templated on the floating-point type (float or double)
/// so that all constants have the correct precision without runtime conversion.
#pragma once

#include <cmath>
#include <complex>
#include <limits>

namespace capytaine {

/// Compile-time numerical constants and method-selection enum values.
///
/// @tparam Real  Floating-point type (float or double).
template <typename Real>
struct Constants {
    static constexpr Real ZERO = Real(0);
    static constexpr Real ONE  = Real(1);

    static constexpr Real PI = Real(3.141592653588979);
    /// @brief  -1/(4π), the coefficient that appears in the BEM integral formulation.
    static constexpr Real MINUS_ONE_OVER_FOURPI = -ONE / (Real(4) * PI);
    /// @brief  Euler–Mascheroni constant γ ≈ 0.5772.
    static constexpr Real EULER_GAMMA = Real(0.5772156649);

    /// @brief  ln(2), initialized at program startup (requires std::log).
    static const Real LOG_2;

    static constexpr std::complex<Real> CZERO = std::complex<Real>(ZERO, ZERO);
    static constexpr std::complex<Real> II    = std::complex<Real>(ZERO, ONE);

    /// Number of tabulated integral components (Z₁ Re/Im, Z₂ Re/Im, Z₃).
    static constexpr int NB_TABULATED_VALUES = 5;

    // ── Infinite-depth tabulation grid shape ─────────────────────────
    /// Use the Liang-Wu-Noblesse analytical wave term (no tabulation).
    static constexpr int LIANG_WU_NOBLESSE   = -1;
    /// Legacy Nemoh 2 tabulation grid.
    static constexpr int LEGACY_GRID         =  0;
    /// Improved Nemoh 3 tabulation grid with configurable density.
    static constexpr int SCALED_NEMOH3_GRID  =  1;

    // ── Finite-depth method ──────────────────────────────────────────
    /// Use the FinGreen3D library for finite depth.
    static constexpr int FINGREEN3D_METHOD      = -1;
    /// Legacy Delhommeau finite-depth method.
    static constexpr int LEGACY_FINITE_DEPTH    =  0;
    /// Improved finite-depth method with additional reflected Rankine terms.
    static constexpr int NEWER_FINITE_DEPTH     =  1;

    // ── Green function singularity extraction strategy ───────────────
    /// High-frequency form: singularity subtracted from Z₁.
    static constexpr int HIGH_FREQ                  = 0;
    /// Low-frequency form: singularity kept in Z₁.
    static constexpr int LOW_FREQ                   = 1;
    /// Low-frequency form with an additional Rankine correction in ∇G_z.
    static constexpr int LOW_FREQ_WITH_RANKINE_PART = 2;

    /// Test whether @p x is ±∞ or NaN (i.e., not finite).
    static bool is_infinity(Real x) {
        return !std::isfinite(x);
    }
};

// Out-of-line definition of LOG_2 (requires std::log at runtime)
template <typename Real>
const Real Constants<Real>::LOG_2 = std::log(Real(2));

} // namespace capytaine
