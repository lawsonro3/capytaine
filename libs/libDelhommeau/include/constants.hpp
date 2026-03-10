// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// Constants module — mirrors constants.f90
#pragma once

#include <cmath>
#include <complex>
#include <limits>

namespace capytaine {

template <typename Real>
struct Constants {
    static constexpr Real ZERO = Real(0);
    static constexpr Real ONE  = Real(1);

    static constexpr Real PI = Real(3.141592653588979);
    static constexpr Real MINUS_ONE_OVER_FOURPI = -ONE / (Real(4) * PI);
    static constexpr Real EULER_GAMMA = Real(0.5772156649);

    static const Real LOG_2;  // initialized in constants.cpp

    static constexpr std::complex<Real> CZERO = std::complex<Real>(ZERO, ZERO);
    static constexpr std::complex<Real> II    = std::complex<Real>(ZERO, ONE);

    static constexpr int NB_TABULATED_VALUES = 5;

    // Values for "tabulation_grid_shape" / infinite_depth_method
    static constexpr int LIANG_WU_NOBLESSE   = -1;
    static constexpr int LEGACY_GRID         =  0;  // Nemoh 2
    static constexpr int SCALED_NEMOH3_GRID  =  1;

    // Values for "finite_depth_method"
    static constexpr int FINGREEN3D_METHOD      = -1;
    static constexpr int LEGACY_FINITE_DEPTH    =  0;
    static constexpr int NEWER_FINITE_DEPTH     =  1;

    // Values for "gf_singularities"
    static constexpr int HIGH_FREQ                  = 0;
    static constexpr int LOW_FREQ                   = 1;
    static constexpr int LOW_FREQ_WITH_RANKINE_PART = 2;

    static bool is_infinity(Real x) {
        return !std::isfinite(x);
    }
};

// Out-of-line definition of LOG_2 (requires std::log at runtime)
template <typename Real>
const Real Constants<Real>::LOG_2 = std::log(Real(2));

} // namespace capytaine
