// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// old_Prony_decomposition — mirrors old_Prony_decomposition.f90
// Polynomial root finding + Householder QR for Prony decomposition
#pragma once

#include "constants.hpp"

namespace capytaine {

template <typename Real>
void lisc(
    Real omega2_h_over_g,
    Real kh,
    int& nexp,
    Real* pr_d,    // shape (2, max_nexp)
    int max_nexp
);

} // namespace capytaine
