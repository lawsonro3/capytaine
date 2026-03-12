// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
/// @file floating_point_precision.hpp
/// @brief Type aliases for the two supported floating-point precisions.
///
/// The library is compiled twice (via pybind11 macros in python_bindings.cpp)
/// to produce both float32 and float64 extension modules.  These aliases
/// are kept for clarity in non-templated contexts.
#pragma once

namespace capytaine {

/// Double-precision floating-point type alias.
using Float64 = double;
/// Single-precision floating-point type alias.
using Float32 = float;

} // namespace capytaine
