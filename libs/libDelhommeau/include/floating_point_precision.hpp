// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
#pragma once

namespace capytaine {

// Using a type alias for floating point precision.
// float32 and float64 variants are handled via template instantiation
// in the pybind11 bindings, rather than separate compilation units.
using Float64 = double;
using Float32 = float;

} // namespace capytaine
