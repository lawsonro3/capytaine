// Copyright (C) 2017-2024 Matthieu Ancellin
// See LICENSE file at <https://github.com/capytaine/libDelhommeau>
//
// python_bindings.cpp — pybind11 module exposing the C++ computational core.
//
// This file is compiled twice (via meson.build preprocessor defines) to
// produce two extension modules:
//   Delhommeau_float64  (double precision, PRECISION_TYPE=double)
//   Delhommeau_float32  (single precision, PRECISION_TYPE=float)
//
// Each module exposes submodules:
//   constants               — numerical and method-selection enum values
//   delhommeau_integrals    — tabulation construction and lookup
//   old_prony_decomposition — legacy Prony decomposition (lisc)
//   matrices                — BEM matrix assembly (build_matrices, etc.)
//   green_wave              — wave part evaluation routines
//   liangwunoblessewaveterm — Liang-Wu-Noblesse Havelock GF

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/complex.h>
#include <complex>

#include "constants.hpp"
#include "Delhommeau_integrals.hpp"
#include "Green_Rankine.hpp"
#include "Green_wave.hpp"
#include "matrices.hpp"
#include "old_Prony_decomposition.hpp"
#include "LiangWuNoblesseWaveTerm.hpp"

namespace py = pybind11;

// Default to double if not specified
#ifndef PRECISION_TYPE
#define PRECISION_TYPE double
#endif

#ifndef MODULE_NAME
#define MODULE_NAME Delhommeau_float64
#endif

using Real = PRECISION_TYPE;

PYBIND11_MODULE(MODULE_NAME, m) {
    m.doc() = "Capytaine C++ computational core (pybind11)";

    // ─── constants submodule ───────────────────────────────────────────
    auto constants = m.def_submodule("constants", "Numerical and method constants");
    constants.attr("legacy_grid")         = capytaine::Constants<Real>::LEGACY_GRID;
    constants.attr("scaled_nemoh3_grid")  = capytaine::Constants<Real>::SCALED_NEMOH3_GRID;
    constants.attr("liang_wu_noblesse")   = capytaine::Constants<Real>::LIANG_WU_NOBLESSE;
    constants.attr("high_freq")           = capytaine::Constants<Real>::HIGH_FREQ;
    constants.attr("low_freq")            = capytaine::Constants<Real>::LOW_FREQ;
    constants.attr("low_freq_with_rankine_part") = capytaine::Constants<Real>::LOW_FREQ_WITH_RANKINE_PART;
    constants.attr("legacy_finite_depth") = capytaine::Constants<Real>::LEGACY_FINITE_DEPTH;
    constants.attr("newer_finite_depth")  = capytaine::Constants<Real>::NEWER_FINITE_DEPTH;
    constants.attr("fingreen3d_method")   = capytaine::Constants<Real>::FINGREEN3D_METHOD;

    // ─── delhommeau_integrals submodule ────────────────────────────────
    auto delhommeau_integrals = m.def_submodule("delhommeau_integrals",
        "Tabulation and integration routines");

    delhommeau_integrals.def("default_r_spacing",
        [](int nr, Real rmax, int grid_shape) {
            py::array_t<Real> r_range(nr);
            capytaine::default_r_spacing<Real>(nr, rmax, grid_shape, r_range.mutable_data());
            return r_range;
        },
        py::arg("nr"), py::arg("rmax"), py::arg("grid_shape"));

    delhommeau_integrals.def("default_z_spacing",
        [](int nz, Real zmin, int grid_shape) {
            py::array_t<Real> z_range(nz);
            capytaine::default_z_spacing<Real>(nz, zmin, grid_shape, z_range.mutable_data());
            return z_range;
        },
        py::arg("nz"), py::arg("zmin"), py::arg("grid_shape"));

    delhommeau_integrals.def("construct_tabulation",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> r_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> z_range,
           int nb_integration_points) {
            int nr = static_cast<int>(r_range.size());
            int nz = static_cast<int>(z_range.size());
            int nb_tab = capytaine::Constants<Real>::NB_TABULATED_VALUES;

            // Allocate Fortran-order (column-major) output to match legacy interface
            py::array_t<Real, py::array::f_style> tab({nr, nz, nb_tab});
            capytaine::construct_tabulation<Real>(
                r_range.data(), nr,
                z_range.data(), nz,
                nb_integration_points,
                tab.mutable_data()
            );
            return tab;
        },
        py::arg("r_range"), py::arg("z_range"), py::arg("nb_integration_points"));

    delhommeau_integrals.def("nearest_r_index",
        [](Real r, py::array_t<Real, py::array::f_style | py::array::forcecast> r_range, int grid_shape) {
            return capytaine::nearest_r_index<Real>(r, r_range.data(), static_cast<int>(r_range.size()), grid_shape);
        },
        py::arg("r"), py::arg("r_range"), py::arg("grid_shape"));

    delhommeau_integrals.def("nearest_z_index",
        [](Real z, py::array_t<Real, py::array::f_style | py::array::forcecast> z_range, int grid_shape) {
            return capytaine::nearest_z_index<Real>(z, z_range.data(), static_cast<int>(z_range.size()), grid_shape);
        },
        py::arg("z"), py::arg("z_range"), py::arg("grid_shape"));

    delhommeau_integrals.def("numerical_integration",
        [](Real r, Real z, int nb_integration_points) {
            const int NB = capytaine::Constants<Real>::NB_TABULATED_VALUES;
            py::array_t<Real> result(NB);
            capytaine::numerical_integration<Real>(r, z, nb_integration_points, result.mutable_data());
            return result;
        },
        py::arg("r"), py::arg("z"), py::arg("nb_integration_points"));

    // ─── old_prony_decomposition submodule ─────────────────────────────
    auto old_prony = m.def_submodule("old_prony_decomposition",
        "Prony decomposition (legacy Fortran-derived)");

    old_prony.def("lisc",
        [](Real omega2_h_over_g, Real kh) {
            const int MAX_NEXP = 31;
            std::vector<Real> pr_d(2 * MAX_NEXP, Real(0));
            int nexp = 0;
            capytaine::lisc<Real>(omega2_h_over_g, kh, nexp, pr_d.data(), MAX_NEXP);

            // Return (nexp, pr_d_array) matching the Fortran interface
            py::array_t<Real> pr_d_out({2, nexp});
            auto buf = pr_d_out.mutable_unchecked<2>();
            for (int j = 0; j < nexp; ++j) {
                buf(0, j) = pr_d[j];               // lamda
                buf(1, j) = pr_d[MAX_NEXP + j];    // amplitude
            }
            return py::make_tuple(nexp, pr_d_out);
        },
        py::arg("omega2_h_over_g"), py::arg("kh"));

    // ─── matrices submodule ────────────────────────────────────────────
    auto matrices = m.def_submodule("matrices",
        "BEM matrix assembly (OpenMP-parallelized)");

    matrices.def("build_matrices",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> collocation_points,
           py::array_t<Real, py::array::f_style | py::array::forcecast> dot_product_normals,
           py::array_t<Real, py::array::f_style | py::array::forcecast> vertices,
           py::array_t<int,  py::array::f_style | py::array::forcecast> faces,
           py::array_t<Real, py::array::f_style | py::array::forcecast> centers,
           py::array_t<Real, py::array::f_style | py::array::forcecast> normals,
           py::array_t<Real, py::array::f_style | py::array::forcecast> areas,
           py::array_t<Real, py::array::f_style | py::array::forcecast> radiuses,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_points,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_weights,
           Real wavenumber,
           Real depth,
           int tabulation_nb_integration_points,
           int tabulation_grid_shape,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_r_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_z_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_integrals,
           int finite_depth_method,
           py::array_t<Real, py::array::f_style | py::array::forcecast> prony_decomposition,
           py::array_t<Real, py::array::f_style | py::array::forcecast> dispersion_roots,
           int gf_singularities,
           bool adjoint_double_layer,
           py::array_t<std::complex<Real>, py::array::f_style | py::array::forcecast> S,
           py::array_t<std::complex<Real>, py::array::f_style | py::array::forcecast> K
        ) {
            int nb_collocation_points = static_cast<int>(collocation_points.shape(0));
            int nb_vertices = static_cast<int>(vertices.shape(0));
            int nb_faces = static_cast<int>(faces.shape(0));
            int nb_quad_points = static_cast<int>(quad_points.shape(1));
            int nr = static_cast<int>(tabulated_r_range.size());
            int nz = static_cast<int>(tabulated_z_range.size());
            int nexp = static_cast<int>(prony_decomposition.shape(1));
            int n_roots = static_cast<int>(dispersion_roots.size());
            int K_third_dim = (K.ndim() == 3) ? static_cast<int>(K.shape(2)) : 1;

            // NOTE: faces come from Python with 0-based indexing already
            // (the Python wrapper used to add +1 for Fortran; that's no longer needed)
            capytaine::build_matrices<Real>(
                nb_collocation_points,
                collocation_points.data(),
                dot_product_normals.data(),
                nb_vertices, nb_faces,
                vertices.data(),
                faces.data(),
                centers.data(),
                normals.data(),
                areas.data(),
                radiuses.data(),
                nb_quad_points,
                quad_points.data(),
                quad_weights.data(),
                wavenumber, depth,
                tabulation_nb_integration_points,
                tabulation_grid_shape,
                tabulated_r_range.data(), nr,
                tabulated_z_range.data(), nz,
                tabulated_integrals.data(),
                finite_depth_method,
                prony_decomposition.data(), nexp,
                dispersion_roots.data(), n_roots,
                gf_singularities,
                adjoint_double_layer,
                S.mutable_data(),
                K.mutable_data(),
                K_third_dim
            );
        },
        "Build the S and K influence matrices");

    matrices.def("add_diagonal_term",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> centers,
           py::array_t<Real, py::array::f_style | py::array::forcecast> dot_product_normals,
           Real free_surface,
           py::array_t<std::complex<Real>, py::array::f_style | py::array::forcecast> K
        ) {
            int centers_n = static_cast<int>(centers.shape(0));
            int n = static_cast<int>(K.shape(0));
            int m_ = static_cast<int>(K.shape(1));
            int k3 = (K.ndim() == 3) ? static_cast<int>(K.shape(2)) : 1;
            capytaine::add_diagonal_term<Real>(
                centers.data(),
                dot_product_normals.data(),
                free_surface,
                K.mutable_data(),
                centers_n, n, m_, k3
            );
        },
        "Add the diagonal +1/2 or +1 term to K");

    matrices.def("add_rankine_term_only",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> collocation_points,
           py::array_t<Real, py::array::f_style | py::array::forcecast> dot_product_normals,
           py::array_t<Real, py::array::f_style | py::array::forcecast> vertices,
           py::array_t<int,  py::array::f_style | py::array::forcecast> faces,
           py::array_t<Real, py::array::f_style | py::array::forcecast> centers,
           py::array_t<Real, py::array::f_style | py::array::forcecast> normals,
           py::array_t<Real, py::array::f_style | py::array::forcecast> areas,
           py::array_t<Real, py::array::f_style | py::array::forcecast> radiuses,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_points,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_weights,
           bool adjoint_double_layer,
           py::array_t<std::complex<Real>, py::array::f_style | py::array::forcecast> S,
           py::array_t<std::complex<Real>, py::array::f_style | py::array::forcecast> K
        ) {
            int nb_collocation_points = static_cast<int>(collocation_points.shape(0));
            int nb_vertices = static_cast<int>(vertices.shape(0));
            int nb_faces = static_cast<int>(faces.shape(0));
            int nb_quad_points = static_cast<int>(quad_points.shape(1));
            int K_third_dim = (K.ndim() == 3) ? static_cast<int>(K.shape(2)) : 1;

            capytaine::add_rankine_term_only<Real>(
                nb_collocation_points,
                collocation_points.data(),
                dot_product_normals.data(),
                nb_vertices, nb_faces,
                vertices.data(),
                faces.data(),
                centers.data(),
                normals.data(),
                areas.data(),
                radiuses.data(),
                nb_quad_points,
                quad_points.data(),
                quad_weights.data(),
                adjoint_double_layer,
                S.mutable_data(),
                K.mutable_data(),
                K_third_dim
            );
        },
        "Build S and K using only the Rankine kernel");

    // ─── green_wave submodule ──────────────────────────────────────────
    auto green_wave = m.def_submodule("green_wave",
        "Green function wave part evaluation routines");

    green_wave.def("wave_part_infinite_depth",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> x0i,
           py::array_t<Real, py::array::f_style | py::array::forcecast> x0j,
           Real wavenumber,
           int tabulation_nb_integration_points,
           int tabulation_grid_shape,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_r_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_z_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_integrals,
           int gf_singularities) {
            std::complex<Real> g;
            std::complex<Real> nablag[3];
            capytaine::wave_part_infinite_depth<Real>(
                x0i.data(), x0j.data(), wavenumber,
                tabulation_nb_integration_points, tabulation_grid_shape,
                tabulated_r_range.data(), static_cast<int>(tabulated_r_range.size()),
                tabulated_z_range.data(), static_cast<int>(tabulated_z_range.size()),
                tabulated_integrals.data(),
                gf_singularities,
                g, nablag
            );
            py::array_t<std::complex<Real>> nablag_out(3);
            auto buf = nablag_out.mutable_data();
            buf[0] = nablag[0]; buf[1] = nablag[1]; buf[2] = nablag[2];
            return py::make_tuple(g, nablag_out);
        },
        "Compute the wave part of the infinite depth Green function at a single point");

    green_wave.def("integral_of_wave_part_infinite_depth",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> collocation_point,
           py::array_t<Real, py::array::f_style | py::array::forcecast> face_center,
           Real face_area,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_points,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_weights,
           Real wavenumber,
           int tabulation_nb_integration_points,
           int tabulation_grid_shape,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_r_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_z_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_integrals,
           int gf_singularities,
           bool derivative_wrt_first_variable) {
            int nb_quad_points = static_cast<int>(quad_weights.size());
            std::complex<Real> int_G_wave(0);
            std::complex<Real> int_nablaG_wave[3] = {{0},{0},{0}};
            capytaine::integral_of_wave_part_infinite_depth<Real>(
                collocation_point.data(), face_center.data(), face_area,
                quad_points.data(), quad_weights.data(), nb_quad_points,
                wavenumber,
                tabulation_nb_integration_points, tabulation_grid_shape,
                tabulated_r_range.data(), static_cast<int>(tabulated_r_range.size()),
                tabulated_z_range.data(), static_cast<int>(tabulated_z_range.size()),
                tabulated_integrals.data(),
                gf_singularities,
                derivative_wrt_first_variable,
                int_G_wave, int_nablaG_wave
            );
            py::array_t<std::complex<Real>> nablag_out(3);
            auto buf = nablag_out.mutable_data();
            buf[0] = int_nablaG_wave[0]; buf[1] = int_nablaG_wave[1]; buf[2] = int_nablaG_wave[2];
            return py::make_tuple(int_G_wave, nablag_out);
        },
        "Integral of the wave part of the infinite depth Green function over a face");

    green_wave.def("integral_of_wave_parts_finite_depth",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> collocation_point,
           py::array_t<Real, py::array::f_style | py::array::forcecast> face_center,
           Real face_area,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_points,
           py::array_t<Real, py::array::f_style | py::array::forcecast> quad_weights,
           Real wavenumber,
           Real depth,
           int tabulation_nb_integration_points,
           int tabulation_grid_shape,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_r_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_z_range,
           py::array_t<Real, py::array::f_style | py::array::forcecast> tabulated_integrals,
           int gf_singularities,
           bool derivative_wrt_first_variable) {
            int nb_quad_points = static_cast<int>(quad_weights.size());
            std::complex<Real> int_G_wave(0);
            std::complex<Real> int_nablaG_wave[3] = {{0},{0},{0}};
            capytaine::integral_of_wave_parts_finite_depth<Real>(
                collocation_point.data(), face_center.data(), face_area,
                quad_points.data(), quad_weights.data(), nb_quad_points,
                wavenumber, depth,
                tabulation_nb_integration_points, tabulation_grid_shape,
                tabulated_r_range.data(), static_cast<int>(tabulated_r_range.size()),
                tabulated_z_range.data(), static_cast<int>(tabulated_z_range.size()),
                tabulated_integrals.data(),
                gf_singularities,
                derivative_wrt_first_variable,
                int_G_wave, int_nablaG_wave
            );
            py::array_t<std::complex<Real>> nablag_out(3);
            auto buf = nablag_out.mutable_data();
            buf[0] = int_nablaG_wave[0]; buf[1] = int_nablaG_wave[1]; buf[2] = int_nablaG_wave[2];
            return py::make_tuple(int_G_wave, nablag_out);
        },
        "Integral of the wave parts of the finite depth Green function over a face");

    green_wave.def("integral_of_prony_decomp_finite_depth",
        [](py::array_t<Real, py::array::f_style | py::array::forcecast> collocation_point,
           py::array_t<Real, py::array::f_style | py::array::forcecast> face_vertices,
           py::array_t<Real, py::array::f_style | py::array::forcecast> face_center,
           py::array_t<Real, py::array::f_style | py::array::forcecast> face_normal,
           Real face_area,
           Real face_radius,
           Real depth,
           py::array_t<Real, py::array::f_style | py::array::forcecast> prony_decomposition,
           bool derivative_wrt_first_variable) {
            int nexp = static_cast<int>(prony_decomposition.shape(1));
            std::complex<Real> int_G_wave(0);
            std::complex<Real> int_nablaG_wave[3] = {{0},{0},{0}};
            capytaine::integral_of_prony_decomp_finite_depth<Real>(
                collocation_point.data(),
                face_vertices.data(),
                face_center.data(),
                face_normal.data(),
                face_area, face_radius,
                depth,
                prony_decomposition.data(), nexp,
                derivative_wrt_first_variable,
                int_G_wave, int_nablaG_wave
            );
            py::array_t<std::complex<Real>> nablag_out(3);
            auto buf = nablag_out.mutable_data();
            buf[0] = int_nablaG_wave[0]; buf[1] = int_nablaG_wave[1]; buf[2] = int_nablaG_wave[2];
            return py::make_tuple(int_G_wave, nablag_out);
        },
        "Integral of the Prony decomposition part of the finite depth Green function");

    green_wave.def("compute_dispersion_roots",
        [](int nk, Real omega2_over_g, Real depth) {
            py::array_t<Real> roots(nk);
            capytaine::compute_dispersion_roots<Real>(nk, omega2_over_g, depth, roots.mutable_data());
            return roots;
        },
        py::arg("nk"), py::arg("omega2_over_g"), py::arg("depth"),
        "Compute dispersion relation roots using FinGreen3D");

    // ─── liangwunoblessewaveterm submodule ─────────────────────────────
    auto lwn = m.def_submodule("liangwunoblessewaveterm",
        "Liang-Wu-Noblesse wave term routines");

    lwn.def("havelockgf",
        [](Real hh, Real vv) {
            std::complex<Real> GF, GFh;
            capytaine::HavelockGF<Real>(hh, vv, GF, GFh);
            return py::make_tuple(GF, GFh);
        },
        py::arg("hh"), py::arg("vv"),
        "Compute the Havelock Green function");
}
