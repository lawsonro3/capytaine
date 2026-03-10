# Plan: Replace Capytaine Fortran Core with C++ (OpenMP)

**TL;DR**: This is a **significant but tractable** project — roughly **7–11 weeks** for an experienced developer. The Fortran core is ~6,400 lines across 10 modules implementing Green's function evaluation and BEM matrix assembly. The translation itself is relatively mechanical (modern Fortran maps well to C++), but the real challenges are numerical validation, replacing the f2py binding layer, and cross-platform build portability.

**Difficulty: 7/10**

---

## What Exists Today

| Layer | Tech | Key Files |
|-------|------|-----------|
| Fortran core | ~6,400 LOC, 10 modules, 66 functions/subroutines | `libs/libDelhommeau/src/` (11 files), `libs/FinGreen3D/`, `libs/LiangWuNoblesse/` |
| Python↔Fortran binding | f2py (via numpy), generates two compiled modules (`Delhommeau_float32`, `Delhommeau_float64`) | `meson.build` |
| Python wrapper | Imports compiled module, passes NumPy arrays, handles indexing conversion | `src/capytaine/green_functions/delhommeau.py`, `src/capytaine/green_functions/hams.py` |
| Build system | meson-python with Fortran+C project | `meson.build`, `pyproject.toml` |

The Fortran code already uses OpenMP in `matrices.f90` for the BEM matrix assembly loop. The remaining modules (Green's function evaluation, Bessel/Struve functions, Prony decomposition) are called within that parallel region but are themselves serial.

---

## Steps

### Phase 1 — Foundation & Infrastructure (Weeks 1–2)

1. **Choose Python-C++ binding**: pybind11 (recommended) or nanobind. Both have excellent NumPy array interop and are widely adopted. Replaces f2py.
2. **Rewrite `meson.build`** for C++ compilation: remove f2py `custom_target` blocks, add pybind11 extension module targets, configure OpenMP flags per platform.
3. **Create C++ project structure**: headers in `include/`, sources in `src/`, one `python_bindings.cpp` for the pybind11 module. Mirrors Fortran module dependency graph.
4. **Update `pixi.toml`** and `pyproject.toml`: replace `gfortran`/`fortran-compiler` with C++ compiler deps, remove numpy f2py build requirement.

### Phase 2 — Algorithm Translation (Weeks 2–5)

*Modules are mostly independent; some can be done in parallel.*

5. **Translate foundation**: `constants.f90` → `constants.hpp` with `constexpr` + `enum class`; precision typedef → C++ template or `using Real = double`
6. **Translate `Green_Rankine.f90`** (331 lines → ~400–500 C++): 6 subroutines for exact/asymptotic Rankine panel integrals. All pure functions, maps cleanly.
7. **Translate `Delhommeau_integrals.f90`** (389 lines → ~500–600 C++): Simpson-rule integration, Lagrange interpolation, tabulation construction. Numerically sensitive.
8. **Translate `Green_wave.f90`** (604 lines → ~700–900 C++): Orchestrates multiple Green's function methods, conditional compilation (`#ifdef`) → runtime dispatch or `if constexpr`.
9. **Translate `LiangWuNoblesseWaveTerm.f90`** (751 lines → ~900–1100 C++): 26 mathematical functions including **custom Bessel J0/J1/Y0/Y1 and Struve H0/H1**. C++17 provides `std::cyl_bessel_j` but Struve functions must be ported manually.
10. **Translate `FinGreen3D.f90`** (900+ lines → ~1000–1200 C++): Eigenfunction expansion, error function calculations. Most complex single file.
11. **Translate `old_Prony_decomposition.f90`** (638 lines → ~700–800 C++): Polynomial root finding + Householder QR. *Note*: Python fallback already exists — could optionally be dropped.
12. **Translate `matrices.f90`** (387 lines → ~500–600 C++): **Performance-critical** BEM assembly loop. Already uses `!$OMP PARALLEL DO` → translates to `#pragma omp parallel for`. *Depends on steps 6–10.*

### Phase 3 — Python Bindings (Weeks 5–6)

*Depends on Phase 2.*

13. **Create pybind11 bindings**: Expose `build_matrices()`, `add_diagonal_term()`, `add_rankine_term_only()`, `construct_tabulation()`, constants/enums. Must match current f2py interface (in-place array modification, Fortran-order buffers).
14. **Update Python wrappers**: Modify `delhommeau.py` import from `import_module("Delhommeau_float64")` to new pybind11 module. Fix array indexing (Fortran 1-based → C++ 0-based means the `faces + 1` conversion in Python can be removed).

### Phase 4 — Validation & Testing (Weeks 6–8)

15. **Module-level validation**: Compare C++ outputs vs Fortran for identical inputs (use existing benchmarks in `libs/libDelhommeau/benchmarks/`).
16. **Full test suite**: All 679 tests must pass. Critical tests: `test_green_functions_fortran_core.py`, `test_consistency_with_Nemoh_2.py`, `test_consistency_with_HAMS.py`, `test_consistency_with_analytical_solutions.py`.
17. **Performance benchmarking**: Compare Fortran vs C++ execution time with OpenMP scaling.

---

## Key Technical Risks

| Risk | Severity | Details |
|------|----------|---------|
| **Numerical precision drift** | HIGH | Fortran and C++ compilers optimize floating-point differently. Tests need tolerance-based comparison, not exact match. |
| **Special function portability** | MEDIUM | Bessel functions (`std::cyl_bessel_j`) are C++17 but not supported on all compilers (notably MSVC). Struve H0/H1 have no standard library — must be ported. |
| **f2py → pybind11 interface mismatch** | MEDIUM | f2py auto-handles Fortran-order arrays, in-place output, optional args. pybind11 needs explicit buffer protocol code. |
| **Cross-platform OpenMP** | MEDIUM | macOS clang requires `libomp` separately; MSVC has limited OpenMP support (only 2.0). |
| **Array indexing bugs** | MEDIUM | Shifting from 1-based (Fortran) to 0-based (C++) throughout the computational core while maintaining the Python interface. |

---

## Relevant Files

- `libs/libDelhommeau/src/matrices.f90` — Performance-critical BEM assembly, already has OpenMP
- `libs/libDelhommeau/src/Green_wave.f90` — Orchestrates Green's function methods (604 lines)
- `libs/libDelhommeau/src/LiangWuNoblesseWaveTerm.f90` — 26 special functions (751 lines)
- `libs/libDelhommeau/src/FinGreen3D.f90` — Finite depth Green's function (900+ lines)
- `src/capytaine/green_functions/delhommeau.py` — Python wrapper, calls `fortran_core.matrices.build_matrices()`
- `meson.build` — Build system to rewrite
- `pyproject.toml` — Build dependencies to update

---

## Effort Estimate

| Phase | Duration | Notes |
|-------|----------|-------|
| Foundation & infrastructure | 1–2 weeks | Build system, project structure |
| Algorithm translation | 3–4 weeks | ~6,400 Fortran → ~8,000–12,000 C++ |
| Python bindings | 1–2 weeks | pybind11 module + wrapper updates |
| Validation & testing | 2–3 weeks | 679 tests + benchmarks |
| **Total** | **7–11 weeks** | Single experienced developer |

---

## Alternatives Worth Considering

1. **Extend OpenMP in existing Fortran**: The code already uses OpenMP in `matrices.f90`. Adding it to other modules (Green's function evaluation within the parallel loop) is ~1 week of work and avoids the full rewrite.
2. **Hybrid C++/Fortran**: Wrap Fortran kernels in a C++ threading layer via `extern "C"` / ISO_C_BINDING. Gets C++ build tooling benefits without rewriting numerics.
3. **GPU acceleration**: The BEM matrix assembly is embarrassingly parallel — a CUDA/OpenCL implementation could yield 10–100x speedups for large meshes, far exceeding what OpenMP provides. Could be done as a follow-on to either Fortran or C++.
