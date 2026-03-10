#!/usr/bin/env python3
"""Generate reference datasets from the Fortran build of capytaine.

Run this script on the `master` branch with the Fortran build installed:
    pixi run -- python pytest/generate_fortran_reference.py

It produces .npz files in pytest/fortran_reference_data/ containing S and K
matrices, added mass, and damping for several representative BEM problems.
These files are then used by test_cpp_vs_fortran.py to verify that the C++
replacement produces numerically equivalent results.
"""

import os
import numpy as np
import capytaine as cpt

OUT_DIR = os.path.join(os.path.dirname(__file__), "fortran_reference_data")
os.makedirs(OUT_DIR, exist_ok=True)


def save(name, **arrays):
    path = os.path.join(OUT_DIR, f"{name}.npz")
    np.savez_compressed(path, **arrays)
    print(f"  saved {path}  ({', '.join(arrays.keys())})")


def generate_tabulation_reference():
    """Save tabulation grid so we can verify construct_tabulation()."""
    gf = cpt.Delhommeau(tabulation_cache_dir=None,
                        tabulation_nr=20, tabulation_rmax=10.0,
                        tabulation_nz=15, tabulation_zmin=-10.0,
                        tabulation_nb_integration_points=101)
    save("tabulation",
         r_range=gf.tabulated_r_range,
         z_range=gf.tabulated_z_range,
         integrals=gf.tabulated_integrals)


def generate_sphere_infinite_depth():
    """Radiation problem: sphere in infinite depth at several wavenumbers."""
    mesh = cpt.mesh_sphere(radius=1.0, center=(0, 0, -2), name="sphere")
    body = cpt.FloatingBody(mesh=mesh)
    body.add_translation_dof(name="Heave")

    gf = cpt.Delhommeau()
    solver = cpt.BEMSolver(green_function=gf)

    for wn in [0.5, 1.0, 2.0, 5.0]:
        pb = cpt.RadiationProblem(body=body, radiating_dof="Heave",
                                  wavenumber=wn, water_depth=np.inf)
        result = solver.solve(pb)
        save(f"sphere_inf_depth_wn{wn}",
             added_mass=np.array([result.added_masses["Heave"]]),
             damping=np.array([result.radiation_dampings["Heave"]]),
             S=result.sources if hasattr(result, 'sources') else np.array([]),
             wavenumber=np.array([wn]))


def generate_sphere_finite_depth():
    """Same sphere but in finite depth."""
    mesh = cpt.mesh_sphere(radius=1.0, center=(0, 0, -2), name="sphere")
    body = cpt.FloatingBody(mesh=mesh)
    body.add_translation_dof(name="Heave")

    gf = cpt.Delhommeau()
    solver = cpt.BEMSolver(green_function=gf)

    for depth in [5.0, 10.0]:
        pb = cpt.RadiationProblem(body=body, radiating_dof="Heave",
                                  wavenumber=1.0, water_depth=depth)
        result = solver.solve(pb)
        save(f"sphere_finite_depth_h{depth}",
             added_mass=np.array([result.added_masses["Heave"]]),
             damping=np.array([result.radiation_dampings["Heave"]]),
             water_depth=np.array([depth]))


def generate_diffraction():
    """Diffraction (Froude-Krylov + scattering) for validation."""
    mesh = cpt.mesh_sphere(radius=1.0, center=(0, 0, -2), name="sphere")
    body = cpt.FloatingBody(mesh=mesh)
    body.add_translation_dof(name="Heave")

    gf = cpt.Delhommeau()
    solver = cpt.BEMSolver(green_function=gf)

    pb = cpt.DiffractionProblem(body=body, wavenumber=1.0,
                                wave_direction=0.0, water_depth=np.inf)
    result = solver.solve(pb)
    save("sphere_diffraction_wn1",
         forces_real=np.array([result.forces["Heave"].real]),
         forces_imag=np.array([result.forces["Heave"].imag]),
         wavenumber=np.array([1.0]))


def generate_rankine_only():
    """Rankine-only matrices (no wave term) for isolated testing."""
    mesh = cpt.mesh_sphere(radius=1.0, center=(0, 0, -2), name="sphere")
    body = cpt.FloatingBody(mesh=mesh)

    gf = cpt.Delhommeau()
    S, K = gf.evaluate_rankine_only(body.mesh, body.mesh)
    save("rankine_only",
         S=S, K=K,
         nb_faces=np.array([body.mesh.nb_faces]))


def generate_zero_and_inf_freq():
    """Edge cases: zero and infinite wavenumber."""
    mesh = cpt.mesh_sphere(radius=1.0, center=(0, 0, -2), name="sphere")
    body = cpt.FloatingBody(mesh=mesh)
    body.add_translation_dof(name="Heave")

    gf = cpt.Delhommeau()
    solver = cpt.BEMSolver(green_function=gf)

    for wn, label in [(0.0, "zero_freq"), (np.inf, "inf_freq")]:
        pb = cpt.RadiationProblem(body=body, radiating_dof="Heave",
                                  wavenumber=wn, water_depth=np.inf)
        result = solver.solve(pb)
        save(f"sphere_{label}",
             added_mass=np.array([result.added_masses["Heave"]]),
             damping=np.array([result.radiation_dampings["Heave"]]))


def generate_float32_reference():
    """Single-precision computation for float32 module validation."""
    mesh = cpt.mesh_sphere(radius=1.0, center=(0, 0, -2), name="sphere")
    body = cpt.FloatingBody(mesh=mesh)
    body.add_translation_dof(name="Heave")

    gf = cpt.Delhommeau(floating_point_precision="float32")
    solver = cpt.BEMSolver(green_function=gf)

    pb = cpt.RadiationProblem(body=body, radiating_dof="Heave",
                              wavenumber=1.0, water_depth=np.inf)
    result = solver.solve(pb)
    save("sphere_float32_wn1",
         added_mass=np.array([result.added_masses["Heave"]]),
         damping=np.array([result.radiation_dampings["Heave"]]))


if __name__ == "__main__":
    print("Generating Fortran reference data...")
    print()

    print("[1/7] Tabulation reference")
    generate_tabulation_reference()
    print()

    print("[2/7] Sphere, infinite depth, multiple wavenumbers")
    generate_sphere_infinite_depth()
    print()

    print("[3/7] Sphere, finite depth")
    generate_sphere_finite_depth()
    print()

    print("[4/7] Diffraction problem")
    generate_diffraction()
    print()

    print("[5/7] Rankine-only matrices")
    generate_rankine_only()
    print()

    print("[6/7] Zero and infinite frequency")
    generate_zero_and_inf_freq()
    print()

    print("[7/7] Float32 precision")
    generate_float32_reference()
    print()

    # List all generated files
    files = sorted(os.listdir(OUT_DIR))
    print(f"Done. {len(files)} reference files in {OUT_DIR}/:")
    for f in files:
        size = os.path.getsize(os.path.join(OUT_DIR, f))
        print(f"  {f}  ({size:,} bytes)")
