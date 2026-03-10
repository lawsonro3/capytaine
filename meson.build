project('capytaine',
  ['cpp'],
  meson_version : '>= 1.0.0',
  version : '3.0.dev',
  default_options : ['warning_level=2', 'cpp_std=c++17'])

py_mod = import('python')
py3 = py_mod.find_installation('python3')
py3_dep = py3.dependency()
message('Python executable: @0@'.format(py3.full_path()))

# ── pybind11 ────────────────────────────────────────────────────────
pybind11_dep = dependency('pybind11', required : true)

# ── Include directories ─────────────────────────────────────────────
inc_libDelhommeau = include_directories('libs/libDelhommeau/include')
inc_FinGreen3D    = include_directories('libs/FinGreen3D/include')
inc_LiangWuNoblesse = include_directories('libs/LiangWuNoblesse/include')

# ── C++ source files ────────────────────────────────────────────────
cpp_core_sources = [
  'libs/libDelhommeau/src/Green_Rankine.cpp',
  'libs/libDelhommeau/src/Delhommeau_integrals.cpp',
  'libs/libDelhommeau/src/old_Prony_decomposition.cpp',
  'libs/libDelhommeau/src/Green_wave.cpp',
  'libs/libDelhommeau/src/matrices.cpp',
  'libs/FinGreen3D/src/FinGreen3D.cpp',
  'libs/LiangWuNoblesse/src/LiangWuNoblesseWaveTerm.cpp',
]

binding_source = 'libs/libDelhommeau/src/python_bindings.cpp'

# ── Install Python package ──────────────────────────────────────────
install_subdir(
  'src/capytaine',
  exclude_files: ['__about__.py.in'],
  install_dir: py3.get_install_dir(pure: false),
  )

# Write version and build information to be accessible at runtime
cxx = meson.get_compiler('cpp')
configure_file(
  input: 'src/capytaine/__about__.py.in',
  output: '__about__.py',
  configuration: {
    'version': meson.project_version(),
    'build_time': run_command('date', '+%Y-%m-%dT%H:%M:%SZ').stdout().strip(),
    'compiler': cxx.get_id(),
    'compiler_version': cxx.version(),
  },
  install: true,
  install_dir: py3.get_install_dir(pure: false) / 'capytaine',
)

# ── OpenMP ───────────────────────────────────────────────────────────
if build_machine.system() == 'darwin'
  omp = []  # Waiting for https://github.com/mesonbuild/meson/issues/7435
else
  omp = dependency('openmp')
endif

deps = [py3_dep, pybind11_dep, omp]

# ── Extension module: Delhommeau_float32 ─────────────────────────────
py3.extension_module('Delhommeau_float32',
           cpp_core_sources + [binding_source],
           include_directories : [inc_libDelhommeau, inc_FinGreen3D, inc_LiangWuNoblesse],
           dependencies : deps,
           cpp_args : ['-DMODULE_NAME=Delhommeau_float32', '-DPRECISION_TYPE=float'],
           install : true,
           subdir : 'capytaine/green_functions/')

# ── Extension module: Delhommeau_float64 ─────────────────────────────
py3.extension_module('Delhommeau_float64',
           cpp_core_sources + [binding_source],
           include_directories : [inc_libDelhommeau, inc_FinGreen3D, inc_LiangWuNoblesse],
           dependencies : deps,
           cpp_args : ['-DMODULE_NAME=Delhommeau_float64', '-DPRECISION_TYPE=double'],
           install : true,
           subdir : 'capytaine/green_functions/')
