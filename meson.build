project('atlantida', 'c', 'cpp', 'fortran',
  version : '2.0.0',
  license : 'MPL-2.0',
  meson_version : '>=1.1.0',
  default_options : ['warning_level=1', 'cpp_std=c++17', 'buildtype=release'],
)

# The results are reproduced bit for bit only without contraction of
# floating point operations into FMA instructions (and without -ffast-math).
fp_args = ['-ffp-contract=off']
add_project_arguments(fp_args, language : ['c', 'cpp', 'fortran'])

py = import('python').find_installation(pure : false)
py_dep = py.dependency()
threads_dep = dependency('threads')

# ----------------------------------------------------------------- atlantida
atlantida_lib_src = files(
  'src/atlantida/atlantida.cpp',
  'src/atlantida/config.cpp',
  'src/atlantida/delta.cpp',
  'src/atlantida/synthesis.cpp',
  'src/atlantida/tables.cpp',
  'src/atlantida/textio.cpp',
)

pybind11_inc = run_command(py,
  ['-c', 'import pybind11; print(pybind11.get_include())'], check : true
).stdout().strip()

py.extension_module('atlantida',
  atlantida_lib_src + files('src/atlantida/python.cpp'),
  include_directories : include_directories(pybind11_inc, 'src/atlantida'),
  dependencies : [py_dep, threads_dep],
  install : true,
)

# ------------------------------------------------------------------- mprolet
incdir_numpy = run_command(py,
  ['-c', 'import numpy; print(numpy.get_include())'], check : true
).stdout().strip()
incdir_f2py = run_command(py,
  ['-c', 'import numpy.f2py; print(numpy.f2py.get_include())'], check : true
).stdout().strip()

# f2py wraps only the modules "inout" and "routines" (src/prolet/prolet.f90);
# the other Fortran modules are internal.
mprolet_wrappers = custom_target('mprolet-f2py',
  input : ['src/prolet/prolet.f90'],
  output : ['mproletmodule.c', 'mprolet-f2pywrappers2.f90'],
  command : [py, '-m', 'numpy.f2py', '@INPUT@', '-m', 'mprolet', '--lower',
             '--build-dir', '@OUTDIR@'],
)

prolet_src = files(
  'src/prolet/errors.f90',
  'src/prolet/text.f90',
  'src/prolet/time.f90',
  'src/prolet/eterna.f90',
  'src/prolet/wave_groups.f90',
  'src/prolet/prolet.f90',
)

py.extension_module('mprolet',
  prolet_src + [mprolet_wrappers, incdir_f2py / 'fortranobject.c'],
  include_directories : include_directories(incdir_numpy, incdir_f2py),
  dependencies : py_dep,
  install : true,
)

# --------------------------------------------------------------- pyprolet
py.install_sources(
  'pyprolet/__init__.py',
  'pyprolet/__main__.py',
  'pyprolet/api.py',
  'pyprolet/cli.py',
  'pyprolet/config.py',
  'pyprolet/core.py',
  subdir : 'pyprolet',
)
install_subdir('pyprolet/data', install_dir : py.get_install_dir() / 'pyprolet')
