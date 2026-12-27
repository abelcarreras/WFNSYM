project(
  'wfnsympy',
  'c', 'fortran',
  version: run_command('tools/version.py', check: true).stdout().strip(),
  license: 'MIT',
  meson_version: '>=1.1.0',
)

py = import('python').find_installation(pure: false)
fc = meson.get_compiler('fortran')

# BLAS and LAPACK
lapack = get_option('lapack')
if lapack != 'auto'
  lapack_dep = dependency(lapack)
elif host_machine.system() == 'darwin'
  lapack_dep = dependency('appleframeworks', modules: 'Accelerate')
else
  lapack_dep = dependency('openblas', required: false)
  if not lapack_dep.found()
    lapack_dep = fc.find_library('openblas', required: false)
  endif
  if not lapack_dep.found()
    lapack_dep = [fc.find_library('lapack'), fc.find_library('blas')]
  endif
endif

inc_fortran = include_directories('include')

subdir('src')
subdir('python')
