numpy_paths = run_command(
  py,
  ['-c', 'import numpy, numpy.f2py; print(numpy.get_include()); print(numpy.f2py.get_include())'],
  check: true,
).stdout().strip().split('\n')
inc_numpy = numpy_paths[0].strip()
inc_f2py = numpy_paths[1].strip()

# Compiler arguments rather than include_directories(), which rejects absolute
# paths inside the source tree (e.g. a virtual environment in this folder)
f2py_dep = declare_dependency(
  sources: files(inc_f2py / 'fortranobject.c'),
  compile_args: ['-I' + inc_numpy, '-I' + inc_f2py],
)

extensions = {
  'WFNSYMLIB': wfnsymlib_sources,
  'QSYMLIB': qsymlib_sources,
}

foreach name, fortran_sources : extensions
  wrapper = custom_target(
    name + '_wrapper',
    input: name + '.pyf',
    output: name + 'module.c',
    command: [py, '-m', 'numpy.f2py', '@INPUT@', '--build-dir', '@OUTDIR@'],
  )

  py.extension_module(
    name,
    [wrapper, fortran_sources],
    include_directories: inc_fortran,
    dependencies: [f2py_dep, lapack_dep],
    fortran_args: ['-ffixed-line-length-none'],
    link_language: 'fortran',
    install: true,
    subdir: 'wfnsympy',
  )
endforeach

py.install_sources(
  'wfnsympy/__init__.py',
  'wfnsympy/errors.py',
  'wfnsympy/file_io.py',
  'wfnsympy/optimize.py',
  subdir: 'wfnsympy',
)
