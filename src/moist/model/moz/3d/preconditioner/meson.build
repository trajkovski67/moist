inc_dirs += include_directories('.')
srcs += custom_target(
  'moist-krylov-includes',
  input: 'krylov.f90',
  depend_files: 'krylov.inc',
  output: 'krylov.f90',
  command: copy_fortran_source,
)
