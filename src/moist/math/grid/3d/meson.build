srcs += files(
  'base.f90',
  'adjoint.f90',
  'integration.f90',
  'cartesian.f90',
  'factory.f90',
)
inc_dirs += include_directories('.')
srcs += custom_target(
  'moist-molecular-includes',
  input: 'molecular.f90',
  depend_files: ['packed_forward.inc', 'packed_backward.inc'],
  output: 'molecular.f90',
  command: copy_fortran_source,
)
subdir('kernel')
