srcs += files(
   'adjoint.f90',
   'deflation.f90',
   'fgmres.f90',
   'gmres.f90',
   'jacobian.f90',
   'recycle.f90',
   'step.f90',
   'workspace.f90',
)
inc_dirs += include_directories('.')
srcs += custom_target(
  'moist-kernels-includes',
  input: 'kernels.f90',
  depend_files: 'kernels.inc',
  output: 'kernels.f90',
  command: copy_fortran_source,
)
