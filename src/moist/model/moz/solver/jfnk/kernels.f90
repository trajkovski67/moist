!> Blocked vector kernels of the JFNK solve
module moist_model_moz_solver_jfnk_kernels
   use mctc_env, only: wp
   use moist_math_blas, only: gemv, gemv_rows, dot
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none(type, external)
   private
   include "kernels.inc"
end module moist_model_moz_solver_jfnk_kernels

!> Single-precision JFNK vector kernels
module moist_model_moz_solver_jfnk_kernels_sp
   use mctc_env, only: wp => sp
   use moist_math_blas, only: gemv, gemv_rows, dot
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none(type, external)
   private
   include "kernels.inc"
end module moist_model_moz_solver_jfnk_kernels_sp
