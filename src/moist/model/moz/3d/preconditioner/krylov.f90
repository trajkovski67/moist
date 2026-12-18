!> Bounded flexible right GMRES for approximate inverses inside a preconditioner
!>
!> - Solves A x = b approximately, starting from x0 = b (the identity action), with at
!>   most `m` Arnoldi steps and no restart
!> - Flexible: each direction z_j = M^{-1} v_j is kept, so M may change from step to step
!>   (it may itself run an inner iteration); x = b + Z y
!> - Classical Gram-Schmidt with a second pass, Givens rotations
!> - Stops when the residual estimate reaches `rtol` times |b - A b|, or at breakdown;
!>   a singular projected system drops its last directions
!> - Requires finite x. With verify=false and a full backsolve use the Arnoldi estimate,
!>   otherwise recompute the residual. Accept when the residual is at most
!>   |b - A b| (relative slack `slack`); otherwise x = b
!> - Reductions in fixed blocks, so results do not depend on the thread count
module moist_model_moz_3d_preconditioner_krylov
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mctc_env, only: wp
   use moist_model_moz_solver_jfnk_kernels, only: blocked_norm, divide_vector, project_basis, update_basis, &
      & generate_givens, apply_givens, upper_backsolve
   implicit none(type, external)
   private
   include "krylov.inc"
end module moist_model_moz_3d_preconditioner_krylov

!> Single-precision bounded GMRES for the auxiliary lattices
module moist_model_moz_3d_preconditioner_krylov_sp
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mctc_env, only: wp => sp
   use moist_model_moz_solver_jfnk_kernels_sp, only: blocked_norm, divide_vector, project_basis, update_basis, &
      & generate_givens, apply_givens, upper_backsolve
   implicit none(type, external)
   private
   include "krylov.inc"
end module moist_model_moz_3d_preconditioner_krylov_sp
