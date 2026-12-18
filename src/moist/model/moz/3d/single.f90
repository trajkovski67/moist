!> A single flexible GMRES cycle for a packed molecular forward or adjoint solve.
!> The caller owns the FP64 state, evaluates the true residual and can
!> discard this direction without undoing an update to that state.
module moist_model_moz_3d_single
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mctc_env, only: wp, sp
   use moist_context, only: resolve_num_threads
   use moist_model_moz_solver_core_evaluator, only: single_cycle_type
   use moist_model_moz_solver_jfnk_kernels_sp, only: blocked_dot, blocked_norm, divide_vector, project_basis, update_basis, &
      & generate_givens, apply_givens, upper_backsolve
   use moist_model_moz_3d_equation, only: uv3d_equation_type
   use moist_model_moz_3d_preconditioner, only: uv3d_aux_preconditioner_type, sp_derivative_limit
   implicit none(type, external)
   private

   public :: uv3d_single_cycle_type

   !> Each forward or adjoint solve lends its operator and linearization.
   !> Bind equation, aux and derivative before solving. Without an
   !> allow_relaxed flag the forward solve uses the full transform plan.
   !> Reuse the basis across Newton steps or transpose refinement steps.
   type, extends(single_cycle_type) :: uv3d_single_cycle_type
      type(uv3d_equation_type), pointer :: equation => null()
      type(uv3d_aux_preconditioner_type), pointer :: aux => null()
      real(wp), pointer, contiguous :: derivative(:, :) => null()
      logical, pointer :: allow_relaxed => null()
      logical :: transposed = .false.
      integer :: full = 0, relaxed = 0
      real(sp), allocatable, private :: dc(:, :), v(:, :), z(:, :), w(:)
   contains
      procedure :: solve => solve_cycle
      procedure :: reject => reject_cycle
      procedure :: release_basis
   end type uv3d_single_cycle_type

contains

   !> Free the basis before the ordinary solver needs its own workspace.
   subroutine reject_cycle(self)
      class(uv3d_single_cycle_type), intent(inout) :: self
      self%failed = .true.
      call release_basis(self)
   end subroutine reject_cycle

   !> Release complete or partially allocated storage without rejecting the cycle.
   !>
   !> @param[inout] self  Cycle whose workspace is being released
   subroutine release_basis(self)
      !> FP32 cycle
      class(uv3d_single_cycle_type), intent(inout) :: self
      if (allocated(self%v)) deallocate (self%v)
      if (allocated(self%z)) deallocate (self%z)
      if (allocated(self%dc)) deallocate (self%dc)
      if (allocated(self%w)) deallocate (self%w)
   end subroutine release_basis

   !> Solve with J or its transpose from zero. Keep the preconditioned directions
   !> because the approximate inverse can vary between Arnoldi steps.
   subroutine solve_cycle(self, rhs, delta, m, eta, cgs2, iterations, slope, ok)
      class(uv3d_single_cycle_type), intent(inout) :: self
      real(wp), intent(in) :: rhs(:), eta
      real(wp), intent(out) :: delta(:), slope
      integer, intent(in) :: m
      logical, intent(in) :: cgs2
      integer, intent(out) :: iterations
      logical, intent(out) :: ok

      integer :: n, ng, nv, nt, i, j, k, stat
      logical :: valid, breakdown, relaxed
      real(sp) :: beta, rho, norm, tolerance
      real(wp) :: rhs_scale, inv_scale
      real(sp) :: cs(m), sn(m), h(m+1, m), g(m+1), y(m), proj(m)

      ok = .false.
      iterations = 0
      slope = 0.0_wp
      if (.not. associated(self%equation) .or. .not. associated(self%aux) .or. .not. associated(self%derivative)) return
      if (.not. self%aux%can_apply_sp()) return
      n = size(rhs)
      ng = size(self%derivative, 1)
      nv = size(self%derivative, 2)
      nt = resolve_num_threads(self%equation%nthreads)
      if (n /= ng*nv .or. size(delta) /= n .or. m < 1) return
      ! A shorter restart can reuse the basis, but both field dimensions must match.
      if (allocated(self%v)) then
         if (size(self%z, 2) < m .or. any(shape(self%dc) /= [ng, nv])) call release_basis(self)
      end if
      if (.not. allocated(self%v)) then
         allocate (self%v(n, m+1), stat=stat)
         if (stat == 0) allocate (self%z(n, m), stat=stat)
         if (stat == 0) allocate (self%dc(ng, nv), stat=stat)
         if (stat == 0) allocate (self%w(n), stat=stat)
         if (stat /= 0) then
            call release_basis(self)
            return
         end if
      end if

      ! Normalize before casting so the FP32 squared norm stays in range.
      ! Restore the original units of the step and slope below.
      rhs_scale = maxval(abs(rhs))
      if (.not. ieee_is_finite(rhs_scale) .or. rhs_scale < tiny(1.0_wp)) return
      relaxed = .false.
      if (.not. self%transposed .and. associated(self%allow_relaxed)) then
         ! Keep a decade between the forcing term and the relaxed transform.
         relaxed = self%allow_relaxed .and. eta > 10.0_wp*self%equation%jvp_tol
      end if
      inv_scale = 1.0_wp/rhs_scale
      ! A direct caller can bind a different derivative from the one
      ! restricted to the lattice. Reject it before any overflowing cast.
      valid = .true.
      !$omp parallel do collapse(2) schedule(static) num_threads(nt) reduction(.and.:valid)
      do j = 1, nv
         do i = 1, ng
            if (abs(self%derivative(i, j)) <= sp_derivative_limit) then
               self%dc(i, j) = real(self%derivative(i, j), sp)
            else
               valid = .false.
            end if
            self%w(i+(j-1)*ng) = real(rhs(i+(j-1)*ng)*inv_scale, sp)
         end do
      end do
      !$omp end parallel do
      if (.not. valid) return
      beta = blocked_norm(self%w, nt)
      if (.not. ieee_is_finite(beta) .or. beta <= 0.0_sp) return
      tolerance = max(tiny(1.0_sp), real(eta, sp)*beta)
      ! Limit the accuracy requested of one float cycle. The FP64 refinement
      ! loop still tests the original, unpreconditioned transpose residual.
      if (self%transposed) tolerance = max(tolerance, 1.0e-5_sp*beta)
      call divide_vector(self%w, beta, self%v(:, 1), nt)
      g = 0.0_sp
      g(1) = beta

      do k = 1, m
         call self%aux%apply_sp(self%v(:, k), self%z(:, k), valid)
         if (.not. valid) return
         norm = blocked_norm(self%z(:, k), nt)
         if (.not. ieee_is_finite(norm) .or. norm <= 0.0_sp) return
         iterations = k
         call product(self%z(:, k), self%w, valid)
         if (relaxed) then
            self%relaxed = self%relaxed + 1
         else
            self%full = self%full + 1
         end if
         if (.not. valid) return

         if (cgs2) then
            call project_basis(n, k, self%v, self%w, h(1:k, k), nt)
            call update_basis(n, k, self%v, h(1:k, k), -1.0_sp, self%w, nt)
            call project_basis(n, k, self%v, self%w, proj(1:k), nt)
            call update_basis(n, k, self%v, proj(1:k), -1.0_sp, self%w, nt)
            h(1:k, k) = h(1:k, k) + proj(1:k)
         else
            do j = 1, k
               h(j, k) = blocked_dot(self%v(:, j), self%w, nt)
               !$omp parallel do schedule(static) num_threads(nt)
               do i = 1, n
                  self%w(i) = self%w(i) - h(j, k)*self%v(i, j)
               end do
               !$omp end parallel do
            end do
         end if

         norm = blocked_norm(self%w, nt)
         if (.not. ieee_is_finite(norm) .or. .not. all(ieee_is_finite(h(1:k, k)))) return
         h(k+1, k) = norm
         breakdown = norm <= 10.0_sp*epsilon(1.0_sp)*maxval(abs(h(1:k, k)))
         if (.not. breakdown) call divide_vector(self%w, norm, self%v(:, k+1), nt)
         do j = 1, k-1
            call apply_givens(cs(j), sn(j), h(j, k), h(j+1, k))
         end do
         call generate_givens(h(k, k), h(k+1, k), cs(k), sn(k))
         call apply_givens(cs(k), sn(k), h(k, k), h(k+1, k))
         call apply_givens(cs(k), sn(k), g(k), g(k+1))
         rho = abs(g(k+1))
         if (.not. ieee_is_finite(rho)) return
         if (rho < tolerance) exit
         if (breakdown) return
      end do
      ! A restart, rank loss or nonfinite direction goes to the ordinary
      ! flexible solver at this same iterate.
      if (k > m) return
      call upper_backsolve(h(1:k, 1:k), g(1:k), y(1:k), valid, rank_tol=10.0_sp*epsilon(1.0_sp))
      if (.not. valid) return
      !$omp parallel do schedule(static) num_threads(nt)
      do i = 1, n
         self%w(i) = 0.0_sp
      end do
      !$omp end parallel do
      call update_basis(n, k, self%z, y(1:k), 1.0_sp, self%w, nt)
      !$omp parallel do schedule(static) num_threads(nt) reduction(.and.:valid)
      do i = 1, n
         delta(i) = rhs_scale*real(self%w(i), wp)
         valid = valid .and. ieee_is_finite(delta(i))
      end do
      !$omp end parallel do
      slope = (real(rho, wp)**2 - real(beta, wp)**2)*rhs_scale**2
      ok = valid .and. ieee_is_finite(slope) .and. slope < 0.0_wp

   contains

      !> View the contiguous Arnoldi vectors as site columns without copying.
      subroutine product(direction, jv, success)
         real(sp), intent(in) :: direction(ng, nv)
         real(sp), intent(out) :: jv(ng, nv)
         logical, intent(out) :: success
         call self%equation%jvp_sp(self%dc, direction, jv, relaxed, success, transposed=self%transposed)
      end subroutine product
   end subroutine solve_cycle

end module moist_model_moz_3d_single
