   ! Shared by the two precisions in krylov.f90.
   public :: bounded_operator_type, bounded_gmres_type, bounded_gmres_result_type

   !> Relative slack of the acceptance test against the start residual
   real(wp), parameter :: slack = max(1.0e-10_wp, 10.0_wp*epsilon(1.0_wp))

   !> Linear operator with an optional (possibly varying) right preconditioner
   type, abstract :: bounded_operator_type
   contains
      !> y = A x
      procedure(matvec_interface), deferred :: matvec
      !> z = M^{-1} q; the identity unless overridden
      procedure :: precondition => operator_identity
   end type bounded_operator_type

   abstract interface
      !> y = A x
      !>
      !> @param[inout] self  operator and its scratch
      !> @param[in]    x     vector
      !> @param[out]   y     product
      !> @param[out]   ok    false when the product could not be formed
      subroutine matvec_interface(self, x, y, ok)
         import :: bounded_operator_type, wp
         implicit none(type, external)
         !> Operator
         class(bounded_operator_type), intent(inout) :: self
         !> Vector
         real(wp), contiguous, intent(in) :: x(:)
         !> Product
         real(wp), contiguous, intent(out) :: y(:)
         !> Whether the product was formed
         logical, intent(out) :: ok
      end subroutine matvec_interface
   end interface

   !> Outcome of one bounded solve
   type :: bounded_gmres_result_type
      !> Whether the solution was kept; false returns x = b
      logical :: accepted = .false.
      !> Arnoldi steps taken, also when the solve is not accepted
      integer :: iterations = 0
      !> Products with A, including the start and the acceptance check
      integer :: nmatvec = 0
   end type bounded_gmres_result_type

   !> Work space of the bounded solve, allocated once by `setup`
   type :: bounded_gmres_type
      private
      !> Most Arnoldi steps
      integer :: m = 0
      !> Vector length
      integer :: n = 0
      !> OpenMP team size
      integer :: nthreads = 1
      !> Orthonormal basis (n, m+1) and preconditioned directions (n, m)
      real(wp), allocatable :: v(:, :), z(:, :)
      !> Product and residual scratch (n)
      real(wp), allocatable :: w(:), r(:)
      !> Rotated Hessenberg matrix (m+1, m), rotated right-hand side (m+1)
      real(wp), allocatable :: h(:, :), g(:)
      !> Rotations, solution coefficients and projections (m)
      real(wp), allocatable :: cs(:), sn(:), y(:), proj(:), proj2(:)
   contains
      !> Allocate the work space
      procedure :: setup => gmres_setup
      !> Approximate A^{-1} b
      procedure :: solve => gmres_solve
   end type bounded_gmres_type

contains

   !> Identity preconditioner: z = q
   !>
   !> @param[inout] self  operator
   !> @param[in]    q     vector
   !> @param[out]   z     preconditioned vector
   !> @param[out]   ok    always true
   subroutine operator_identity(self, q, z, ok)
      !> Operator
      class(bounded_operator_type), intent(inout) :: self
      !> Vector
      real(wp), contiguous, intent(in) :: q(:)
      !> Preconditioned vector
      real(wp), contiguous, intent(out) :: z(:)
      !> Whether z was formed
      logical, intent(out) :: ok
      z = q
      ok = .true.
   end subroutine operator_identity

   !> Allocate the work space for vectors of length n and at most m steps
   !>
   !> @param[out] self      work space
   !> @param[in]  n         vector length
   !> @param[in]  m         most Arnoldi steps, at least 1
   !> @param[in]  nthreads  OpenMP team size
   !> @param[out] stat      allocation status for callers with a fallback
   subroutine gmres_setup(self, n, m, nthreads, stat)
      !> Work space
      class(bounded_gmres_type), intent(out) :: self
      !> Vector length
      integer, intent(in) :: n
      !> Most Arnoldi steps
      integer, intent(in) :: m
      !> OpenMP team size
      integer, intent(in) :: nthreads
      !> On allocation failure the caller discards the incomplete workspace.
      integer, optional, intent(out) :: stat

      self%n = n
      self%m = max(1, m)
      self%nthreads = max(1, nthreads)
      if (present(stat)) then
         allocate (self%v(n, self%m + 1), stat=stat)
         if (stat == 0) allocate (self%z(n, self%m), stat=stat)
         if (stat == 0) allocate (self%w(n), stat=stat)
         if (stat == 0) allocate (self%r(n), stat=stat)
         if (stat == 0) allocate (self%h(self%m + 1, self%m), stat=stat)
         if (stat == 0) allocate (self%g(self%m + 1), stat=stat)
         if (stat == 0) allocate (self%cs(self%m), stat=stat)
         if (stat == 0) allocate (self%sn(self%m), stat=stat)
         if (stat == 0) allocate (self%y(self%m), stat=stat)
         if (stat == 0) allocate (self%proj(self%m), stat=stat)
         if (stat == 0) allocate (self%proj2(self%m), stat=stat)
         if (stat /= 0) self%n = 0
      else
         allocate (self%v(n, self%m + 1), self%z(n, self%m), self%w(n), self%r(n), &
            & self%h(self%m + 1, self%m), self%g(self%m + 1), self%cs(self%m), self%sn(self%m), &
            & self%y(self%m), self%proj(self%m), self%proj2(self%m))
      end if
   end subroutine gmres_setup

   !> Approximate A^{-1} b from the start b; x = b when not accepted
   !>
   !> @param[inout] self    work space after `setup`
   !> @param[inout] op      operator and preconditioner
   !> @param[in]    b       right-hand side (n)
   !> @param[out]   x       approximate solution (n)
   !> @param[in]    rtol    residual reduction that ends the iteration
   !> @param[out]   result  acceptance, steps and products
   !> @param[in]    nsteps  most steps of this solve, at most `m`; default `m`
   !> @param[in]    verify  recompute b - A x after backsolve; default true
   subroutine gmres_solve(self, op, b, x, rtol, result, nsteps, verify)
      !> Work space
      class(bounded_gmres_type), intent(inout) :: self
      !> Operator
      class(bounded_operator_type), intent(inout) :: op
      !> Right-hand side
      real(wp), contiguous, intent(in) :: b(:)
      !> Approximate solution
      real(wp), contiguous, intent(out) :: x(:)
      !> Residual reduction that ends the iteration
      real(wp), intent(in) :: rtol
      !> Outcome
      type(bounded_gmres_result_type), intent(out) :: result
      !> Most steps of this solve
      integer, intent(in), optional :: nsteps
      !> Recompute true residual after backsolve
      logical, intent(in), optional :: verify
      real(wp) :: beta, hnorm, rnew
      integer :: j, k, i, idx, mk, nt
      logical :: ok, feasible, do_verify, all_fin

      nt = self%nthreads
      mk = self%m
      if (present(nsteps)) mk = max(1, min(self%m, nsteps))
      do_verify = .true.
      if (present(verify)) do_verify = verify
      !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. self%n >= 32768)
      do idx = 1, self%n
         x(idx) = b(idx)
      end do
      !$omp end parallel do
      call op%matvec(x, self%w, ok)
      result%nmatvec = 1
      if (.not. ok) return
      !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. self%n >= 32768)
      do idx = 1, self%n
         self%r(idx) = b(idx) - self%w(idx)
      end do
      !$omp end parallel do
      beta = blocked_norm(self%r, nt)
      if (.not. ieee_is_finite(beta)) return
      if (beta == 0.0_wp) then
         result%accepted = .true.
         return
      end if
      ! A subnormal FP32 norm can have an overflowing reciprocal.
      call divide_vector(self%r, beta, self%v(:, 1), nt)
      self%g = 0.0_wp
      self%g(1) = beta
      ! Clear the entries of the previous solve
      self%h = 0.0_wp
      k = 0
      do j = 1, mk
         result%iterations = j
         call op%precondition(self%v(:, j), self%z(:, j), ok)
         if (ok) then
            all_fin = .true.
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. self%n >= 32768) reduction(.and.:all_fin)
            do idx = 1, self%n
               all_fin = all_fin .and. ieee_is_finite(self%z(idx, j))
            end do
            !$omp end parallel do
            ok = all_fin
         end if
         if (.not. ok) then
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. self%n >= 32768)
            do idx = 1, self%n
               self%z(idx, j) = self%v(idx, j)
            end do
            !$omp end parallel do
         end if
         call op%matvec(self%z(:, j), self%w, ok)
         result%nmatvec = result%nmatvec + 1
         if (.not. ok) exit
         ! Classical Gram-Schmidt, second pass against loss of orthogonality
         call project_basis(self%n, j, self%v(:, 1:j), self%w, self%proj(1:j), nt)
         call update_basis(self%n, j, self%v(:, 1:j), self%proj(1:j), -1.0_wp, self%w, nt)
         call project_basis(self%n, j, self%v(:, 1:j), self%w, self%proj2(1:j), nt)
         call update_basis(self%n, j, self%v(:, 1:j), self%proj2(1:j), -1.0_wp, self%w, nt)
         self%h(1:j, j) = self%proj(1:j) + self%proj2(1:j)
         hnorm = blocked_norm(self%w, nt)
         if (.not. ieee_is_finite(hnorm) .or. .not. all(ieee_is_finite(self%h(1:j, j)))) exit
         self%h(j + 1, j) = hnorm
         do i = 1, j - 1
            call apply_givens(self%cs(i), self%sn(i), self%h(i, j), self%h(i + 1, j))
         end do
         call generate_givens(self%h(j, j), self%h(j + 1, j), self%cs(j), self%sn(j))
         call apply_givens(self%cs(j), self%sn(j), self%h(j, j), self%h(j + 1, j))
         call apply_givens(self%cs(j), self%sn(j), self%g(j), self%g(j + 1))
         k = j
         if (abs(self%g(j + 1)) <= rtol*beta) exit
         ! Breakdown: the next basis vector is undefined
         if (hnorm <= 10.0_wp*epsilon(1.0_wp)*maxval(abs(self%h(1:j, j)))) exit
         if (j < mk) call divide_vector(self%w, hnorm, self%v(:, j + 1), nt)
      end do
      ! A projected system singular up to rounding drops its last directions
      do while (k > 0)
         call upper_backsolve(self%h(1:k, 1:k), self%g(1:k), self%y(1:k), feasible, &
            & rank_tol=10.0_wp*epsilon(1.0_wp))
         if (feasible) exit
         k = k - 1
      end do
      if (k == 0) return
      call update_basis(self%n, k, self%z(:, 1:k), self%y(1:k), 1.0_wp, x, nt)
      all_fin = .true.
      !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. self%n >= 32768) reduction(.and.:all_fin)
      do idx = 1, self%n
         all_fin = all_fin .and. ieee_is_finite(x(idx))
      end do
      !$omp end parallel do
      if (.not. all_fin) then
         x = b
         return
      end if
      if (.not. do_verify .and. k == result%iterations) then
         rnew = abs(self%g(k + 1))
         ok = ieee_is_finite(rnew) .and. rnew <= (1.0_wp + slack)*beta
      else
         call op%matvec(x, self%w, ok)
         result%nmatvec = result%nmatvec + 1
         if (ok) then
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. self%n >= 32768)
            do idx = 1, self%n
               self%r(idx) = b(idx) - self%w(idx)
            end do
            !$omp end parallel do
            rnew = blocked_norm(self%r, nt)
            ok = ieee_is_finite(rnew) .and. rnew <= (1.0_wp + slack)*beta
         end if
      end if
      if (.not. ok) then
         x = b
         return
      end if
      result%accepted = .true.
   end subroutine gmres_solve
