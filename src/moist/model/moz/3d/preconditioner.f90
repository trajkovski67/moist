!> Cartesian auxiliary-space preconditioner of the 3D UV Jacobian
!>
!> - Approximates the inverse of J v = v - T'(c' v) with periodic Cartesian lattices; the
!>   molecular residual, Jacobian and convergence test stay as they are
!> - Lattice: a cube of side L = max_d 2 pi/dk_d of the grid's Fourier modes (n_d dr on a
!>   Cartesian grid), centred on the points, with n cells per axis; n is capped at the
!>   finest lattice the grid's modes resolve, L/dr rounded down to even
!> - Transfers (`moist_math_grid_deposit`): P trilinear from the cell centres, R the
!>   weighted deposition w_i P_ia / m_a; the same for every solvent site
!> - Lattice Jacobian J_n x = x - k2r[(P^T - I) r2k(D_n x)] with the bulk response tabulated
!>   at the lattice's own k-points and D_n = R c', frozen per Newton step (`refresh`)
!> - Nested level (coarse_n = n/2): D averaged over 2x2x2 cells, the same Jacobian on the
!>   coarse lattice; B(q) = q + P_2(y - R_2 q) with y from bounded GMRES on J_coarse,
!>   R_2 the block average and P_2 the injection
!> - Fine level: bounded flexible GMRES on J_n preconditioned by B (B = I without nesting)
!> - Molecular action: M^{-1} v = v + P(z - R v) with z ~ J_n^{-1} R v; v when the lattice
!>   solve is not accepted. Molecular modes R does not see pass unchanged
!> - The inner solves make M^{-1} depend on v: use it as a flexible right preconditioner
!> - Storage stays inside: `setup` places the lattices, has a response source tabulate the
!>   bulk response at their k-points and builds the operators; callers query sizes and work
module moist_model_moz_3d_preconditioner
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: iso_c_binding, only: c_int, c_float, c_float_complex
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mctc_env, only: wp, error_type, fatal_error
   use mctc_io_utils, only: to_lower
   use moist_context, only: moist_context_type
   use moist_utils_timer, only: cat_preconditioner
   use moist_math_fft, only: moist_fft_r2c_3d_batch_f32, moist_fft_c2r_3d_batch_f32
   use moist_math_grid_3d_base, only: moist_math_grid_3d_type
   use moist_math_grid_3d_cartesian, only: moist_math_grid_3d_cartesian_type, new_cartesian_box_grid
   use moist_math_grid_deposit, only: grid_deposit_type
   use moist_math_grid_layout, only: moist_math_grid_layout_type, layout_cartesian
   use moist_model_moz_3d_equation, only: uv3d_equation_type
   use moist_model_moz_3d_susceptibility, only: uv3d_susceptibility_type, new_uv3d_susceptibility
   use moist_model_moz_solvent_vv, only: solvent_vv_type
   use moist_model_moz_3d_preconditioner_krylov, only: bounded_operator_type, bounded_gmres_type, &
      & bounded_gmres_result_type
   use moist_model_moz_3d_preconditioner_krylov_sp, only: bounded_operator_sp_type => bounded_operator_type, &
      & bounded_gmres_sp_type => bounded_gmres_type, bounded_gmres_sp_result_type => bounded_gmres_result_type
   use moist_model_moz_solver_jfnk_kernels, only: blocked_dot
   use moist_model_moz_solver_core_preconditioner, only: moist_model_moz_solver_preconditioner_type
   implicit none(type, external)
   private

   public :: uv3d_aux_preconditioner_type, uv3d_aux_statistics_type, uv3d_aux_level_type
   public :: uv3d_aux_response_source_type, uv3d_aux_solvent_source_type, new_uv3d_aux_level

   !> Reserve exponent range for two nested lattice products and their
   !> squared norms. A derivative that fits in FP32 can still overflow an
   !> unnormalized FFT long before its output is scaled by 1/ncell.
   real(wp), parameter, public :: sp_derivative_limit = sqrt(sqrt(real(huge(1.0_c_float), wp)))
   !> Leave half the FP32 exponent range for FFT sums and products after
   !> restricting a normalized Krylov direction to the lattice.
   real(wp), parameter :: sp_lattice_limit = sqrt(real(huge(1.0_c_float), wp))
   public :: auxiliary_guess_fits

   !> Bulk response tables at the k-points of a lattice
   type, abstract :: uv3d_aux_response_source_type
   contains
      !> Response at the k-points of `grid`
      procedure(tabulate_interface), deferred :: tabulate
   end type uv3d_aux_response_source_type

   abstract interface
      !> Response at the k-points of a lattice
      !>
      !> @param[in]  self      source
      !> @param[in]  grid      lattice with its k-points
      !> @param[out] response  response table
      !> @param[out] error     tabulation failure
      subroutine tabulate_interface(self, grid, response, error)
         import :: uv3d_aux_response_source_type, moist_math_grid_3d_type, uv3d_susceptibility_type, error_type
         implicit none(type, external)
         !> Source
         class(uv3d_aux_response_source_type), intent(in) :: self
         !> Lattice with its k-points
         class(moist_math_grid_3d_type), intent(in) :: grid
         !> Response table
         type(uv3d_susceptibility_type), intent(out) :: response
         !> Tabulation failure
         type(error_type), allocatable, intent(out) :: error
      end subroutine tabulate_interface
   end interface

   !> The solvent's own response (`new_uv3d_susceptibility`), as the molecular grid uses
   type, extends(uv3d_aux_response_source_type) :: uv3d_aux_solvent_source_type
      !> Solved bulk solvent, borrowed for the setup
      type(solvent_vv_type), pointer :: solvent => null()
      !> Susceptibility mode: oz, direct or linear
      character(len=:), allocatable :: mode
   contains
      !> Response of the solved bulk solvent at the k-points of a lattice
      procedure :: tabulate => solvent_tabulate
   end type uv3d_aux_solvent_source_type

   !> Work of the preconditioner; index 1 the fine lattice, 2 the coarse one
   type :: uv3d_aux_statistics_type
      !> Active implementation, after the grid cap and automatic precision choice
      logical :: direct_2to1 = .false., single_precision = .false.
      !> Molecular applications
      integer(int64) :: napply = 0
      !> Bounded solves per lattice
      integer(int64) :: nsolve(2) = 0
      !> Arnoldi steps per lattice
      integer(int64) :: niteration(2) = 0
      !> Lattice Jacobian products per lattice
      integer(int64) :: nproduct(2) = 0
      !> Solves that returned the identity action, per lattice
      integer(int64) :: nfallback(2) = 0
   end type uv3d_aux_statistics_type

   !> One lattice: J x = x - T'(D x)
   type, extends(bounded_operator_type) :: uv3d_aux_level_type
      private
      !> Cells per axis
      integer :: n = 0
      !> Cells and solvent sites
      integer :: ncell = 0, nv = 0
      !> OpenMP team size
      integer :: nthreads = 1
      !> Lattice as a Cartesian grid
      type(moist_math_grid_3d_cartesian_type) :: grid
      !> Map derivative on the lattice with its own response table
      type(uv3d_equation_type) :: equation
      !> Frozen closure derivative D (ncell, nv)
      real(wp), allocatable :: d(:, :)
      !> Scratch (ncell, nv)
      real(wp), allocatable :: work(:, :)
      !> Apply transpose lattice Jacobian J^T = I - D T'^T when true
      logical :: transpose_mode = .false.
      !> Use single-precision products for this linearization. The presence
      !> of d_sp indicates whether single precision was requested at setup.
      logical :: use_sp = .false.
      !> Independently check the starting and final residuals in double precision
      logical :: verify = .false.
      !> Reciprocal-space point count on this lattice
      integer :: nk = 0
      !> Single-precision derivative, real-space scratch and k-space scratch
      real(c_float), allocatable :: d_sp(:, :), r_sp(:, :)
      complex(c_float_complex), allocatable :: ck_sp(:, :), tk_sp(:, :)
      !> Single-precision shifted response P_ga - delta_ga (nv, nv, nshell) and k-shell map (nk)
      real(c_float), allocatable :: resp_sp(:, :, :)
      integer, allocatable :: resp_idx(:)
   contains
      !> J x = x - T'(D x) on this lattice
      procedure :: matvec => level_matvec
      !> Freeze a closure derivative on the cells (ncell, nv)
      procedure :: set_derivative => level_set_derivative
   end type uv3d_aux_level_type

   !> Fine lattice, preconditioned by the coarse correction when nested
   type, extends(uv3d_aux_level_type) :: uv3d_aux_fine_level_type
      private
      !> Whether the coarse lattice is used
      logical :: nested = .false.
      !> Residual reduction of the coarse solves
      real(wp) :: rtol = 0.1_wp
      !> Coarse lattice
      type(uv3d_aux_level_type) :: coarse
      !> Work space of the coarse solves
      type(bounded_gmres_type) :: coarse_solver
      !> Coarse right-hand side and solution (ncell_coarse*nv)
      real(wp), allocatable :: bc(:), yc(:)
      !> Coarse solves, steps, products and fallbacks
      integer(int64) :: nsolve = 0, niteration = 0, nproduct = 0, nfallback = 0
   contains
      !> Coarse correction of a fine-lattice vector; the vector itself without nesting
      procedure :: precondition => fine_precondition
   end type uv3d_aux_fine_level_type

   !> Native single-precision workspace for one bounded lattice solve
   type :: lattice_workspace_sp_type
      type(bounded_gmres_sp_type) :: solver
      real(c_float), allocatable :: b(:), z(:)
   end type lattice_workspace_sp_type

   !> Single-precision lattice workspace with transfers for the current operator.
   type :: aux_workspace_sp_type
      type(lattice_workspace_sp_type) :: fine, coarse
      real(c_float), allocatable :: share(:), weight(:, :)
   end type aux_workspace_sp_type

   !> A short-lived view of a lattice and its optional coarse correction
   type, extends(bounded_operator_sp_type) :: lattice_operator_sp_type
      class(uv3d_aux_level_type), pointer :: level => null()
      type(lattice_workspace_sp_type), pointer :: coarse => null()
   contains
      procedure :: matvec => level_matvec_sp
      procedure :: precondition => level_precondition_sp
   end type lattice_operator_sp_type

   !> Cartesian auxiliary-space preconditioner
   type, extends(moist_model_moz_solver_preconditioner_type) :: uv3d_aux_preconditioner_type
      private
      !> Run context for timers, borrowed; may stay null
      type(moist_context_type), pointer :: ctx => null()
      !> Requested fine cells per axis
      integer :: aux_n = 64
      !> Residual reduction of the lattice solves
      real(wp) :: rtol = 0.1_wp
      !> Molecular points and solvent sites
      integer :: ngrid = 0, nv = 0
      !> OpenMP team size
      integer :: nthreads = 1
      !> Lattice side, bohr
      real(wp) :: lattice_side = 0.0_wp
      !> Transfers between the molecular points and the fine lattice
      type(grid_deposit_type) :: deposit
      !> Use matrix-free separable 2:1 periodic trilinear transfers on uniform cubic Cartesian grids
      logical :: direct_2to1 = .false.
      !> Fine lattice and, inside it, the coarse one
      type(uv3d_aux_fine_level_type) :: fine
      !> Bulk response tabulated at the fine lattice k-points (reused for coarse warm starts)
      type(uv3d_susceptibility_type) :: fine_response_table
      !> Work space of the fine solves
      type(bounded_gmres_type) :: solver
      !> Same Arnoldi limit as the regular solve, with storage allocated on demand
      integer :: max_iter = 0
      type(aux_workspace_sp_type), allocatable :: single
      !> Fine right-hand side and solution (ncell*nv)
      real(wp), allocatable :: b(:), z(:)
      !> Molecular correction (ngrid, nv)
      real(wp), allocatable :: correction(:, :)
      !> Lattices placed and operators built
      logical :: placed = .false., has_operators = .false.
      !> Lent to a solve, refreshed since, and acting on J^T instead of J
      logical :: lent = .false., refreshed = .false., transpose_mode = .false.
      !> Both frozen derivatives are safe in FP32, independently of transfer direction
      logical :: derivative_sp = .false.
      !> Fine-lattice work
      type(uv3d_aux_statistics_type) :: fine_stats
   contains
      !> Place the lattices on a grid, tabulate their responses and build the operators
      procedure :: setup => aux_setup
      !> Only place the interpolation lattice and tabulate its solvent response
      procedure :: setup_guess => aux_setup_guess
      !> Whether the operators are built
      procedure :: built => aux_built
      !> Whether it was built for a solve with these points and sites
      procedure :: check => aux_check
      !> Whether the preconditioner is lent to a solve
      procedure :: attached => aux_attached
      !> Whether the coarse lattice is used
      procedure :: nested => aux_nested
      !> Cells per axis of the fine (1) or coarse (2) lattice; 0 without it
      procedure :: lattice_size => aux_lattice_size
      !> Lattice side, bohr
      procedure :: side => aux_side
      !> Copy the fine Cartesian lattice grid (for coarse-grid warm starts)
      procedure :: get_fine_grid => aux_get_fine_grid
      !> Copy the bulk response tabulated on the fine lattice
      procedure :: get_fine_response => aux_get_fine_response
      !> Interpolate a fine-lattice field onto the molecular points
      procedure :: interpolate_field => aux_interpolate_field
      !> Toggle transpose preconditioning mode (J^T vs J)
      procedure :: set_transpose => aux_set_transpose
      !> Freeze the closure derivative of the current Newton step
      procedure :: refresh => aux_refresh
      !> Lend the preconditioner to a solve
      procedure :: attach => aux_attach
      !> End the solve the preconditioner was lent to
      procedure :: detach => aux_detach
      !> Work so far
      procedure :: statistics => aux_statistics
      !> Whether the operators are built and hold this Newton step's derivative
      procedure :: ready => aux_ready
      !> M^{-1} v = v + P(z - R v), z ~ J^{-1} R v
      procedure :: apply => aux_apply
      !> Whether this configuration permits native single-precision vectors
      procedure :: can_apply_sp => aux_can_apply_sp
      !> Apply the current preconditioner to a single-precision Krylov vector
      procedure :: apply_sp => aux_apply_sp
      !> Name and lattice sizes for the solver notes
      procedure :: describe => aux_describe
      !> The inner solves make the action depend on the vector
      procedure :: flexible => aux_flexible
   end type uv3d_aux_preconditioner_type

contains

   !> Place the lattices on an updated grid, tabulate their responses and build the operators
   !>
   !> @param[inout] self      preconditioner; a previous setup is dropped
   !> @param[in]    grid      updated grid with Fourier modes
   !> @param[in]    source    bulk response at the lattices' k-points
   !> @param[in]    beta      inverse thermal energy, 1/Hartree
   !> @param[in]    aux_n     requested fine cells per axis, even, at least 4
   !> @param[in]    coarse_n  aux_n, or aux_n/2 for a nested coarse lattice
   !> @param[in]    max_iter  most Arnoldi steps per lattice solve, at least 1
   !> @param[in]    rtol      residual reduction of the lattice solves, in (0, 1)
   !> @param[in]    nthreads  OpenMP team size
   !> @param[out]   error     invalid settings or weights, grid not updated or without Fourier
   !>                          modes, fewer than 4 usable cells per axis, points the lattice
   !>                          box does not enclose, a response source without solvent,
   !>                          tables, or lattice equation setup
   !> @param[in]    ctx       run context for timers, borrowed
   !> @param[in]    precision automatic, single or double precision lattice products
   !> @param[in]    verify    check each candidate with double-precision products
   subroutine aux_setup(self, grid, source, beta, aux_n, coarse_n, max_iter, rtol, nthreads, error, ctx, &
      & precision, verify)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      !> Updated grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Response source
      class(uv3d_aux_response_source_type), intent(in) :: source
      !> Inverse thermal energy
      real(wp), intent(in) :: beta
      !> Requested fine and coarse cells per axis
      integer, intent(in) :: aux_n, coarse_n
      !> Most Arnoldi steps
      integer, intent(in) :: max_iter
      !> Residual reduction
      real(wp), intent(in) :: rtol
      !> OpenMP team size
      integer, intent(in) :: nthreads
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Run context
      type(moist_context_type), intent(in), target, optional :: ctx
      character(len=*), intent(in), optional :: precision
      logical, intent(in), optional :: verify
      type(uv3d_susceptibility_type) :: fine, coarse
      logical :: use_sp, check_residual

      call self%detach()
      self%placed = .false.
      self%has_operators = .false.
      if (max_iter < 1 .or. .not. (rtol > 0.0_wp .and. rtol < 1.0_wp)) then
         call fatal_error(error, "cartesian-aux: inner steps must be at least 1 and the tolerance in (0, 1)")
         return
      end if
      use_sp = rtol >= 1.0e-5_wp
      if (present(precision)) then
         select case (to_lower(trim(adjustl(precision))))
         case ("auto")
            ! Keep the tolerance-dependent default.
         case ("single")
            use_sp = .true.
         case ("double")
            use_sp = .false.
         case default
            call fatal_error(error, "cartesian-aux: aux_precision must be auto, single or double")
            return
         end select
      end if
      check_residual = .false.
      if (present(verify)) check_residual = verify
      call place_lattices(self, grid, aux_n, coarse_n, nthreads, error, guess_only=.false.)
      if (allocated(error)) return
      call source%tabulate(self%fine%grid, fine, error)
      if (.not. allocated(error) .and. self%fine%nested) call source%tabulate(self%fine%coarse%grid, coarse, error)
      if (allocated(error)) return
      if (self%fine%nested) then
         call build_operators(self, fine, coarse, beta, max_iter, rtol, use_sp, check_residual, error, ctx)
      else
         call build_operators(self, fine, fine, beta, max_iter, rtol, use_sp, check_residual, error, ctx)
      end if
   end subroutine aux_setup

   !> A Cartesian guess may use at most half the target points. Divide before
   !> comparing so even a very long axis cannot overflow the cell count.
   logical function auxiliary_guess_fits(grid, n) result(fits)
      class(moist_math_grid_3d_type), intent(in) :: grid
      integer, intent(in) :: n

      fits = .false.
      if (n < 1) return
      fits = trim(adjustl(grid%kind_name())) == "molecular"
      if (.not. fits) fits = n <= grid%ngrid/2/n/n
   end function auxiliary_guess_fits

   !> Standalone warm starts need no Krylov bases, derivative arrays or second lattice.
   !> An oversized guess leaves the lattice unplaced (lattice_size(1) == 0).
   subroutine aux_setup_guess(self, grid, solvent, mode, n, nthreads, error)
      class(uv3d_aux_preconditioner_type), intent(out) :: self
      class(moist_math_grid_3d_type), intent(in) :: grid
      type(solvent_vv_type), intent(in) :: solvent
      character(len=*), intent(in) :: mode
      integer, intent(in) :: n, nthreads
      type(error_type), allocatable, intent(out) :: error

      call place_lattices(self, grid, n, n, nthreads, error, guess_only=.true.)
      if (allocated(error) .or. .not. self%placed) return
      call new_uv3d_susceptibility(self%fine_response_table, self%fine%grid, solvent, mode, error)
   end subroutine aux_setup_guess

   !> Place the lattices on an updated grid and build the transfers
   !>
   !> @param[inout] self      preconditioner
   !> @param[in]    grid      updated grid with Fourier modes
   !> @param[in]    aux_n     requested fine cells per axis, even, at least 4
   !> @param[in]    coarse_n  aux_n, or aux_n/2 for a nested coarse lattice
   !> @param[in]    nthreads  OpenMP team size
   !> @param[out]   error     grid not updated or without Fourier modes, invalid sizes or weights
   !> @param[in]    guess_only  skip oversized standalone guesses before building transfers
   subroutine place_lattices(self, grid, aux_n, coarse_n, nthreads, error, guess_only)
      !> Preconditioner
      type(uv3d_aux_preconditioner_type), intent(inout) :: self
      !> Updated grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Requested fine cells per axis
      integer, intent(in) :: aux_n
      !> Requested coarse cells per axis
      integer, intent(in) :: coarse_n
      !> OpenMP team size
      integer, intent(in) :: nthreads
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in) :: guess_only
      real(wp), parameter :: two_pi = 8.0_wp*atan(1.0_wp)
      type(moist_math_grid_layout_type) :: layout
      real(wp) :: spacing, box_origin(3)
      integer :: nmax, n

      if (aux_n < 4 .or. mod(aux_n, 2) /= 0) then
         call fatal_error(error, "cartesian-aux: auxiliary cells per axis must be even and at least 4")
         return
      end if
      if (coarse_n /= aux_n .and. coarse_n /= aux_n/2) then
         call fatal_error(error, "cartesian-aux: coarse cells per axis must equal the auxiliary ones or half of them")
         return
      end if
      if (grid%ngrid < 1 .or. .not. allocated(grid%xyz) .or. .not. allocated(grid%w)) then
         call fatal_error(error, "cartesian-aux needs an updated grid")
         return
      end if
      call grid%get_layout(layout)
      if (layout%kind == layout_cartesian) then
         spacing = layout%spacing
         self%lattice_side = real(maxval(layout%shape), wp)*spacing
      else if (allocated(layout%kspacing) .and. allocated(layout%kmodes)) then
         self%lattice_side = two_pi/minval(layout%kspacing)
         spacing = two_pi/(real(layout%kmodes(1), wp)*layout%kspacing(1))
      else
         call fatal_error(error, "cartesian-aux needs a grid with Fourier modes")
         return
      end if
      nmax = 2*int(self%lattice_side/spacing/2.0_wp + 1.0e-9_wp)
      n = min(aux_n, nmax)
      if (n < 4) then
         call fatal_error(error, "cartesian-aux: the grid's Fourier modes resolve fewer than 4 cells per axis")
         return
      end if
      if (guess_only) then
         if (.not. auxiliary_guess_fits(grid, n)) return
      end if
      self%aux_n = aux_n
      self%nthreads = max(1, nthreads)
      self%ngrid = grid%ngrid
      self%direct_2to1 = can_use_direct_2to1(layout, grid%w, n, self%nthreads)
      if (self%direct_2to1) then
         box_origin = layout%origin
      else
         call self%deposit%build(grid%xyz, grid%w, n, self%lattice_side, error, self%nthreads)
         if (allocated(error)) then
            error%message = "cartesian-aux: "//error%message
            return
         end if
         box_origin = self%deposit%origin
      end if
      self%fine%nested = coarse_n < aux_n
      call place_level(self%fine%uv3d_aux_level_type, n, self%lattice_side/real(n, wp), box_origin, &
         & self%nthreads, error)
      if (allocated(error)) return
      if (self%fine%nested) then
         call place_level(self%fine%coarse, n/2, 2.0_wp*self%lattice_side/real(n, wp), box_origin, &
            & self%nthreads, error)
         if (allocated(error)) return
      end if
      self%placed = .true.
   end subroutine place_lattices

   !> Bounded OpenMP team size for a cubic auxiliary lattice
   !>
   !> Very small lattices (< 32^3) lose efficiency when spread across large thread teams.
   pure integer function lattice_team_size(n, nthreads) result(nt)
      !> Lattice cells per axis
      integer, intent(in) :: n
      !> Available OpenMP threads
      integer, intent(in) :: nthreads
      if (n < 32) then
         nt = min(max(1, nthreads), 4)
      else
         nt = max(1, nthreads)
      end if
   end function lattice_team_size

   !> Whether a grid is a uniform cubic 2n x 2n x 2n periodic Cartesian box matching the fine lattice
   logical function can_use_direct_2to1(layout, w, n, nthreads) result(ok)
      !> Grid layout
      type(moist_math_grid_layout_type), intent(in) :: layout
      !> Quadrature weights
      real(wp), intent(in) :: w(:)
      !> Fine auxiliary lattice cells per axis
      integer, intent(in) :: n
      !> OpenMP team size
      integer, intent(in) :: nthreads
      real(wp) :: wmin, wmax
      integer :: i, nw
      logical :: all_fin

      ok = .false.
      if (layout%kind /= layout_cartesian) return
      if (.not. allocated(layout%shape) .or. .not. allocated(layout%origin)) return
      if (size(layout%shape) /= 3 .or. size(layout%origin) /= 3) return
      if (any(layout%shape /= 2*n)) return
      if (.not. (layout%spacing > 0.0_wp) .or. .not. ieee_is_finite(layout%spacing)) return
      if (.not. all(ieee_is_finite(layout%origin))) return
      nw = size(w)
      if (int(nw, int64) /= int(2*n, int64)**3) return
      wmin = w(1)
      wmax = w(1)
      all_fin = .true.
      !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. nw >= 32768) &
      !$omp reduction(min:wmin) reduction(max:wmax) reduction(.and.:all_fin)
      do i = 1, nw
         all_fin = all_fin .and. ieee_is_finite(w(i))
         wmin = min(wmin, w(i))
         wmax = max(wmax, w(i))
      end do
      !$omp end parallel do
      if (.not. all_fin .or. .not. (wmin > 0.0_wp)) return
      ok = (wmax - wmin) <= 1.0e-12_wp*wmax
   end function can_use_direct_2to1

   !> A lattice as a Cartesian box grid
   !>
   !> @param[inout] level     lattice
   !> @param[in]    n         cells per axis
   !> @param[in]    spacing   cell size, bohr
   !> @param[in]    origin    box corner, bohr
   !> @param[in]    nthreads  OpenMP team size
   !> @param[out]   error     invalid box
   subroutine place_level(level, n, spacing, origin, nthreads, error)
      !> Lattice
      type(uv3d_aux_level_type), intent(inout) :: level
      !> Cells per axis
      integer, intent(in) :: n
      !> Cell size
      real(wp), intent(in) :: spacing
      !> Box corner
      real(wp), intent(in) :: origin(3)
      !> OpenMP team size
      integer, intent(in) :: nthreads
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      level%n = n
      level%ncell = n**3
      level%nthreads = lattice_team_size(n, nthreads)
      call new_cartesian_box_grid(level%grid, n, spacing, origin, error)
   end subroutine place_level

   !> One lattice operator J x = x - T'(D x), for use outside the preconditioner
   !>
   !> - D starts at zero; `set_derivative` freezes another
   !>
   !> @param[out] level     lattice operator
   !> @param[in]  n         cells per axis
   !> @param[in]  spacing   cell size, bohr
   !> @param[in]  origin    box corner, bohr
   !> @param[in]  source    bulk response at the lattice's k-points
   !> @param[in]  beta      inverse thermal energy, 1/Hartree
   !> @param[in]  nthreads  OpenMP team size
   !> @param[out] error     invalid box, table or transform failure
   subroutine new_uv3d_aux_level(level, n, spacing, origin, source, beta, nthreads, error)
      !> Lattice operator
      type(uv3d_aux_level_type), intent(out) :: level
      !> Cells per axis
      integer, intent(in) :: n
      !> Cell size
      real(wp), intent(in) :: spacing
      !> Box corner
      real(wp), intent(in) :: origin(3)
      !> Response source
      class(uv3d_aux_response_source_type), intent(in) :: source
      !> Inverse thermal energy
      real(wp), intent(in) :: beta
      !> OpenMP team size
      integer, intent(in) :: nthreads
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      type(uv3d_susceptibility_type) :: response

      call place_level(level, n, spacing, origin, nthreads, error)
      if (.not. allocated(error)) call source%tabulate(level%grid, response, error)
      if (.not. allocated(error)) call build_level(level, response, beta, level%nthreads, error)
   end subroutine new_uv3d_aux_level

   !> Freeze a closure derivative on the cells of a lattice
   !>
   !> @param[inout] self   lattice operator
   !> @param[in]    d      derivative (ncell, nv)
   !> @param[out]   error  operator not built or wrong shape
   subroutine level_set_derivative(self, d, error)
      !> Lattice operator
      class(uv3d_aux_level_type), intent(inout) :: self
      !> Derivative
      real(wp), intent(in) :: d(:, :)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      if (.not. allocated(self%d)) then
         call fatal_error(error, "cartesian-aux: the lattice operator is not built")
      else if (size(d, 1) /= self%ncell .or. size(d, 2) /= self%nv) then
         call fatal_error(error, "cartesian-aux: the derivative does not match the lattice")
      else
         self%d = d
         if (allocated(self%d_sp)) call copy_to_sp(self%d, self%d_sp, self%nthreads, self%use_sp)
      end if
   end subroutine level_set_derivative

   !> Response of the solved bulk solvent at the k-points of a lattice
   !>
   !> @param[in]  self      source with a borrowed solvent
   !> @param[in]  grid      lattice
   !> @param[out] response  response table
   !> @param[out] error     no solvent, or the tabulation failed
   subroutine solvent_tabulate(self, grid, response, error)
      !> Source
      class(uv3d_aux_solvent_source_type), intent(in) :: self
      !> Lattice
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Response table
      type(uv3d_susceptibility_type), intent(out) :: response
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      if (.not. associated(self%solvent) .or. .not. allocated(self%mode)) then
         call fatal_error(error, "cartesian-aux: the response source has no solvent")
         return
      end if
      call new_uv3d_susceptibility(response, grid, self%solvent, self%mode, error)
   end subroutine solvent_tabulate

   !> Bind the response tables of the lattices and build their operators
   !>
   !> @param[inout] self      placed preconditioner
   !> @param[in]    fine      response at the fine lattice's k-points
   !> @param[in]    coarse    response at the coarse lattice's k-points (ignored unless nested)
   !> @param[in]    beta      inverse thermal energy, 1/Hartree
   !> @param[in]    max_iter  most Arnoldi steps per lattice solve, at least 1
   !> @param[in]    rtol      residual reduction of the lattice solves, in (0, 1)
   !> @param[in]    use_sp    use single-precision products on both lattices
   !> @param[in]    verify    independently check lattice residuals
   !> @param[out]   error     lattice equation setup, or responses of different solvent sites
   !> @param[in]    ctx       run context for timers, borrowed
   subroutine build_operators(self, fine, coarse, beta, max_iter, rtol, use_sp, verify, error, ctx)
      !> Preconditioner
      type(uv3d_aux_preconditioner_type), intent(inout) :: self
      !> Fine response
      type(uv3d_susceptibility_type), intent(in) :: fine
      !> Coarse response
      type(uv3d_susceptibility_type), intent(in) :: coarse
      !> Inverse thermal energy
      real(wp), intent(in) :: beta
      !> Most Arnoldi steps
      integer, intent(in) :: max_iter
      !> Residual reduction
      real(wp), intent(in) :: rtol
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Run context
      type(moist_context_type), intent(in), target, optional :: ctx
      logical, intent(in) :: use_sp, verify

      self%ctx => null()
      if (present(ctx)) self%ctx => ctx
      if (associated(self%ctx)) call self%ctx%timer%set_category_summary(cat_preconditioner, .true.)
      self%rtol = rtol
      self%nv = fine%nv
      self%fine_stats = uv3d_aux_statistics_type()
      self%fine_stats%direct_2to1 = self%direct_2to1
      self%fine_stats%single_precision = use_sp
      self%fine%verify = verify
      self%fine%coarse%verify = verify
      self%fine%nsolve = 0
      self%fine%niteration = 0
      self%fine%nproduct = 0
      self%fine%nfallback = 0
      call build_level(self%fine%uv3d_aux_level_type, fine, beta, self%fine%nthreads, error, single_prec=use_sp)
      if (allocated(error)) return
      self%fine_response_table = fine
      self%max_iter = max_iter
      call self%solver%setup(self%fine%ncell*self%nv, max_iter, self%fine%nthreads)
      if (self%fine%nested) then
         if (coarse%nv /= self%nv) then
            call fatal_error(error, "cartesian-aux: the lattice responses have different solvent sites")
            return
         end if
         call build_level(self%fine%coarse, coarse, beta, self%fine%coarse%nthreads, error, single_prec=use_sp)
         if (allocated(error)) return
         call self%fine%coarse_solver%setup(self%fine%coarse%ncell*self%nv, max_iter, self%fine%coarse%nthreads)
         self%fine%rtol = coarse_tolerance(rtol, use_sp)
         if (allocated(self%fine%bc)) deallocate (self%fine%bc)
         if (allocated(self%fine%yc)) deallocate (self%fine%yc)
         allocate (self%fine%bc(self%fine%coarse%ncell*self%nv), self%fine%yc(self%fine%coarse%ncell*self%nv))
      end if
      if (allocated(self%b)) deallocate (self%b)
      if (allocated(self%z)) deallocate (self%z)
      if (allocated(self%correction)) deallocate (self%correction)
      allocate (self%b(self%fine%ncell*self%nv), self%z(self%fine%ncell*self%nv))
      if (.not. self%direct_2to1) allocate (self%correction(self%ngrid, self%nv))
      self%has_operators = .true.
   end subroutine build_operators

   !> Relax only the coarse solve while both lattices use FP32 products.
   pure real(wp) function coarse_tolerance(rtol, use_sp) result(tol)
      real(wp), intent(in) :: rtol
      logical, intent(in) :: use_sp

      tol = rtol
      if (use_sp .and. rtol >= 1.0e-5_wp) tol = max(rtol, 0.05_wp)
   end function coarse_tolerance

   !> Set up the equation of one lattice with a zero long-range table
   !>
   !> @param[inout] level     lattice with its grid
   !> @param[in]    response  response at its k-points
   !> @param[in]    beta      inverse thermal energy
   !> @param[in]    nthreads  OpenMP team size
   !> @param[out]   error     invalid table or transform failure
   subroutine build_level(level, response, beta, nthreads, error, single_prec)
      !> Lattice
      type(uv3d_aux_level_type), intent(inout) :: level
      !> Response
      type(uv3d_susceptibility_type), intent(in) :: response
      !> Inverse thermal energy
      real(wp), intent(in) :: beta
      !> OpenMP team size
      integer, intent(in) :: nthreads
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Enable single-precision lattice matvec path
      logical, intent(in), optional :: single_prec
      complex(wp), allocatable :: uk(:, :)
      integer :: a, s, nshell

      level%nv = response%nv
      level%nk = level%grid%npts_k
      level%use_sp = .false.
      if (present(single_prec)) level%use_sp = single_prec
      allocate (uk(level%grid%npts_k, max(1, response%nv)), source=(0.0_wp, 0.0_wp))
      level%equation%nthreads = nthreads
      call level%equation%setup(level%grid, response, uk, beta, error)
      if (allocated(error)) then
         error%message = "cartesian-aux: "//error%message
         return
      end if
      if (allocated(level%d)) deallocate (level%d)
      if (allocated(level%work)) deallocate (level%work)
      if (allocated(level%d_sp)) deallocate (level%d_sp)
      if (allocated(level%r_sp)) deallocate (level%r_sp)
      if (allocated(level%ck_sp)) deallocate (level%ck_sp)
      if (allocated(level%tk_sp)) deallocate (level%tk_sp)
      if (allocated(level%resp_sp)) deallocate (level%resp_sp)
      if (allocated(level%resp_idx)) deallocate (level%resp_idx)
      allocate (level%d(level%ncell, level%nv), source=0.0_wp)
      allocate (level%work(level%ncell, level%nv))
      if (level%use_sp) then
         nshell = size(response%values, 3)
         allocate (level%d_sp(level%ncell, level%nv), source=0.0_c_float)
         allocate (level%r_sp(level%ncell, level%nv))
         allocate (level%ck_sp(level%nk, level%nv), level%tk_sp(level%nk, level%nv))
         allocate (level%resp_sp(level%nv, level%nv, nshell))
         level%resp_sp = real(response%values, c_float)
         do s = 1, nshell
            do a = 1, level%nv
               level%resp_sp(a, a, s) = real(response%values(a, a, s) - 1.0_wp, c_float)
            end do
         end do
         level%resp_idx = response%index
      end if
   end subroutine build_level

   !> Freeze the closure derivative of the current Newton step: D = R c', and its
   !> 2x2x2 block average on the coarse lattice
   !>
   !> @param[inout] self  built preconditioner
   !> @param[in]    dcdt  closure derivative on the molecular points (ngrid, nv)
   subroutine aux_refresh(self, dcdt)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      !> Closure derivative
      real(wp), intent(in) :: dcdt(:, :)
      logical :: use_sp

      if (.not. self%has_operators) return
      if (associated(self%ctx)) call self%ctx%timer%start("Preconditioner", category=cat_preconditioner)
      if (self%direct_2to1) then
         call restrict_trilinear_2to1(self%fine%n, self%nv, dcdt, self%fine%d, self%nthreads)
      else
         call self%deposit%restrict(dcdt, self%fine%d, self%nthreads)
      end if
      ! Restriction can hide a large HNC derivative at a low-weight point.
      ! Keep both lattices in FP64 for this step if any field is out of range.
      use_sp = allocated(self%fine%d_sp)
      if (use_sp) use_sp = all(abs(dcdt) <= sp_derivative_limit)
      if (use_sp) call copy_to_sp(self%fine%d, self%fine%d_sp, self%fine%nthreads, use_sp)
      if (self%fine%nested) then
         call block_average(self%fine%n, self%nv, self%fine%d, self%fine%coarse%d, self%fine%nthreads)
         if (use_sp) call copy_to_sp(self%fine%coarse%d, self%fine%coarse%d_sp, self%fine%coarse%nthreads, use_sp)
      end if
      self%derivative_sp = use_sp
      call update_lattice_precision(self)
      if (associated(self%ctx)) call self%ctx%timer%stop("Preconditioner")
      self%refreshed = .true.
   end subroutine aux_refresh

   !> Choose the lattice precision before either the native or mixed Krylov solve.
   subroutine update_lattice_precision(self)
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      logical :: use_sp

      use_sp = self%derivative_sp
      if (use_sp .and. self%transpose_mode .and. .not. self%direct_2to1) then
         ! R and P have nonnegative rows summing to at most one. Bound
         ! R W^{-1} and W P without forming a potentially overflowing reciprocal.
         associate (w => self%deposit%point_w)
            use_sp = all(w >= 1.0_wp/sp_lattice_limit .and. w <= sp_lattice_limit)
         end associate
      end if
      self%fine%use_sp = use_sp
      self%fine_stats%single_precision = use_sp
      if (self%fine%nested) then
         self%fine%coarse%use_sp = use_sp
         self%fine%rtol = coarse_tolerance(self%rtol, use_sp)
      end if
   end subroutine update_lattice_precision

   !> Lend the preconditioner to a solve; it is ready after the first refresh
   !>
   !> @param[inout] self  preconditioner
   subroutine aux_attach(self)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      self%lent = .true.
      self%refreshed = .false.
   end subroutine aux_attach

   !> End the solve the preconditioner was lent to
   !>
   !> @param[inout] self  preconditioner
   subroutine aux_detach(self)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      if (allocated(self%single)) deallocate (self%single)
      self%lent = .false.
      self%refreshed = .false.
      call self%set_transpose(.false.)
   end subroutine aux_detach

   !> Toggle transpose preconditioning mode across all levels
   !>
   !> @param[inout] self  preconditioner
   !> @param[in]    flag  true for J^T, false for primal J
   subroutine aux_set_transpose(self, flag)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      !> Transpose flag
      logical, intent(in) :: flag
      ! The cached transfers include the quadrature factors for this direction.
      if (self%transpose_mode .eqv. flag) return
      if (allocated(self%single)) deallocate (self%single)
      self%transpose_mode = flag
      self%fine%transpose_mode = flag
      self%fine%coarse%transpose_mode = flag
      if (self%refreshed) call update_lattice_precision(self)
   end subroutine aux_set_transpose

   !> Copy the fine Cartesian lattice grid
   !>
   !> @param[in]  self  built preconditioner
   !> @param[out] grid  fine lattice grid
   subroutine aux_get_fine_grid(self, grid)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Fine lattice grid
      type(moist_math_grid_3d_cartesian_type), intent(out) :: grid
      grid = self%fine%grid
   end subroutine aux_get_fine_grid

   !> Copy the bulk response tabulated on the fine lattice
   !>
   !> @param[in]  self      built preconditioner
   !> @param[out] response  fine lattice response table
   subroutine aux_get_fine_response(self, response)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Fine lattice response table
      type(uv3d_susceptibility_type), intent(out) :: response
      response = self%fine_response_table
   end subroutine aux_get_fine_response

   !> Interpolate a fine-lattice field onto the molecular grid points
   !>
   !> @param[in]  self  built preconditioner
   !> @param[in]  fc    fine-lattice field (ncell, nv)
   !> @param[out] fm    molecular field (ngrid, nv)
   subroutine aux_interpolate_field(self, fc, fm)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Fine-lattice field
      real(wp), intent(in) :: fc(:, :)
      !> Molecular field
      real(wp), intent(out) :: fm(:, :)
      if (self%direct_2to1) then
         call interpolate_trilinear_2to1(self%fine%n, size(fc, 2), fc, fm, .false., self%nthreads)
      else
         call self%deposit%interpolate(fc, fm, self%nthreads)
      end if
   end subroutine aux_interpolate_field

   !> Whether the operators are built
   !>
   !> @param[in] self  preconditioner
   pure logical function aux_built(self)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      aux_built = self%has_operators
   end function aux_built

   !> Whether the preconditioner was built for a solve with these points and sites
   !>
   !> - A guard against lending it to another problem; a stale lattice would only make the
   !>   preconditioner weaker, the molecular solve stays the same
   !>
   !> @param[in]  self   preconditioner
   !> @param[in]  ngrid  points of the solve
   !> @param[in]  nv     solvent sites of the solve
   !> @param[out] error  not built, or built for other points or sites
   subroutine aux_check(self, ngrid, nv, error)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Points
      integer, intent(in) :: ngrid
      !> Solvent sites
      integer, intent(in) :: nv
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      if (.not. self%has_operators) then
         call fatal_error(error, "cartesian-aux: the preconditioner is not built")
      else if (self%ngrid /= ngrid .or. self%nv /= nv) then
         call fatal_error(error, "cartesian-aux: the preconditioner was built for other points or solvent sites")
      end if
   end subroutine aux_check

   !> Whether the preconditioner is lent to a solve
   !>
   !> @param[in] self  preconditioner
   pure logical function aux_attached(self)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      aux_attached = self%lent
   end function aux_attached

   !> Whether the coarse lattice is used
   !>
   !> @param[in] self  preconditioner
   pure logical function aux_nested(self)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      aux_nested = self%placed .and. self%fine%nested
   end function aux_nested

   !> Cells per axis of the fine (1) or coarse (2) lattice; 0 when it is not placed
   !>
   !> @param[in] self   preconditioner
   !> @param[in] level  1 fine, 2 coarse
   pure integer function aux_lattice_size(self, level) result(n)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Lattice
      integer, intent(in) :: level
      n = 0
      if (.not. self%placed) return
      if (level == 1) n = self%fine%n
      if (level == 2 .and. self%fine%nested) n = self%fine%coarse%n
   end function aux_lattice_size

   !> Lattice side, bohr; 0 before the lattices are placed
   !>
   !> @param[in] self  preconditioner
   pure real(wp) function aux_side(self)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      aux_side = 0.0_wp
      if (self%placed) aux_side = self%lattice_side
   end function aux_side

   !> Work since the build
   !>
   !> @param[in] self  preconditioner
   function aux_statistics(self) result(stats)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Work
      type(uv3d_aux_statistics_type) :: stats
      stats = self%fine_stats
      stats%nsolve(2) = self%fine%nsolve
      stats%niteration(2) = self%fine%niteration
      stats%nproduct(2) = self%fine%nproduct
      stats%nfallback(2) = self%fine%nfallback
   end function aux_statistics

   !> Whether the operators are built and hold this Newton step's derivative
   !>
   !> @param[in] self  preconditioner
   !> @param[in] rmse  previous residual RMS, unused
   logical function aux_ready(self, rmse) result(usable)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Previous residual RMS
      real(wp), intent(in) :: rmse
      usable = self%has_operators .and. self%refreshed
   end function aux_ready

   !> The action depends on the vector through the bounded inner solves
   !>
   !> @param[in] self  preconditioner
   pure logical function aux_flexible(self) result(flexible)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      flexible = .true.
   end function aux_flexible

   !> Name and lattice sizes for the solver notes
   !>
   !> @param[in] self  preconditioner
   !> @param[in] rmse  previous residual RMS, unused
   function aux_describe(self, rmse) result(text)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(in) :: self
      !> Previous residual RMS
      real(wp), intent(in) :: rmse
      !> Status text
      character(len=:), allocatable :: text
      character(len=32) :: sizes

      if (.not. self%has_operators) then
         text = "cartesian-aux, not built"
         return
      end if
      if (self%fine%nested) then
         write (sizes, "(i0,'^3/',i0,'^3')") self%fine%n, self%fine%coarse%n
      else
         write (sizes, "(i0,'^3')") self%fine%n
      end if
      text = "cartesian-aux "//trim(sizes)
      text = text//merge(", single", ", double", self%fine%use_sp)
      if (self%fine%verify) text = text//", verified"
      if (self%fine%nested .and. self%fine%rtol > self%rtol) then
         write (sizes, "(es10.3)") self%fine%rtol
         text = text//", coarse rtol "//trim(adjustl(sizes))
      end if
      if (self%fine%n < self%aux_n) text = text//", capped at the grid's Fourier modes"
      if (.not. self%refreshed) text = text//", waiting for a linearization"
   end function aux_describe

   !> M^{-1} v = v + P(z - R v), z ~ J^{-1} R v; v unchanged when the lattice solve fails
   !>
   !> @param[inout] self   preconditioner and its scratch
   !> @param[inout] vflat  molecular Krylov vector, i + (site - 1)*ngrid
   subroutine aux_apply(self, vflat)
      !> Preconditioner
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      !> Flat Krylov vector
      real(wp), contiguous, target, intent(inout) :: vflat(:)
      real(wp), pointer :: v(:, :)
      type(bounded_gmres_result_type) :: result

      if (.not. (self%has_operators .and. self%refreshed)) return
      if (size(vflat) /= self%ngrid*self%nv) return
      if (associated(self%ctx)) call self%ctx%timer%start("Preconditioner", category=cat_preconditioner)
      v(1:self%ngrid, 1:self%nv) => vflat
      if (self%direct_2to1) then
         call restrict_trilinear_2to1(self%fine%n, self%nv, v, self%b, self%nthreads)
      else if (self%transpose_mode) then
         call restrict_unweighted_into(self%deposit, v, self%b, self%fine%ncell, self%nv, self%nthreads)
      else
         call restrict_into(self%deposit, v, self%b, self%fine%ncell, self%nv, self%nthreads)
      end if
      ! Double precision GMRES already has the initial residual for verification.
      call self%solver%solve(self%fine, self%b, self%z, self%rtol, result, &
         & verify=self%fine%verify .and. .not. self%fine%use_sp)
      if (self%fine%verify .and. self%fine%use_sp) call verify_lattice(self%fine, self%b, self%z, result)
      self%fine_stats%napply = self%fine_stats%napply + 1
      self%fine_stats%nsolve(1) = self%fine_stats%nsolve(1) + 1
      self%fine_stats%niteration(1) = self%fine_stats%niteration(1) + result%iterations
      self%fine_stats%nproduct(1) = self%fine_stats%nproduct(1) + result%nmatvec
      if (result%accepted) then
         call diff_vec(self%z, self%b, self%fine%nthreads)
         if (self%direct_2to1) then
            call interpolate_trilinear_2to1(self%fine%n, self%nv, self%z, v, .true., self%nthreads)
         else if (self%transpose_mode) then
            call interpolate_weighted_from(self%deposit, self%z, self%correction, self%fine%ncell, self%nv, self%nthreads)
            call add_field(v, self%correction, self%nthreads)
         else
            call interpolate_from(self%deposit, self%z, self%correction, self%fine%ncell, self%nv, self%nthreads)
            call add_field(v, self%correction, self%nthreads)
         end if
      else
         self%fine_stats%nfallback(1) = self%fine_stats%nfallback(1) + 1
      end if
      if (associated(self%ctx)) call self%ctx%timer%stop("Preconditioner")
   end subroutine aux_apply

   !> Before refresh, report the configured capability. Once refreshed,
   !> also require the derivative and active transfers to be safe in FP32.
   pure logical function aux_can_apply_sp(self) result(usable)
      class(uv3d_aux_preconditioner_type), intent(in) :: self

      usable = self%has_operators .and. allocated(self%fine%d_sp) .and. .not. self%fine%verify .and. .not. self%direct_2to1
      if (self%refreshed) usable = usable .and. self%fine%use_sp
   end function aux_can_apply_sp

   !> Allocate a bounded solve with the same dimensions and step limit as its double counterpart
   subroutine setup_workspace_sp(work, level, max_iter, stat)
      type(lattice_workspace_sp_type), intent(out) :: work
      class(uv3d_aux_level_type), intent(in) :: level
      integer, intent(in) :: max_iter
      integer, intent(out) :: stat
      integer :: n

      n = level%ncell*level%nv
      allocate (work%b(n), stat=stat)
      if (stat == 0) allocate (work%z(n), stat=stat)
      if (stat == 0) call work%solver%setup(n, max_iter, level%nthreads, stat)
   end subroutine setup_workspace_sp

   !> Cache the transfers for one solve. Fold W into the transpose transfers before rounding.
   subroutine setup_transfers_sp(self, stat)
      class(uv3d_aux_preconditioner_type), intent(inout) :: self
      integer, intent(out) :: stat
      integer :: e, i

      associate (w => self%single, d => self%deposit)
         allocate (w%share(size(d%share)), stat=stat)
         if (stat == 0) allocate (w%weight(size(d%weight, 1), self%ngrid), stat=stat)
         if (stat /= 0) return
         if (.not. self%transpose_mode) then
            w%share(:) = real(d%share, c_float)
            w%weight(:, :) = real(d%weight, c_float)
            return
         end if
         ! update_lattice_precision has already checked W and its inverse.
         !$omp parallel do schedule(static) num_threads(self%nthreads) private(i)
         do e = 1, size(d%share)
            i = d%point(e)
            w%share(e) = real(d%share(e)/d%point_w(i), c_float)
         end do
         !$omp end parallel do
         !$omp parallel do schedule(static) num_threads(self%nthreads)
         do i = 1, self%ngrid
            w%weight(:, i) = real(d%weight(:, i)*d%point_w(i), c_float)
         end do
         !$omp end parallel do
      end associate
   end subroutine setup_transfers_sp

   !> Apply the forward or quadrature-weighted transpose preconditioner in single precision.
   !> On failure the caller discards the correction and retries with the regular solver.
   subroutine aux_apply_sp(self, x, y, ok)
      class(uv3d_aux_preconditioner_type), target, intent(inout) :: self
      real(c_float), contiguous, intent(in) :: x(:)
      real(c_float), contiguous, intent(out) :: y(:)
      logical, intent(out) :: ok
      type(lattice_operator_sp_type) :: op
      type(bounded_gmres_sp_result_type) :: result
      integer :: ng, nc, nv, i, j, k, e, c, stat
      integer(int64) :: failures
      real(c_float) :: acc(self%nv)

      ok = .false.
      if (.not. self%can_apply_sp() .or. .not. self%refreshed) return
      ng = self%ngrid
      nc = self%fine%ncell
      nv = self%nv
      if (size(x) /= ng*nv .or. size(y) /= size(x)) return
      if (associated(self%ctx)) call self%ctx%timer%start("Preconditioner", category=cat_preconditioner)
      if (.not. allocated(self%single)) then
         allocate (self%single, stat=stat)
         if (stat == 0) call setup_workspace_sp(self%single%fine, self%fine, self%max_iter, stat)
         if (stat == 0 .and. self%fine%nested) then
            call setup_workspace_sp(self%single%coarse, self%fine%coarse, self%max_iter, stat)
         end if
         if (stat == 0) call setup_transfers_sp(self, stat)
         if (stat /= 0) then
            if (allocated(self%single)) deallocate (self%single)
            if (associated(self%ctx)) call self%ctx%timer%stop("Preconditioner")
            return
         end if
      end if

      associate (w => self%single, d => self%deposit)
         ! Deposit all sites together in the same point order as the double action.
         !$omp parallel do schedule(static, 64) num_threads(self%nthreads) private(acc, e, j, c)
         do i = 1, nc
            acc = 0.0_c_float
            do e = d%offset(i), d%offset(i + 1) - 1
               j = d%point(e)
               do c = 1, nv
                  acc(c) = acc(c) + w%share(e)*x(j + (c - 1)*ng)
               end do
            end do
            do c = 1, nv
               w%fine%b(i + (c - 1)*nc) = acc(c)
            end do
         end do
         !$omp end parallel do

         op%level => self%fine
         if (self%fine%nested) op%coarse => self%single%coarse
         failures = self%fine%nfallback
         call w%fine%solver%solve(op, w%fine%b, w%fine%z, real(self%rtol, c_float), result, verify=.false.)
         self%fine_stats%napply = self%fine_stats%napply + 1
         self%fine_stats%nsolve(1) = self%fine_stats%nsolve(1) + 1
         self%fine_stats%niteration(1) = self%fine_stats%niteration(1) + result%iterations
         self%fine_stats%nproduct(1) = self%fine_stats%nproduct(1) + result%nmatvec
         ok = result%accepted .and. self%fine%nfallback == failures
         if (ok) then
            !$omp parallel do schedule(static) num_threads(self%fine%nthreads)
            do i = 1, nc*nv
               w%fine%z(i) = w%fine%z(i) - w%fine%b(i)
            end do
            !$omp end parallel do

            ! Add the interpolation directly to x, avoiding a molecular-sized temporary.
            !$omp parallel do schedule(static) num_threads(self%nthreads) private(acc, k, j, c)
            do i = 1, ng
               acc = 0.0_c_float
               do k = 1, 8
                  j = d%corner(k, i)
                  do c = 1, nv
                     acc(c) = acc(c) + w%weight(k, i)*w%fine%z(j + (c - 1)*nc)
                  end do
               end do
               do c = 1, nv
                  y(i + (c - 1)*ng) = x(i + (c - 1)*ng) + acc(c)
               end do
            end do
            !$omp end parallel do
         else
            self%fine_stats%nfallback(1) = self%fine_stats%nfallback(1) + 1
         end if
      end associate
      if (associated(self%ctx)) call self%ctx%timer%stop("Preconditioner")
   end subroutine aux_apply_sp

   !> Apply I - T' D or I - D T'^T on a single-precision lattice basis.
   subroutine level_matvec_sp(self, x, y, ok)
      class(lattice_operator_sp_type), intent(inout) :: self
      real(c_float), contiguous, intent(in) :: x(:)
      real(c_float), contiguous, intent(out) :: y(:)
      logical, intent(out) :: ok
      integer :: i, s, n

      associate (level => self%level)
         n = level%ncell
         !$omp parallel do collapse(2) schedule(static) num_threads(level%nthreads)
         do s = 1, level%nv
            do i = 1, n
               level%r_sp(i, s) = x(i + (s - 1)*n)
               if (.not. level%transpose_mode) level%r_sp(i, s) = level%d_sp(i, s)*level%r_sp(i, s)
            end do
         end do
         !$omp end parallel do
         call lattice_response_sp(level, ok)
         if (.not. ok) return
         !$omp parallel do collapse(2) schedule(static) num_threads(level%nthreads)
         do s = 1, level%nv
            do i = 1, n
               if (level%transpose_mode) level%r_sp(i, s) = level%d_sp(i, s)*level%r_sp(i, s)
               y(i + (s - 1)*n) = x(i + (s - 1)*n) - level%r_sp(i, s)
            end do
         end do
         !$omp end parallel do
      end associate
   end subroutine level_matvec_sp

   !> Identity on the last lattice. On the fine lattice add the nested coarse correction.
   recursive subroutine level_precondition_sp(self, q, z, ok)
      class(lattice_operator_sp_type), intent(inout) :: self
      real(c_float), contiguous, intent(in) :: q(:)
      real(c_float), contiguous, intent(out) :: z(:)
      logical, intent(out) :: ok
      type(lattice_operator_sp_type) :: op
      type(bounded_gmres_sp_result_type) :: result
      integer :: i, nt

      ok = .true.
      nt = self%level%nthreads
      !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. size(q) >= 32768)
      do i = 1, size(q)
         z(i) = q(i)
      end do
      !$omp end parallel do
      if (.not. associated(self%coarse)) return
      select type (level => self%level)
      type is (uv3d_aux_fine_level_type)
         op%level => level%coarse
         associate (work => self%coarse)
            call block_average_sp(level%n, level%nv, q, work%b, nt)
            call work%solver%solve(op, work%b, work%z, real(level%rtol, c_float), result, verify=.false.)
            level%nsolve = level%nsolve + 1
            level%niteration = level%niteration + result%iterations
            level%nproduct = level%nproduct + result%nmatvec
            ok = result%accepted
            if (.not. ok) then
               level%nfallback = level%nfallback + 1
               return
            end if
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1 .and. size(work%b) >= 32768)
            do i = 1, size(work%b)
               work%z(i) = work%z(i) - work%b(i)
            end do
            !$omp end parallel do
            call inject_add_sp(level%n, level%nv, work%z, z, nt)
         end associate
      end select
   end subroutine level_precondition_sp

   !> Single-precision restriction over disjoint 2x2x2 fine blocks
   subroutine block_average_sp(n, nv, fine, coarse, nt)
      integer, intent(in) :: n, nv, nt
      real(c_float), intent(in) :: fine(n, n, n, nv)
      real(c_float), intent(out) :: coarse(n/2, n/2, n/2, nv)
      integer :: i, j, k, s

      !$omp parallel do collapse(2) schedule(static) num_threads(nt) if(nt > 1 .and. n >= 32) private(i, j)
      do s = 1, nv
         do k = 1, n/2
            do j = 1, n/2
               do i = 1, n/2
                  coarse(i, j, k, s) = 0.125_c_float*sum(fine(2*i - 1:2*i, 2*j - 1:2*j, 2*k - 1:2*k, s))
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine block_average_sp

   !> Add the single-precision coarse correction to each member of its fine block
   subroutine inject_add_sp(n, nv, coarse, fine, nt)
      integer, intent(in) :: n, nv, nt
      real(c_float), intent(in) :: coarse(n/2, n/2, n/2, nv)
      real(c_float), intent(inout) :: fine(n, n, n, nv)
      integer :: i, j, k, s

      !$omp parallel do collapse(2) schedule(static) num_threads(nt) if(nt > 1 .and. n >= 32) private(i, j)
      do s = 1, nv
         do k = 1, n
            do j = 1, n
               do i = 1, n
                  fine(i, j, k, s) = fine(i, j, k, s) + coarse((i + 1)/2, (j + 1)/2, (k + 1)/2, s)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine inject_add_sp

   !> Unweighted R(W^{-1} v) of molecular columns into a flat lattice vector
   subroutine restrict_unweighted_into(deposit, v, b, ncell, nv, nthreads)
      type(grid_deposit_type), intent(in) :: deposit
      real(wp), intent(in) :: v(:, :)
      integer, intent(in) :: ncell, nv
      real(wp), intent(out) :: b(ncell, nv)
      integer, intent(in) :: nthreads
      call deposit%restrict_unweighted(v, b, nthreads)
   end subroutine restrict_unweighted_into

   !> Quadrature-weighted W P of a flat lattice vector into molecular columns
   subroutine interpolate_weighted_from(deposit, z, v, ncell, nv, nthreads)
      type(grid_deposit_type), intent(in) :: deposit
      integer, intent(in) :: ncell, nv
      real(wp), intent(in) :: z(ncell, nv)
      real(wp), intent(out) :: v(:, :)
      integer, intent(in) :: nthreads
      call deposit%interpolate_weighted(z, v, nthreads)
   end subroutine interpolate_weighted_from

   !> R of molecular columns into a flat lattice vector
   !>
   !> @param[in]  deposit   transfers
   !> @param[in]  v         molecular columns (ngrid, nv)
   !> @param[out] b         lattice columns (ncell, nv)
   !> @param[in]  ncell     cells per lattice
   !> @param[in]  nv        solvent sites
   !> @param[in]  nthreads  OpenMP team size
   subroutine restrict_into(deposit, v, b, ncell, nv, nthreads)
      !> Transfers
      type(grid_deposit_type), intent(in) :: deposit
      !> Molecular columns (ngrid, nv)
      real(wp), intent(in) :: v(:, :)
      !> Cells per lattice and solvent sites
      integer, intent(in) :: ncell, nv
      !> Lattice columns
      real(wp), intent(out) :: b(ncell, nv)
      !> OpenMP team size
      integer, intent(in) :: nthreads
      call deposit%restrict(v, b, nthreads)
   end subroutine restrict_into

   !> P of a flat lattice vector into molecular columns
   !>
   !> @param[in]  deposit   transfers
   !> @param[in]  z         lattice columns (ncell, nv)
   !> @param[out] v         molecular columns (ngrid, nv)
   !> @param[in]  ncell     cells per lattice
   !> @param[in]  nv        solvent sites
   !> @param[in]  nthreads  OpenMP team size
   subroutine interpolate_from(deposit, z, v, ncell, nv, nthreads)
      !> Transfers
      type(grid_deposit_type), intent(in) :: deposit
      !> Cells per lattice and solvent sites
      integer, intent(in) :: ncell, nv
      !> Lattice columns
      real(wp), intent(in) :: z(ncell, nv)
      !> Molecular columns (ngrid, nv)
      real(wp), intent(out) :: v(:, :)
      !> OpenMP team size
      integer, intent(in) :: nthreads
      call deposit%interpolate(z, v, nthreads)
   end subroutine interpolate_from

   !> J x = x - T'(D x) on one lattice
   !>
   !> @param[inout] self  lattice and its scratch
   !> @param[in]    x     flat lattice vector, cell + (site - 1)*ncell
   !> @param[out]   y     product
   !> @param[out]   ok    false when the transform failed
   subroutine level_matvec(self, x, y, ok)
      !> Lattice
      class(uv3d_aux_level_type), intent(inout) :: self
      !> Vector
      real(wp), contiguous, intent(in) :: x(:)
      !> Product
      real(wp), contiguous, intent(out) :: y(:)
      !> Whether the product was formed
      logical, intent(out) :: ok
      if (self%use_sp) then
         call lattice_jacobian_sp(self, x, y, self%ncell, self%nv, ok)
      else
         call lattice_jacobian(self, x, y, self%ncell, self%nv, ok)
      end if
   end subroutine level_matvec

   !> Reject corrections that increase the true residual relative to the identity.
   !> Use the full operator for both products even when Arnoldi used single precision.
   subroutine verify_lattice(level, b, x, result)
      class(uv3d_aux_level_type), intent(inout) :: level
      real(wp), contiguous, intent(in) :: b(:), x(:)
      type(bounded_gmres_result_type), intent(inout) :: result
      real(wp), allocatable :: r(:)
      real(wp) :: initial, final
      logical :: ok

      if (.not. result%accepted .or. result%iterations == 0) return
      result%accepted = .false.
      allocate (r(size(b)))
      call lattice_jacobian(level, b, r, level%ncell, level%nv, ok)
      result%nmatvec = result%nmatvec + 1
      if (.not. ok) return
      r = b - r
      initial = sqrt(blocked_dot(r, r, level%nthreads))
      if (.not. ieee_is_finite(initial)) return
      call lattice_jacobian(level, x, r, level%ncell, level%nv, ok)
      result%nmatvec = result%nmatvec + 1
      if (.not. ok) return
      r = b - r
      final = sqrt(blocked_dot(r, r, level%nthreads))
      result%accepted = ieee_is_finite(final) .and. final <= (1.0_wp + 1.0e-10_wp)*initial
   end subroutine verify_lattice

   !> J x = x - T'(D x) on lattice columns
   !>
   !> @param[inout] level  lattice and its scratch
   !> @param[in]    x      vector (ncell, nv)
   !> @param[out]   y      product (ncell, nv)
   !> @param[in]    ncell  cells
   !> @param[in]    nv     columns
   !> @param[out]   ok     false when the transform failed
   subroutine lattice_jacobian(level, x, y, ncell, nv, ok)
      !> Lattice
      type(uv3d_aux_level_type), intent(inout) :: level
      !> Cells and columns
      integer, intent(in) :: ncell, nv
      !> Vector
      real(wp), intent(in) :: x(ncell, nv)
      !> Product
      real(wp), intent(out), target :: y(ncell, nv)
      !> Whether the product was formed
      logical, intent(out) :: ok
      type(error_type), allocatable :: error
      integer :: i, s

      if (level%transpose_mode) then
         call level%equation%adjoint(x, level%work, error)
         ok = .not. allocated(error)
         if (.not. ok) return
         do s = 1, nv
            !$omp parallel do schedule(static) num_threads(level%nthreads) if(level%nthreads > 1)
            do i = 1, ncell
               y(i, s) = x(i, s) - level%d(i, s)*level%work(i, s)
            end do
            !$omp end parallel do
         end do
      else
         do s = 1, nv
            !$omp parallel do schedule(static) num_threads(level%nthreads) if(level%nthreads > 1)
            do i = 1, ncell
               level%work(i, s) = level%d(i, s)*x(i, s)
            end do
            !$omp end parallel do
         end do
         call level%equation%jvp(level%work, y, error)
         ok = .not. allocated(error)
         if (.not. ok) return
         do s = 1, nv
            !$omp parallel do schedule(static) num_threads(level%nthreads) if(level%nthreads > 1)
            do i = 1, ncell
               y(i, s) = x(i, s) - y(i, s)
            end do
            !$omp end parallel do
         end do
      end if
   end subroutine lattice_jacobian

   !> Coarse correction B(q) = q + P_2(y - R_2 q), y ~ J_coarse^{-1} R_2 q; q without nesting
   !>
   !> @param[inout] self  fine lattice with the coarse one
   !> @param[in]    q     flat fine vector
   !> @param[out]   z     preconditioned vector
   !> @param[out]   ok    always true; a failed coarse solve gives z = q
   subroutine fine_precondition(self, q, z, ok)
      !> Fine lattice
      class(uv3d_aux_fine_level_type), intent(inout) :: self
      !> Vector
      real(wp), contiguous, intent(in) :: q(:)
      !> Preconditioned vector
      real(wp), contiguous, intent(out) :: z(:)
      !> Whether z was formed
      logical, intent(out) :: ok
      type(bounded_gmres_result_type) :: result

      ok = .true.
      call copy_vec(q, z, self%nthreads)
      if (.not. self%nested) return
      call block_average(self%n, self%nv, q, self%bc, self%nthreads)
      call self%coarse_solver%solve(self%coarse, self%bc, self%yc, self%rtol, result, &
         & verify=self%coarse%verify .and. .not. self%coarse%use_sp)
      if (self%coarse%verify .and. self%coarse%use_sp) call verify_lattice(self%coarse, self%bc, self%yc, result)
      self%nsolve = self%nsolve + 1
      self%niteration = self%niteration + result%iterations
      self%nproduct = self%nproduct + result%nmatvec
      if (.not. result%accepted) then
         self%nfallback = self%nfallback + 1
         return
      end if
      call diff_vec(self%yc, self%bc, self%nthreads)
      call inject_add(self%n, self%nv, self%yc, z, self%nthreads)
   end subroutine fine_precondition

   !> Average over 2x2x2 blocks: coarse(I) = mean of fine cells (2I-1 .. 2I) per axis
   !>
   !> @param[in]  n         fine cells per axis, even
   !> @param[in]  nv        columns
   !> @param[in]  fine      fine values, x fastest, column after column ((n^3)*nv)
   !> @param[out] coarse    coarse values (((n/2)^3)*nv)
   !> @param[in]  nthreads  OpenMP team size
   subroutine block_average(n, nv, fine, coarse, nthreads)
      !> Fine cells per axis
      integer, intent(in) :: n
      !> Columns
      integer, intent(in) :: nv
      !> Fine values
      real(wp), intent(in) :: fine(n, n, n, nv)
      !> Coarse values
      real(wp), intent(out) :: coarse(n/2, n/2, n/2, nv)
      !> OpenMP team size
      integer, intent(in) :: nthreads
      integer :: i, j, k, s

      do s = 1, nv
         !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. n >= 32) private(i, j)
         do k = 1, n/2
            do j = 1, n/2
               do i = 1, n/2
                  coarse(i, j, k, s) = 0.125_wp*sum(fine(2*i - 1:2*i, 2*j - 1:2*j, 2*k - 1:2*k, s))
               end do
            end do
         end do
         !$omp end parallel do
      end do
   end subroutine block_average

   !> Add the coarse values to every fine cell of their block (injection)
   !>
   !> @param[in]    n         fine cells per axis, even
   !> @param[in]    nv        columns
   !> @param[in]    coarse    coarse values (((n/2)^3)*nv)
   !> @param[inout] fine      fine values ((n^3)*nv)
   !> @param[in]    nthreads  OpenMP team size
   subroutine inject_add(n, nv, coarse, fine, nthreads)
      !> Fine cells per axis
      integer, intent(in) :: n
      !> Columns
      integer, intent(in) :: nv
      !> Coarse values
      real(wp), intent(in) :: coarse(n/2, n/2, n/2, nv)
      !> Fine values
      real(wp), intent(inout) :: fine(n, n, n, nv)
      !> OpenMP team size
      integer, intent(in) :: nthreads
      integer :: i, j, k, s

      do s = 1, nv
         !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. n >= 32) private(i, j)
         do k = 1, n
            do j = 1, n
               do i = 1, n
                  fine(i, j, k, s) = fine(i, j, k, s) + coarse((i + 1)/2, (j + 1)/2, (k + 1)/2, s)
               end do
            end do
         end do
         !$omp end parallel do
      end do
   end subroutine inject_add

   !> Cast the restricted derivative without overflowing on a finite FP64 value.
   !> The caller uses the FP64 operator when the copy is incomplete.
   subroutine copy_to_sp(src, dst, nthreads, ok)
      real(wp), intent(in) :: src(:, :)
      real(c_float), intent(out) :: dst(:, :)
      integer, intent(in) :: nthreads
      logical, intent(out) :: ok
      integer :: i, s

      ok = .true.
      do s = 1, size(src, 2)
         !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. size(src, 1) >= 32768) reduction(.and.:ok)
         do i = 1, size(src, 1)
            if (abs(src(i, s)) <= sp_derivative_limit) then
               dst(i, s) = real(src(i, s), c_float)
            else
               ok = .false.
            end if
         end do
         !$omp end parallel do
         if (.not. ok) return
      end do
   end subroutine copy_to_sp

   !> Matrix-free periodic trilinear restriction from a 2n^3 Cartesian cube to n^3
   !>
   !> Algebraically identical to normalized trilinear deposition on uniform cell weights.
   subroutine restrict_trilinear_2to1(n, nv, fine, coarse, nthreads)
      !> Coarse cells per axis (fine has 2*n per axis)
      integer, intent(in) :: n
      !> Columns
      integer, intent(in) :: nv
      !> Fine Cartesian field (2n, 2n, 2n, nv)
      real(wp), intent(in) :: fine(2*n, 2*n, 2*n, nv)
      !> Coarse lattice field (n, n, n, nv)
      real(wp), intent(out) :: coarse(n, n, n, nv)
      !> OpenMP team size
      integer, intent(in) :: nthreads
      integer :: k, s

      do s = 1, nv
         !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. n >= 16)
         do k = 1, n
            call restrict_slice_2to1(n, k, fine(:, :, :, s), coarse(:, :, k, s))
         end do
         !$omp end parallel do
      end do
   end subroutine restrict_trilinear_2to1

   !> Restrict one coarse z-slice k from four periodic fine z-slices
   subroutine restrict_slice_2to1(n, k, fine, out_slice)
      !> Coarse cells per axis and coarse z index
      integer, intent(in) :: n, k
      !> Fine 3D field (2n, 2n, 2n)
      real(wp), intent(in) :: fine(2*n, 2*n, 2*n)
      !> Coarse z-slice (n, n)
      real(wp), intent(out) :: out_slice(n, n)
      real(wp) :: frow(2*n), slab(n, 2*n)
      integer :: k0, k1, k2, k3, j0, j1, j2, j3, i, j, ic, jc

      k0 = merge(2*n, 2*k - 2, k == 1)
      k1 = 2*k - 1
      k2 = 2*k
      k3 = merge(1, 2*k + 1, k == n)
      do j = 1, 2*n
         do i = 1, 2*n
            frow(i) = 0.125_wp*fine(i, j, k0) + 0.375_wp*fine(i, j, k1) &
               & + 0.375_wp*fine(i, j, k2) + 0.125_wp*fine(i, j, k3)
         end do
         slab(1, j) = 0.125_wp*frow(2*n) + 0.375_wp*frow(1) + 0.375_wp*frow(2) + 0.125_wp*frow(3)
         do ic = 2, n - 1
            slab(ic, j) = 0.125_wp*frow(2*ic - 2) + 0.375_wp*frow(2*ic - 1) &
               & + 0.375_wp*frow(2*ic) + 0.125_wp*frow(2*ic + 1)
         end do
         slab(n, j) = 0.125_wp*frow(2*n - 2) + 0.375_wp*frow(2*n - 1) &
            & + 0.375_wp*frow(2*n) + 0.125_wp*frow(1)
      end do
      do jc = 1, n
         j0 = merge(2*n, 2*jc - 2, jc == 1)
         j1 = 2*jc - 1
         j2 = 2*jc
         j3 = merge(1, 2*jc + 1, jc == n)
         do ic = 1, n
            out_slice(ic, jc) = 0.125_wp*slab(ic, j0) + 0.375_wp*slab(ic, j1) &
               & + 0.375_wp*slab(ic, j2) + 0.125_wp*slab(ic, j3)
         end do
      end do
   end subroutine restrict_slice_2to1

   !> Matrix-free periodic trilinear interpolation from n^3 to a 2n^3 Cartesian cube
   subroutine interpolate_trilinear_2to1(n, nv, coarse, fine, add_to, nthreads)
      !> Coarse cells per axis
      integer, intent(in) :: n
      !> Columns
      integer, intent(in) :: nv
      !> Coarse lattice field (n, n, n, nv)
      real(wp), intent(in) :: coarse(n, n, n, nv)
      !> Fine Cartesian field (2n, 2n, 2n, nv)
      real(wp), intent(inout) :: fine(2*n, 2*n, 2*n, nv)
      !> Add to fine when true, overwrite when false
      logical, intent(in) :: add_to
      !> OpenMP team size
      integer, intent(in) :: nthreads
      integer :: k, s

      do s = 1, nv
         !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. n >= 16)
         do k = 1, 2*n
            call interpolate_slice_2to1(n, k, coarse(:, :, :, s), fine(:, :, k, s), add_to)
         end do
         !$omp end parallel do
      end do
   end subroutine interpolate_trilinear_2to1

   !> Interpolate one fine z-slice k from two periodic coarse z-slices
   subroutine interpolate_slice_2to1(n, k, coarse, out_slice, add_to)
      !> Coarse cells per axis and fine z index
      integer, intent(in) :: n, k
      !> Coarse 3D field (n, n, n)
      real(wp), intent(in) :: coarse(n, n, n)
      !> Fine z-slice (2n, 2n)
      real(wp), intent(inout) :: out_slice(2*n, 2*n)
      !> Add to out_slice when true, overwrite when false
      logical, intent(in) :: add_to
      real(wp) :: crow(n), cx(2*n, n), wz0, wz1
      integer :: kc, k0, k1, ic, jc, jp, jn, i

      kc = (k + 1)/2
      if (mod(k, 2) == 1) then
         k0 = merge(n, kc - 1, kc == 1)
         k1 = kc
         wz0 = 0.25_wp
         wz1 = 0.75_wp
      else
         k0 = kc
         k1 = merge(1, kc + 1, kc == n)
         wz0 = 0.75_wp
         wz1 = 0.25_wp
      end if
      do jc = 1, n
         do ic = 1, n
            crow(ic) = wz0*coarse(ic, jc, k0) + wz1*coarse(ic, jc, k1)
         end do
         cx(1, jc) = 0.25_wp*crow(n) + 0.75_wp*crow(1)
         cx(2, jc) = 0.75_wp*crow(1) + 0.25_wp*crow(2)
         do ic = 2, n - 1
            cx(2*ic - 1, jc) = 0.25_wp*crow(ic - 1) + 0.75_wp*crow(ic)
            cx(2*ic, jc) = 0.75_wp*crow(ic) + 0.25_wp*crow(ic + 1)
         end do
         cx(2*n - 1, jc) = 0.25_wp*crow(n - 1) + 0.75_wp*crow(n)
         cx(2*n, jc) = 0.75_wp*crow(n) + 0.25_wp*crow(1)
      end do
      do jc = 1, n
         jp = merge(n, jc - 1, jc == 1)
         jn = merge(1, jc + 1, jc == n)
         if (add_to) then
            do i = 1, 2*n
               out_slice(i, 2*jc - 1) = out_slice(i, 2*jc - 1) + 0.25_wp*cx(i, jp) + 0.75_wp*cx(i, jc)
               out_slice(i, 2*jc) = out_slice(i, 2*jc) + 0.75_wp*cx(i, jc) + 0.25_wp*cx(i, jn)
            end do
         else
            do i = 1, 2*n
               out_slice(i, 2*jc - 1) = 0.25_wp*cx(i, jp) + 0.75_wp*cx(i, jc)
               out_slice(i, 2*jc) = 0.75_wp*cx(i, jc) + 0.25_wp*cx(i, jn)
            end do
         end if
      end do
   end subroutine interpolate_slice_2to1

   !> Parallel vector copy dst = src
   subroutine copy_vec(src, dst, nthreads)
      real(wp), intent(in) :: src(:)
      real(wp), intent(out) :: dst(:)
      integer, intent(in) :: nthreads
      integer :: i

      !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. size(src) >= 32768)
      do i = 1, size(src)
         dst(i) = src(i)
      end do
      !$omp end parallel do
   end subroutine copy_vec

   !> Parallel vector update dst = dst - src
   subroutine diff_vec(dst, src, nthreads)
      real(wp), intent(inout) :: dst(:)
      real(wp), intent(in) :: src(:)
      integer, intent(in) :: nthreads
      integer :: i

      !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. size(dst) >= 32768)
      do i = 1, size(dst)
         dst(i) = dst(i) - src(i)
      end do
      !$omp end parallel do
   end subroutine diff_vec

   !> Parallel field accumulation dst = dst + src
   subroutine add_field(dst, src, nthreads)
      real(wp), intent(inout) :: dst(:, :)
      real(wp), intent(in) :: src(:, :)
      integer, intent(in) :: nthreads
      integer :: i, s

      do s = 1, size(dst, 2)
         !$omp parallel do schedule(static) num_threads(nthreads) if(nthreads > 1 .and. size(dst, 1) >= 16384)
         do i = 1, size(dst, 1)
            dst(i, s) = dst(i, s) + src(i, s)
         end do
         !$omp end parallel do
      end do
   end subroutine add_field

   !> Single-precision lattice Jacobian J x = x - T'(D x) or J^T x = x - D T'^T x
   subroutine lattice_jacobian_sp(level, x, y, ncell, nv, ok)
      type(uv3d_aux_level_type), intent(inout) :: level
      integer, intent(in) :: ncell, nv
      real(wp), intent(in) :: x(ncell, nv)
      real(wp), intent(out) :: y(ncell, nv)
      logical, intent(out) :: ok
      integer :: i, s, nt

      nt = level%nthreads
      ! Double-precision callers can also supply unnormalized lattice vectors.
      ! Check the actual vector before narrowing and use the full product if needed.
      ok = .true.
      do s = 1, nv
         !$omp parallel do schedule(static) num_threads(nt) if(nt > 1) reduction(.and.:ok)
         do i = 1, ncell
            if (abs(x(i, s)) <= sp_lattice_limit) then
               level%r_sp(i, s) = real(x(i, s), c_float)
               if (.not. level%transpose_mode) level%r_sp(i, s) = level%d_sp(i, s)*level%r_sp(i, s)
            else
               ok = .false.
            end if
         end do
         !$omp end parallel do
         if (.not. ok) then
            call lattice_jacobian(level, x, y, ncell, nv, ok)
            return
         end if
      end do

      call lattice_response_sp(level, ok)
      if (.not. ok) return

      if (level%transpose_mode) then
         do s = 1, nv
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1)
            do i = 1, ncell
               y(i, s) = x(i, s) - level%d(i, s)*real(level%r_sp(i, s), wp)
            end do
            !$omp end parallel do
         end do
      else
         do s = 1, nv
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1)
            do i = 1, ncell
               y(i, s) = x(i, s) - real(level%r_sp(i, s), wp)
            end do
            !$omp end parallel do
         end do
      end if
      ok = .true.
   end subroutine lattice_jacobian_sp

   !> Apply T' or its transpose, shared by mixed and native single-precision products.
   subroutine lattice_response_sp(level, ok)
      class(uv3d_aux_level_type), intent(inout) :: level
      logical, intent(out) :: ok
      integer :: ik, g, a, shell, n, nv, nt, stat
      real(c_float) :: inv_ncell
      complex(c_float_complex) :: c1, c2, acc

      n = level%n
      nv = level%nv
      nt = level%nthreads
      inv_ncell = 1.0_c_float/real(level%ncell, c_float)
      stat = moist_fft_r2c_3d_batch_f32(int(n, c_int), int(n, c_int), int(n, c_int), int(nv, c_int), &
         & level%r_sp, level%ck_sp, 1.0_c_float, int(nt, c_int))
      if (stat /= 0) then
         ok = .false.
         return
      end if

      if (nv == 2) then
         if (level%transpose_mode) then
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1) private(shell, c1, c2)
            do ik = 1, level%nk
               shell = level%resp_idx(ik)
               c1 = level%ck_sp(ik, 1)
               c2 = level%ck_sp(ik, 2)
               level%tk_sp(ik, 1) = level%resp_sp(1, 1, shell)*c1 + level%resp_sp(1, 2, shell)*c2
               level%tk_sp(ik, 2) = level%resp_sp(2, 1, shell)*c1 + level%resp_sp(2, 2, shell)*c2
            end do
            !$omp end parallel do
         else
            !$omp parallel do schedule(static) num_threads(nt) if(nt > 1) private(shell, c1, c2)
            do ik = 1, level%nk
               shell = level%resp_idx(ik)
               c1 = level%ck_sp(ik, 1)
               c2 = level%ck_sp(ik, 2)
               level%tk_sp(ik, 1) = level%resp_sp(1, 1, shell)*c1 + level%resp_sp(2, 1, shell)*c2
               level%tk_sp(ik, 2) = level%resp_sp(1, 2, shell)*c1 + level%resp_sp(2, 2, shell)*c2
            end do
            !$omp end parallel do
         end if
      else if (level%transpose_mode) then
         !$omp parallel do schedule(static) num_threads(nt) if(nt > 1) private(shell, g, a, acc)
         do ik = 1, level%nk
            shell = level%resp_idx(ik)
            do g = 1, nv
               acc = (0.0_c_float, 0.0_c_float)
               do a = 1, nv
                  acc = acc + level%resp_sp(g, a, shell)*level%ck_sp(ik, a)
               end do
               level%tk_sp(ik, g) = acc
            end do
         end do
         !$omp end parallel do
      else
         !$omp parallel do schedule(static) num_threads(nt) if(nt > 1) private(shell, g, a, acc)
         do ik = 1, level%nk
            shell = level%resp_idx(ik)
            do a = 1, nv
               acc = (0.0_c_float, 0.0_c_float)
               do g = 1, nv
                  acc = acc + level%ck_sp(ik, g)*level%resp_sp(g, a, shell)
               end do
               level%tk_sp(ik, a) = acc
            end do
         end do
         !$omp end parallel do
      end if

      stat = moist_fft_c2r_3d_batch_f32(int(n, c_int), int(n, c_int), int(n, c_int), int(nv, c_int), &
         & level%tk_sp, level%r_sp, inv_ncell, int(nt, c_int))
      if (stat /= 0) then
         ok = .false.
         return
      end if

      ok = .true.
   end subroutine lattice_response_sp

end module moist_model_moz_3d_preconditioner
