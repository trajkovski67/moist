!> 3D UV solve: residual evaluator, outer iterations and solvation free energy
!>
!> - Iterate is the short-range t_s(r) on the grid
!> - Closure gives c_s(r), equation maps it back, R(t_s) = t_s - T(C(t_s)), at full coupling
!> - Cold starts use T(c_s = 0) or t_s = 0
!>   - Supplied guess or, when reuse is requested, the checked previous solution takes precedence
!>   - A guess for part of the points starts from the cold field with the guess at those points
!>   - Starting field meeting the tolerance is the solution, without iterations
!>   - Failed warm attempt retries cold once
!> - Optional checkpoint store receives intermediate and final fields
!> - Analytic J v = v - T'(c' v), T affine. Early molecular Krylov products
!>   may use relaxed transforms. Residuals and adjoints use the grid tolerance.
!> - Optional Cartesian auxiliary-space preconditioner from `new_uv3d_preconditioner`, owned
!>   by the caller and passed to each `solve`, which lends it to the solver and refreshes it
!>   with c' at every linearization of that solve; required when cartesian-aux is selected
!> - Solvation free energy dG = (1/beta) sum_a rho_a int Phi(h_a, c_a) dV
!>   with physical h and c, by the grid's quadrature
!>   - Coulomb tails of c cancel in the sum over the sites of a neutral solvent
!> - Direct-correlation moment D = sum_a rho_a int c_a dV of the physical c,
!>   for the partial molar volume
module moist_model_moz_3d_driver
!$ use omp_lib, only: omp_get_thread_num, omp_in_parallel
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mctc_env, only: wp, error_type, fatal_error
   use mctc_io_convert, only: autokcal
   use mctc_io_utils, only: to_lower
   use moist_context, only: moist_context_type
   use moist_utils_timer, only: cat_preconditioner
   use moist_math_grid_3d_base, only: moist_math_grid_3d_type
   use moist_math_grid_layout, only: moist_math_grid_layout_type
   use moist_math_grid_3d_adjoint, only: volume_adjoint_type
   use moist_math_grid_3d_integration, only: integration_block_size, integration_parallel_threshold
   use moist_math_grid_3d_kernel_integration, only: merge_compensated_sums
   use moist_model_moz_closure, only: moist_model_moz_closure_type, moist_model_moz_closure_hnc_type, &
      & moist_model_moz_closure_kh_type, moist_model_moz_closure_pse_type
   use moist_model_moz_closure_ramp, only: moist_model_moz_closure_ramp_type, new_closure_ramp
   use moist_model_moz_solver, only: moist_model_moz_solver_type, moist_model_moz_solver_evaluator_type, &
      & moist_model_moz_solver_iteration_type, moist_model_moz_solver_printer_type, &
      & moist_model_moz_solver_statistics_type, new_solver, run_iterations, solve_adjoint
   use moist_model_moz_fields, only: state_feasible, scale_flat, subtract_flat, residual_difference, unflatten, copy_field
   use moist_model_moz_response_kernel, only: uv_response_rhs, uv_response_sr, uv_response_lr, uv_response_measure
   use moist_model_moz_thermodynamics_kernel, only: scale_energy_derivative
   use moist_model_moz_3d_susceptibility, only: uv3d_susceptibility_type
   use moist_model_moz_3d_equation, only: uv3d_equation_type
   use moist_model_moz_3d_single, only: uv3d_single_cycle_type
   use moist_model_moz_3d_parameters, only: model_moz_3d_parameters_type, cold_guess_modes
   use moist_model_moz_3d_preconditioner, only: uv3d_aux_preconditioner_type, uv3d_aux_statistics_type, &
      & uv3d_aux_solvent_source_type
   use moist_model_moz_solvent_vv, only: solvent_vv_type
   use moist_model_moz_checkpoint, only: moz_checkpoint_type
   implicit none(type, external)
   private

   public :: uv3d_problem_type, uv3d_evaluator_type, new_uv3d_problem, new_uv3d_preconditioner
   public :: auxiliary_size

   !> Counts for the last nonlinear solve (including retries) and latest response.
   type, public :: uv3d_work_type
      integer :: maps = 0, cache_hits = 0
      integer :: full_jvp = 0, relaxed_jvp = 0
      integer :: single_jvp = 0, precision_retries = 0
      integer :: adjoint_products = 0, adjoint_krylov = 0
      integer :: adjoint_single_jvp = 0, adjoint_precision_retries = 0
   end type uv3d_work_type

   !> Fixed 3D UV data, operators and the iterate of one solve
   !>
   !> - Do not copy a prepared problem with allocate(source=...)
   !> - Bypasses the equations' assignment, can share transform plans and grid bindings
   type :: uv3d_problem_type
      !> Run context, borrowed for the lifetime of the problem
      type(moist_context_type), pointer :: ctx => null()
      !> Equation with the owned grid, the response table and the transforms
      type(uv3d_equation_type) :: equation
      !> Closure of the current ramp rung; the requested one outside a solve
      class(moist_model_moz_closure_type), allocatable :: closure
      !> Cold-start closure ramp
      type(moist_model_moz_closure_ramp_type) :: ramp
      !> Nonlinear solver
      class(moist_model_moz_solver_type), allocatable :: solver
      !> Short- and long-range real-space potential, Hartree, (ngrid, nv)
      real(wp), allocatable :: u_sr(:, :), ur_lr(:, :)
      !> Solvent site number densities, 1/bohr^3 (nv)
      real(wp), allocatable :: rho(:)
      !> Inverse thermal energy, 1/Hartree
      real(wp) :: beta = 0.0_wp
      !> Accepted iterate t_s(r) and its c_s(r), (ngrid, nv)
      real(wp), allocatable :: tr(:, :), cr(:, :)
      !> Closure derivative c'(t_s) of the last linearization and scratch, (ngrid, nv)
      real(wp), allocatable :: dcdt(:, :), c_work(:, :), dc(:, :), dt(:, :)
      !> Two recent exact evaluations (gamma, residual, c_s). A miss recomputes all three.
      real(wp), allocatable, private :: cached_gamma(:, :, :), cached_res(:, :, :), cached_cr(:, :, :)
      !> Work performed, distinct from solver callback counts
      type(uv3d_work_type) :: work
      !> Latched off at full accuracy within one nonlinear attempt
      logical, private :: allow_relaxed = .false.
      !> The transform and preconditioner check their FP32 support at solve time.
      logical, private :: single_inner = .false.
      !> Built-in closure for each residual at the current potential, zero for an empty slot
      integer, private :: cached_closure(2) = 0
      !> Next cache slot (1 or 2) to overwrite on miss
      integer, private :: next_cache_slot = 1
      !> Selected preconditioner; cartesian-aux needs one passed to `solve`
      character(len=16), private :: precond = "none"
      !> Whether dcdt holds a linearization
      logical :: linearized = .false.
      !> Whether tr can seed the next solve on the same grid
      logical, private :: has_guess = .false.
      !> A shifted warm guess is usable for iteration but cannot be differentiated.
      logical, private :: solution_current = .false.
      !> Cold path used for first solves and failed or infeasible retained guesses
      character(len=8), private :: cold_guess = "cs0"
   contains
      !> Replace potential tables while retaining the fixed-grid equation and solver storage
      procedure :: update_potential => problem_update_potential
      !> Solve with the selected cold guess or the previous converged fields
      procedure :: solve => problem_solve
      !> Solvation free energy of the current iterate
      procedure :: free_energy => problem_free_energy
      !> Direct-correlation moment of the current iterate
      procedure :: direct_moment => problem_direct_moment
      !> Energy response to potential tables, optionally also to the grid geometry
      procedure :: response => problem_response
   end type uv3d_problem_type

   !> Per-block error ownership for deterministic reporting after parallel energy evaluation
   type :: uv3d_energy_error_type
      !> Error of one energy block, unallocated on success
      type(error_type), allocatable :: error
   end type uv3d_energy_error_type

   !> Residual and Jacobian of a borrowed problem; the target must outlive evaluator calls
   type, extends(moist_model_moz_solver_evaluator_type) :: uv3d_evaluator_type
      !> Problem whose workspaces the evaluator uses
      type(uv3d_problem_type), pointer :: problem => null()
      !> Preconditioner lent to the solve, refreshed at each linearization; null without one
      type(uv3d_aux_preconditioner_type), pointer :: aux => null()
      !> Only a nonlinear solve may opt into early relaxed transforms
      real(wp) :: full_jvp_rms = 0.0_wp
   contains
      procedure :: residual => evaluator_residual
      procedure :: has_jvp => evaluator_has_jvp
      procedure :: prepare_step => evaluator_prepare_step
      procedure :: linearize => evaluator_linearize
      procedure :: jvp => evaluator_jvp
      procedure :: has_adjoint => evaluator_has_adjoint
      procedure :: adjoint => evaluator_adjoint
   end type uv3d_evaluator_type

   !> Solve-local outer iteration state
   type, extends(moist_model_moz_solver_iteration_type) :: uv3d_iteration_type
      !> Evaluator borrowing the problem
      type(uv3d_evaluator_type) :: evaluator
      !> Proposed iterate and its residual, (ngrid, nv)
      real(wp), allocatable :: gamma_new(:, :), residual(:, :)
      !> Borrowed iteration table; null when quiet
      type(moist_model_moz_solver_printer_type), pointer :: printer => null()
      !> Tolerance; on the converging step the update is checked against its input
      real(wp) :: tolerance = 0.0_wp
      !> Borrowed store of intermediate saves; null without checkpoints
      class(moz_checkpoint_type), pointer :: store => null()
      !> Iterations of the earlier attempts; makes the saved iteration counts cumulative
      integer :: offset = 0
   contains
      procedure :: advance => iteration_advance
      procedure :: observe => iteration_observe
      procedure :: checkpoint => iteration_checkpoint
      procedure :: ramp => iteration_ramp
   end type uv3d_iteration_type

contains

   !> Build a 3D UV problem from the fixed tables and the settings
   !>
   !> @param[out] self       prepared problem; solve initializes the cold or retained guess
   !> @param[in]  ctx        run context; verbosity, output unit and OpenMP team size
   !> @param[in]  grid       updated grid, copied into the equation
   !> @param[in]  response   solvent response on the grid's k-points
   !> @param[in]  u_sr       short-range potential, Hartree, (ngrid, nv)
   !> @param[in]  ur_lr      long-range real-space potential, Hartree, (ngrid, nv)
   !> @param[in]  uk_lr      long-range reciprocal potential, Hartree bohr^3, (npts_k, nv)
   !> @param[in]  rho        solvent site number densities, 1/bohr^3 (nv)
   !> @param[in]  beta       inverse thermal energy, 1/Hartree
   !> @param[in]  params     validated settings
   !> @param[out] error      shape mismatch, closure, solver or equation setup failure
   subroutine new_uv3d_problem(self, ctx, grid, response, u_sr, ur_lr, uk_lr, rho, beta, params, error)
      !> Problem
      type(uv3d_problem_type), intent(out) :: self
      !> Run context, borrowed for the lifetime of the problem
      type(moist_context_type), intent(in), target :: ctx
      !> Updated grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Solvent response
      type(uv3d_susceptibility_type), intent(in) :: response
      !> Real-space potential tables
      real(wp), intent(in) :: u_sr(:, :), ur_lr(:, :)
      !> Long-range reciprocal potential
      complex(wp), intent(in) :: uk_lr(:, :)
      !> Solvent site densities
      real(wp), intent(in) :: rho(:)
      !> Inverse thermal energy
      real(wp), intent(in) :: beta
      !> Settings
      type(model_moz_3d_parameters_type), intent(in) :: params
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      self%ctx => ctx
      self%precond = to_lower(trim(adjustl(params%precond)))
      self%cold_guess = to_lower(trim(adjustl(params%cold_guess)))
      if (.not. any(self%cold_guess == cold_guess_modes)) then
         call fatal_error(error, "Unknown 3D MOZ cold guess: "//trim(params%cold_guess)//" (choose cs0 or ts0)")
         return
      end if
      if (size(rho) < 1 .or. size(rho) /= response%nv) then
         call fatal_error(error, "3D UV needs one density per solvent site in the response")
         return
      end if
      if (any(shape(u_sr) /= [grid%ngrid, size(rho)]) .or. any(shape(ur_lr) /= shape(u_sr))) then
         call fatal_error(error, "3D UV potential tables must have shape (ngrid, nv)")
         return
      end if
      call new_closure_ramp(self%ramp, params%closure, params%closure_ramp, params%closure_ramp_rmse, error, &
         & self%ctx)
      if (allocated(error)) return
      call self%ramp%finish(self%closure)
      self%cached_closure = 0
      call new_solver(self%solver, ctx, error, params%solver)
      if (allocated(error)) return
      self%equation%nthreads = ctx%get_num_threads()
      self%equation%jvp_tol = params%jvp_tol
      self%single_inner = to_lower(params%inner_precision) == "fp32" .and. &
         & any(to_lower(trim(adjustl(params%closure))) == [character(len=4) :: "kh", "pse2", "pse3", "hnc"]) .and. &
         & min(params%solver%jfnk%eta0, params%solver%jfnk%eta_min) >= 1.0e-3_wp
      call self%equation%setup(grid, response, uk_lr, beta, error)
      if (allocated(error)) return
      self%u_sr = u_sr
      self%ur_lr = ur_lr
      self%rho = rho
      self%beta = beta
      allocate (self%tr, self%dcdt, self%c_work, self%dc, self%dt, mold=u_sr)
      allocate (self%cr(size(u_sr, 1), size(u_sr, 2)), source=0.0_wp)
   end subroutine new_uv3d_problem

   !> The KH starting field and preconditioner share a bounded auxiliary grid.
   !> Use the longest Fourier period, independent of hardware and thread count.
   !> Stiffer closures use a single level unless explicitly overridden.
   integer function auxiliary_size(params, grid) result(n)
      type(model_moz_3d_parameters_type), intent(in) :: params
      class(moist_math_grid_3d_type), intent(in) :: grid
      integer, parameter :: sizes(*) = [64, 72, 80, 96]
      real(wp), parameter :: max_spacing = 1.15_wp, two_pi = 8.0_wp*atan(1.0_wp)
      type(moist_math_grid_layout_type) :: layout
      real(wp) :: period
      integer :: i

      n = params%precond_aux_n
      if (n /= 0) return
      n = sizes(1)
      if (params%precond_coarse_n /= 0 .or. to_lower(adjustl(params%closure)) /= "kh") return
      if (grid%kind_name() /= "molecular") return
      call grid%get_layout(layout)
      if (.not. allocated(layout%kspacing)) return
      period = two_pi/minval(layout%kspacing)
      do i = 1, size(sizes)
         n = sizes(i)
         if (period <= max_spacing*n) exit
      end do
   end function auxiliary_size

   !> Build the cartesian-aux preconditioner of problems on an updated grid
   !>
   !> - Lattices on the grid's Fourier box, the solvent's response at their k-points, the
   !>   settings `precond_*` of `params`; included in the `Preconditioner` timing summary
   !> - The caller owns it and passes it to every `solve` of these problems; a geometry update
   !>   needs a new one
   !>
   !> @param[out]   precond  preconditioner
   !> @param[in]    grid     updated grid with Fourier modes
   !> @param[in]    solvent  solved bulk solvent, borrowed during the call
   !> @param[in]    params   settings with cartesian-aux selected
   !> @param[in]    beta     inverse thermal energy, 1/Hartree
   !> @param[inout] ctx      run context, borrowed for the lifetime of the preconditioner
   !> @param[out]   error    not selected, invalid settings, grid, weights or response
   subroutine new_uv3d_preconditioner(precond, grid, solvent, params, beta, ctx, error)
      !> Preconditioner
      type(uv3d_aux_preconditioner_type), intent(out) :: precond
      !> Updated grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Solved bulk solvent
      type(solvent_vv_type), intent(in), target :: solvent
      !> Settings
      type(model_moz_3d_parameters_type), intent(in) :: params
      !> Inverse thermal energy
      real(wp), intent(in) :: beta
      !> Run context; its timers run during the setup
      type(moist_context_type), intent(inout), target :: ctx
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      type(uv3d_aux_solvent_source_type) :: source
      integer :: n, coarse

      if (to_lower(trim(adjustl(params%precond))) /= "cartesian-aux") then
         call fatal_error(error, "3D UV: the settings do not select cartesian-aux")
         return
      end if
      call ctx%timer%set_category_summary(cat_preconditioner, .true.)
      call ctx%timer%start("Preconditioner", category=cat_preconditioner)
      source%solvent => solvent
      source%mode = params%susceptibility
      n = auxiliary_size(params, grid)
      coarse = params%precond_coarse_n
      if (coarse == 0) coarse = merge(n/2, n, to_lower(adjustl(params%closure)) == "kh")
      call precond%setup(grid, source, beta, n, coarse, &
         & params%precond_inner_max_iter, params%precond_inner_rtol, ctx%get_num_threads(), error, ctx=ctx, &
         & precision=merge(params%aux_precision, "double", to_lower(params%inner_precision) == "fp32"), &
         & verify=params%aux_verify)
      call ctx%timer%stop("Preconditioner")
   end subroutine new_uv3d_preconditioner

   !> Replace host-dependent tables at fixed geometry, bulk, beta and solver settings
   !>
   !> - Keeps physical t = h - c when changing the Ng split
   !>   - t_s(new) = t_s(old) + beta*(u_lr(old) - u_lr(new))
   !> - Next solve checks this guess against the new closure and equation
   !>
   !> @param[inout] self   constructed problem; equation, plans and solver scratch retained
   !> @param[in]    u_sr   short-range potential, Hartree, (ngrid, nv)
   !> @param[in]    ur_lr  long-range real-space potential, Hartree, (ngrid, nv)
   !> @param[in]    uk_lr  long-range reciprocal potential, Hartree bohr^3, (npts_k, nv)
   !> @param[out]   error  unset problem or shape mismatch; old tables retained on refusal
   subroutine problem_update_potential(self, u_sr, ur_lr, uk_lr, error)
      !> Problem
      class(uv3d_problem_type), intent(inout) :: self
      !> Short-range and long-range real-space potentials, Hartree, (ngrid, nv)
      real(wp), intent(in) :: u_sr(:, :), ur_lr(:, :)
      !> Long-range reciprocal potential, Hartree bohr^3, (npts_k, nv)
      complex(wp), intent(in) :: uk_lr(:, :)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      if (.not. allocated(self%u_sr)) then
         call fatal_error(error, "Construct the 3D UV problem before replacing its potential")
         return
      end if
      if (any(shape(u_sr) /= shape(self%u_sr)) .or. any(shape(ur_lr) /= shape(self%ur_lr))) then
         call fatal_error(error, "3D UV potential update must keep the field shape")
         return
      end if
      call self%equation%update_potential(uk_lr, error)
      if (allocated(error)) return
      if (self%has_guess) self%tr = self%tr + self%beta*(self%ur_lr - ur_lr)
      self%solution_current = .false.
      self%u_sr(:, :) = u_sr
      self%ur_lr(:, :) = ur_lr
      self%linearized = .false.
      self%cached_closure = 0
   end subroutine problem_update_potential

   !> Solve the 3D UV equations at full coupling
   !>
   !> - Cold starts use t_s = T(0) (cs0, default) or t_s = 0 (ts0) and ramp the closure up from KH
   !> - Guesses are checked against the requested closure
   !> - A supplied guess, else a checked retained guess when requested, takes precedence
   !> - With `matched`, the start is the selected cold field with the guess at the matched
   !>   points; a mask matching no point starts cold
   !> - A usable starting field meeting the tolerance is the solution, without iterations
   !> - Infeasible guesses and failed warm solves use the selected cold path
   !> - A rejected supplied guess, or a warm solve that failed with an error, warns; a mask
   !>   matching no point does not, and a failed cold field is reported by the cold path
   !> - Solver history is cleared for each attempt; plans and allocated workspace persist
   !> - A converged solve ends on a field whose residual was measured below the
   !>   tolerance, with cr = C(tr); rmse is the residual of that field
   !> - With a store: saves every `interval` iterations on the requested closure,
   !>   and the final field when the solve iterated without error
   !> - Iteration table on the context unit at verbosity 4, with the solver's
   !>   fallback summary after each attempt and closure
   !>
   !> @param[inout] self       problem; returns the last accepted t_s and c_s
   !> @param[in]    tolerance  RMS residual of a converged solve
   !> @param[in]    maxiter    outer iterations
   !> @param[out]   converged  whether the solve converged
   !> @param[out]   rmse       last RMS residual
   !> @param[out]   niter      outer iterations
   !> @param[out]   error      map, residual or closure failure, a preconditioner not built or
   !>                          built for another number of points or sites, or none passed
   !>                          while cartesian-aux is selected
   !> @param[in]    reuse_initial_guess  try the retained converged field; default false for standalone calls
   !> @param[in]    guess      initial short-range t_s(r), (ngrid, nv); takes precedence over reuse
   !> @param[inout] checkpoint store of the saved states, with its header set
   !> @param[in]    matched    points the guess holds values for, (ngrid); default all
   !> @param[inout] precond        preconditioner of this problem (`new_uv3d_preconditioner`), lent to the
   !>                              solver for this solve; needed when cartesian-aux is selected
   !> @param[in]    guess_closure  optional ramp rung closure that produced `guess` (e.g. PSE3 for HNC)
   subroutine problem_solve(self, tolerance, maxiter, converged, rmse, niter, error, reuse_initial_guess, guess, &
      & checkpoint, matched, precond, guess_closure)
      !> Problem
      class(uv3d_problem_type), intent(inout), target :: self
      !> Tolerance
      real(wp), intent(in) :: tolerance
      !> Iteration limit
      integer, intent(in) :: maxiter
      !> Convergence flag
      logical, intent(out) :: converged
      !> Last RMS residual
      real(wp), intent(out) :: rmse
      !> Outer iterations
      integer, intent(out) :: niter
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Use the previously converged fields on this geometry
      logical, intent(in), optional :: reuse_initial_guess
      !> Initial short-range indirect correlation
      real(wp), intent(in), optional :: guess(:, :)
      !> Store of the saved states
      class(moz_checkpoint_type), allocatable, intent(inout), optional, target :: checkpoint
      !> Points the guess holds values for
      logical, intent(in), optional :: matched(:)
      !> Preconditioner lent for this solve
      type(uv3d_aux_preconditioner_type), intent(inout), optional, target :: precond
      !> Optional ramp rung closure that produced `guess`
      character(len=*), intent(in), optional :: guess_closure
      type(uv3d_iteration_type) :: context
      type(uv3d_single_cycle_type), target :: single
      type(moist_model_moz_solver_printer_type), target :: printer
      type(moist_model_moz_solver_statistics_type) :: work0
      type(uv3d_aux_statistics_type) :: aux0
      type(error_type), allocatable :: guess_error
      integer :: attempt, attempted_steps, interval
      logical :: stale
      logical :: warm
      !> Whether the preconditioner is lent to the solver for this solve
      logical :: lent

      self%solution_current = .false.
      converged = .false.
      rmse = huge(1.0_wp)
      niter = 0
      if (present(precond)) then
         call precond%check(size(self%tr, 1), size(self%tr, 2), error)
         if (allocated(error)) return
      else if (self%precond == "cartesian-aux") then
         call fatal_error(error, "3D UV: cartesian-aux is selected; pass the preconditioner of new_uv3d_preconditioner")
         return
      end if
      context%evaluator%problem => self
      self%work = uv3d_work_type()
      context%evaluator%full_jvp_rms = max(5.0e-4_wp, 1.0e4_wp*tolerance)
      context%tolerance = tolerance
      allocate (context%gamma_new, context%residual, mold=self%tr)
      interval = 0
      if (present(checkpoint)) then
         if (allocated(checkpoint)) then
            context%store => checkpoint
            interval = checkpoint%interval
         end if
      end if
      if (self%ctx%verbosity(4)) then
         call printer%setup(unit=self%ctx%unit, energy_label="DG kcal", denergy_label="dDG kcal", &
            & inner_rows=self%ctx%verbosity(5))
         context%printer => printer
         call self%solver%set_iteration_printer(printer)
         call printer%header("3D UV")
         call printer%blank()
         if (associated(context%store)) then
            if (len(context%store%note()) > 0) call printer%note(context%store%note())
         end if
      end if
      work0 = self%solver%get_statistics()
      lent = .false.
      if (present(precond)) then
         lent = self%solver%uses_preconditioner()
         if (lent) then
            call precond%attach()
            call self%solver%set_preconditioner(precond)
            context%evaluator%aux => precond
            if (self%single_inner .and. precond%can_apply_sp() .and. self%equation%supports_jvp_sp()) then
               single%equation => self%equation
               single%aux => precond
               single%derivative => self%dcdt
               single%allow_relaxed => self%allow_relaxed
               context%evaluator%single => single
            end if
            aux0 = precond%statistics()
         end if
      end if

      self%linearized = .false.
      self%cached_closure = 0
      warm = .false.
      if (present(guess)) then
         if (present(guess_closure)) call self%ramp%start_at(self%closure, guess_closure)
         call seed_guess(self, context, guess, warm, matched)
         if (.not. warm) then
            call self%ramp%finish(self%closure)
            self%cached_closure = 0
         end if
      else if (present(reuse_initial_guess)) then
         if (reuse_initial_guess .and. self%has_guess) then
            call context%evaluator%residual(self%tr, context%residual, warm, guess_error)
            warm = warm .and. .not. allocated(guess_error)
            if (warm) self%cr = self%c_work
         end if
      end if
      if (warm) call accept_guess(context, tolerance, rmse, converged)
      ! A large potential change can amplify a retained field exponentially in HNC.
      ! Above unit RMS in the dimensionless equation, restart the enabled ramp.
      ! Keep explicitly supplied fields and direct (unramped) continuation intact.
      if (warm .and. .not. present(guess) .and. .not. converged .and. rmse > 1.0_wp) then
         if (size(self%ramp%names) > 1 .and. self%ramp%name() == "HNC") then
            warm = .false.
            call self%ctx%message("Large HNC residual on reuse. Restarting the closure ramp", 3)
         end if
      end if
      self%has_guess = .false.
      do attempt = 1, 2
         if (converged) exit
         ! A cold retry after a failed warm solve uses full-accuracy products.
         self%allow_relaxed = attempt == 1 .and. self%equation%jvp_tol > 0.0_wp
         if (attempt > 1) then
            nullify (context%evaluator%single)
            ! Preserve the warm attempt's product and precision retry counts.
            call single%release_basis()
         end if
         if (.not. warm) then
            call self%ramp%start(self%closure)
            self%cached_closure = 0
            call cold_start(self, error)
            if (allocated(error)) exit
         end if
         call self%solver%begin_stage()
         if (associated(context%printer)) then
            if (attempt > 1) then
               call printer%separator()
               call printer%blank()
               call printer%note("Retry with cold guess "//trim(self%cold_guess))
            end if
            call printer%note("Solver: "//self%solver%name()//", closure: "//self%ramp%name())
            if (.not. warm) call printer%note("Cold guess: "//trim(self%cold_guess))
            call printer%blank()
            call printer%begin_stage()
         end if
         context%offset = niter
         call run_iterations(context, self%ctx, maxiter, tolerance, interval, rmse, attempted_steps, &
            & converged, error, switched_last=stale)
         ! A stage ending on a ramp step measured its residual before it; converged only on
         ! the requested closure
         if (stale .and. .not. allocated(error)) then
            call context%evaluator%rms_residual(context%evaluator%problem%tr, context%residual, rmse)
            converged = rmse < tolerance .and. context%evaluator%problem%ramp%at_target()
         end if
         niter = niter + attempted_steps
         if (associated(context%printer)) call printer%note(self%solver%stage_summary())
         if (converged .and. .not. allocated(error)) exit
         if (.not. warm) exit
         ! A poor previous field must not prevent the selected cold path from succeeding
         if (allocated(error)) then
            call self%ctx%warning("3D UV: warm start failed: "//error%message//"; retrying cold")
            deallocate (error)
         end if
         warm = .false.
         self%linearized = .false.
      end do
      if (associated(context%store) .and. niter > 0 .and. .not. allocated(error)) then
         call save_state(self, context%store, rmse, niter, converged)
      end if
      call self%ramp%finish(self%closure)
      self%cached_closure = 0

      self%allow_relaxed = .false.
      self%work%single_jvp = single%full + single%relaxed
      self%work%precision_retries = merge(1, 0, single%failed)
      self%work%full_jvp = self%work%full_jvp + single%full
      self%work%relaxed_jvp = self%work%relaxed_jvp + single%relaxed
      call self%solver%set_iteration_printer()
      if (associated(context%printer)) then
         call printer%separator()
         call printer%blank()
         call self%solver%print_statistics(printer, since=work0)
         call printer%stat_line("Residual maps", self%work%maps)
         call printer%stat_line("Residual cache hits", self%work%cache_hits)
         call printer%stat_line("Full analytic products", self%work%full_jvp)
         call printer%stat_line("Relaxed analytic products", self%work%relaxed_jvp)
         if (self%work%single_jvp > 0 .or. single%failed) then
            call printer%stat_line("Single precision products", self%work%single_jvp)
            call printer%stat_line("Double precision retries", self%work%precision_retries)
         end if
         if (lent) call print_aux_statistics(printer, precond, aux0)
      end if
      if (lent) then
         call self%solver%set_preconditioner()
         call precond%detach()
      end if
      converged = converged .and. .not. allocated(error)
      self%has_guess = converged
      self%solution_current = converged
   end subroutine problem_solve

   !> Work of the auxiliary-space preconditioner since a snapshot
   !>
   !> @param[inout] printer  iteration table of the solve
   !> @param[in]    aux      preconditioner after the solve
   !> @param[in]    since    statistics taken before the solve
   subroutine print_aux_statistics(printer, aux, since)
      !> Iteration table
      type(moist_model_moz_solver_printer_type), intent(inout) :: printer
      !> Preconditioner
      type(uv3d_aux_preconditioner_type), intent(in) :: aux
      !> Statistics before the solve
      type(uv3d_aux_statistics_type), intent(in) :: since
      type(uv3d_aux_statistics_type) :: now

      now = aux%statistics()
      call printer%note(aux%describe(0.0_wp))
      call printer%stat_line("Preconditioner applies", int(now%napply - since%napply))
      call printer%stat_line("Fine lattice steps", int(now%niteration(1) - since%niteration(1)))
      if (aux%nested()) call printer%stat_line("Coarse lattice steps", int(now%niteration(2) - since%niteration(2)))
      call printer%stat_line("Lattice Jacobian products", int(sum(now%nproduct - since%nproduct)))
      call printer%stat_line("Identity fallbacks", int(sum(now%nfallback - since%nfallback)))
      call printer%blank()
   end subroutine print_aux_statistics

   !> Solvation free energy of the current iterate, Hartree
   !>
   !> dG = (1/beta) sum_a rho_a int Phi(h_a, c_a) dV with the physical
   !> c = c_s - beta u_lr and h = c_s + t_s
   !>
   !> @param[in]  self    problem with an accepted iterate
   !> @param[out] energy  solvation free energy, Hartree
   !> @param[out] error   invalid correlations or quadrature failure
   subroutine problem_free_energy(self, energy, error)
      !> Problem
      class(uv3d_problem_type), intent(in) :: self
      !> Solvation free energy
      real(wp), intent(out) :: energy
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: phi(:, :)
      real(wp) :: integral
      integer :: col

      energy = 0.0_wp
      if (size(self%cr, 1) >= integration_parallel_threshold) then
         call problem_blocked_free_energy(self, energy, error)
         return
      end if
      allocate (phi, mold=self%cr)
      call self%closure%free_energy_integrands(self%cr + self%tr, self%cr - self%beta*self%ur_lr, phi, error)
      if (allocated(error)) return
      do col = 1, size(phi, 2)
         call self%equation%integrate(phi(:, col), integral, error)
         if (allocated(error)) return
         energy = energy + self%rho(col)*integral
      end do
      energy = energy/self%beta
   end subroutine problem_free_energy

   !> Evaluate physical correlations and closure energy in bounded worker scratch
   !>
   !> - Grid owns the measure and each compensated block
   !> - Block partition and final merge order independent of the worker count
   !> - Checked closure binding retains custom integrands and invalid-state diagnostics
   !>
   !> @param[in]  self    problem with accepted c_s and t_s
   !> @param[out] energy  solvation free energy, Hartree, defined on success
   !> @param[out] error   first invalid block in grid order
   subroutine problem_blocked_free_energy(self, energy, error)
      !> Problem
      class(uv3d_problem_type), intent(in) :: self
      !> Solvation free energy, Hartree
      real(wp), intent(out) :: energy
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: h(:, :, :), c(:, :, :), phi(:, :, :), partial(:, :, :)
      type(uv3d_energy_error_type), allocatable :: errors(:)
      integer :: npts, nv, nb, nt, ib, first, n, it, col, i

      energy = 0.0_wp
      npts = size(self%cr, 1)
      nv = size(self%cr, 2)
      nb = 1 + (npts - 1)/integration_block_size
      nt = min(self%ctx%get_num_threads(), nb)
!$    if (omp_in_parallel()) nt = 1
      allocate (h(integration_block_size, nv, nt), c(integration_block_size, nv, nt), &
         & phi(integration_block_size, nv, nt), partial(2, nb, nv), errors(nb))
      !$omp parallel do schedule(static) num_threads(nt) if(nt > 1) private(first, n, it, col, i)
      do ib = 1, nb
         first = 1 + (ib - 1)*integration_block_size
         n = min(integration_block_size, npts - first + 1)
         it = 1
!$       it = omp_get_thread_num() + 1
         do col = 1, nv
            do i = 1, n
               h(i, col, it) = self%cr(first + i - 1, col) + self%tr(first + i - 1, col)
               c(i, col, it) = self%cr(first + i - 1, col) - self%beta*self%ur_lr(first + i - 1, col)
            end do
         end do
         call self%closure%free_energy_integrands(h(:n, :, it), c(:n, :, it), phi(:n, :, it), errors(ib)%error)
         if (allocated(errors(ib)%error)) cycle
         do col = 1, nv
            call self%equation%integrate_block(phi(:n, col, it), first, partial(:, ib, col), errors(ib)%error)
            if (allocated(errors(ib)%error)) exit
         end do
      end do
      !$omp end parallel do
      do ib = 1, nb
         if (allocated(errors(ib)%error)) then
            call move_alloc(errors(ib)%error, error)
            return
         end if
      end do
      do col = 1, nv
         energy = energy + self%rho(col)*merge_compensated_sums(partial(:, :, col))
      end do
      energy = energy/self%beta
   end subroutine problem_blocked_free_energy

   !> Direct-correlation moment of the current iterate
   !>
   !> - D = sum_a rho_a int c_a dV
   !> - Physical c = c_s - beta u_lr
   !>
   !> @param[in]  self    problem with an accepted iterate
   !> @param[out] moment  D, dimensionless
   !> @param[out] error   quadrature failure
   subroutine problem_direct_moment(self, moment, error)
      !> Problem
      class(uv3d_problem_type), intent(in) :: self
      !> Moment
      real(wp), intent(out) :: moment
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp) :: integral
      integer :: col

      moment = 0.0_wp
      do col = 1, size(self%cr, 2)
         call self%equation%integrate(self%cr(:, col) - self%beta*self%ur_lr(:, col), integral, error)
         if (allocated(error)) return
         moment = moment + self%rho(col)*integral
      end do
   end subroutine problem_direct_moment

   !> Identify the actual closure even when the caller changes it outside a solve.
   !> KH is PSE1, PSE2-4 use their order, and HNC follows them in closure_order.
   !> Custom closures can carry additional state and cannot share cached evaluations.
   pure integer function builtin_closure_key(closure) result(key)
      !> Closure bound to the problem
      class(moist_model_moz_closure_type), intent(in) :: closure

      key = 0
      select type (closure)
      type is (moist_model_moz_closure_kh_type)
         key = 1
      type is (moist_model_moz_closure_pse_type)
         if (closure%order >= 2 .and. closure%order <= 4) key = closure%order
      type is (moist_model_moz_closure_hnc_type)
         key = 5
      end select
   end function builtin_closure_key

   !> Pull the energy response back to the potential tables on the fixed grid and solvent
   !>
   !> - Uses the accumulated energy and moment seeds, one solve J^T lambda = dE/dt_s
   !> - shift = beta*dE/dD, dimensionless; free_energy_weight = dE/dGraw
   !> - Quadrature weights bohr^3, rho bohr^-3, beta Hartree^-1
   !> - w_k = Re(sum(conjg(w_k)*du_lr(k))); its -beta factor is in the equation
   !> - tolerance relative to the initial RHS RMS; convergence checks the true residual
   !> - Reuse a field-shaped lambda when its scale permits a safe residual norm
   !> - Optional grid accumulator also receives explicit quadrature and implicit transform sensitivities
   !>   - R = t - T(C) gives -lambda^T R_R = +lambda^T T_R
   !>
   !> @param[inout] self                problem with a converged iterate
   !> @param[in]    shift               beta*dE/dD, dimensionless
   !> @param[in]    tolerance           RMS of the transpose residual relative to the RMS of the right-hand side
   !> @param[out]   w_sr                adjoint of u_sr, (ngrid, nv)
   !> @param[out]   w_lr                adjoint of u_lr(r), (ngrid, nv)
   !> @param[out]   w_k                 adjoint of u_lr(k), (npts_k, nv)
   !> @param[inout] lambda              transposed solution, (ngrid, nv); optional warm start on entry
   !> @param[out]   error               infeasible iterate, bad input, closure failure or unconverged transposed solve
   !> @param[in]    free_energy_weight  optional free-energy sensitivity dE/dGraw; default one
   !> @param[inout] grid_adjoint        optional grid-geometry accumulator, ngrid entries
   !> @param[inout] precond             optional auxiliary-space preconditioner lent for the transpose solve
   subroutine problem_response(self, shift, tolerance, w_sr, w_lr, w_k, lambda, error, free_energy_weight, grid_adjoint, &
      & precond)
      !> Problem
      class(uv3d_problem_type), intent(inout), target :: self
      !> Moment sensitivity beta*dE/dD, and relative transpose tolerance
      real(wp), intent(in) :: shift, tolerance
      !> Adjoints of u_sr and u_lr(r), (ngrid, nv)
      real(wp), allocatable, intent(out) :: w_sr(:, :), w_lr(:, :)
      !> Adjoint of u_lr(k), (npts_k, nv)
      complex(wp), allocatable, intent(out) :: w_k(:, :)
      !> Transposed solution, (ngrid, nv)
      real(wp), allocatable, intent(inout) :: lambda(:, :)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Free-energy sensitivity dE/dGraw; default one
      real(wp), optional, intent(in) :: free_energy_weight
      !> Grid-geometry adjoint accumulator
      type(volume_adjoint_type), optional, intent(inout) :: grid_adjoint
      !> Optional auxiliary-space preconditioner lent for the transpose solve
      type(uv3d_aux_preconditioner_type), optional, intent(inout), target :: precond
      type(uv3d_evaluator_type), target :: evaluator
      type(uv3d_single_cycle_type), allocatable, target :: transpose_cycle
      type(uv3d_aux_statistics_type) :: aux0
      type(moist_model_moz_solver_printer_type) :: printer
      real(wp), parameter :: max_unscaled = sqrt(sqrt(huge(1.0_wp)))
      real(wp), allocatable :: weight(:), dphi_dh(:, :), dphi_dc(:, :), rhs(:, :), solution(:, :)
      real(wp) :: tol, energy_seed, a, rhs_scale, d, h, t, g
      integer :: i, col, nt
      logical :: feasible, warm, use_precond, builtin, analytic_start

      self%work%adjoint_products = 0
      self%work%adjoint_krylov = 0
      self%work%adjoint_single_jvp = 0
      self%work%adjoint_precision_retries = 0
      if (.not. (ieee_is_finite(shift) .and. ieee_is_finite(tolerance)) .or. tolerance <= 0.0_wp) then
         call fatal_error(error, "3D UV response needs a finite shift and a positive tolerance")
         return
      end if
      energy_seed = 1.0_wp
      if (present(free_energy_weight)) energy_seed = free_energy_weight
      if (.not. ieee_is_finite(energy_seed)) then
         call fatal_error(error, "3D UV response needs a finite free-energy sensitivity")
         return
      end if
      if (.not. allocated(self%tr) .or. .not. allocated(self%closure)) then
         call fatal_error(error, "3D UV response needs a constructed problem")
         return
      end if
      if (.not. self%solution_current) then
         call fatal_error(error, "3D UV response requires a converged solve for the current potential")
         return
      end if
      if (present(grid_adjoint)) then
         if (.not. grid_adjoint%is_initialized() .or. grid_adjoint%size() /= size(self%tr, 1)) then
            call fatal_error(error, "3D UV response needs a grid accumulator with ngrid entries")
            return
         end if
      end if
      nt = self%ctx%get_num_threads()
      evaluator%problem => self
      call evaluator%linearize(self%tr, feasible, error)
      if (allocated(error)) return
      if (.not. feasible) then
         call fatal_error(error, "3D UV response needs a feasible iterate")
         return
      end if
      ! Only the exact built-in types obey the local free-energy identity.
      ! Custom closures (including subclasses) retain their derivative hooks.
      builtin = builtin_closure_key(self%closure) /= 0
      call self%equation%integration_weights(weight, error)
      if (allocated(error)) return
      weight = weight/self%beta
      allocate (w_sr, rhs, mold=self%tr)
      ! Phase-local names expose the physical fields without extra whole-field storage
      associate (h_phys => self%dc, c_phys => self%dt)
         !$omp parallel do collapse(2) schedule(static) num_threads(nt)
         do col = 1, size(self%tr, 2)
            do i = 1, size(self%tr, 1)
               h_phys(i, col) = self%c_work(i, col) + self%tr(i, col)
               c_phys(i, col) = self%c_work(i, col) - self%beta*self%ur_lr(i, col)
            end do
         end do
         !$omp end parallel do
         if (present(grid_adjoint)) then
            ! The RHS buffer is available for Phi until the adjoint RHS is assembled
            associate (phi => rhs)
               call self%closure%free_energy_integrands(h_phys, c_phys, phi, error)
               if (allocated(error)) return
               !$omp parallel do schedule(static) num_threads(nt)
               do i = 1, size(phi, 1)
                  grid_adjoint%w_w(i) = grid_adjoint%w_w(i) + &
                     & sum(uv_response_measure(self%rho, self%beta, energy_seed, phi(i, :), shift, c_phys(i, :)))
               end do
               !$omp end parallel do
            end associate
         end if
         if (builtin) then
            ! At a locally closed field (1+d)*Phi_h + d*Phi_c = (d*t-c)/2.
            ! Split raw and moment terms before the single transpose solve.
            ! w_sr holds the explicit part until mu is available below.
            allocate (w_lr, mold=self%tr)
            !$omp parallel do collapse(2) schedule(static) num_threads(nt) private(a,d,h,t,g)
            do col = 1, size(rhs, 2)
               do i = 1, size(rhs, 1)
                  a = self%rho(col)*weight(i)
                  d = self%dcdt(i, col)
                  h = h_phys(i, col)
                  t = self%tr(i, col) + self%beta*self%ur_lr(i, col)
                  ! On the exponential branch d = h. Preserve g = 0 in a saturated core.
                  g = 1.0_wp + merge(d, h, d < 0.0_wp)
                  rhs(i, col) = a*(0.5_wp*energy_seed*(d*t - c_phys(i, col)) + shift*d)
                  w_sr(i, col) = self%beta*a*(energy_seed*g - (1.0_wp + d)*(0.5_wp*energy_seed*t + shift))
                  w_lr(i, col) = self%beta*a*(energy_seed*(1.0_wp + 0.5_wp*h) - shift)
               end do
            end do
            !$omp end parallel do
         else
            allocate (dphi_dh, dphi_dc, mold=self%tr)
            call self%closure%free_energy_derivative_fields(h_phys, c_phys, dphi_dh, dphi_dc, error)
            if (allocated(error)) return
            call self%closure%potential_derivative(self%u_sr, self%tr, self%beta, 1.0_wp, w_sr, error)
            if (allocated(error)) return
            !$omp parallel do collapse(2) schedule(static) num_threads(nt) private(a)
            do col = 1, size(rhs, 2)
               do i = 1, size(rhs, 1)
                  dphi_dh(i, col) = scale_energy_derivative(energy_seed, dphi_dh(i, col))
                  dphi_dc(i, col) = scale_energy_derivative(energy_seed, dphi_dc(i, col)) + shift
                  a = self%rho(col)*weight(i)
                  rhs(i, col) = uv_response_rhs(a, dphi_dh(i, col), dphi_dc(i, col), self%dcdt(i, col))
               end do
            end do
            !$omp end parallel do
         end if
      end associate

      ! Avoid underflow or overflow in the squared Krylov norms of extreme seeds.
      ! Scale only the linear system. Explicit terms and geometry weights retain their units.
      rhs_scale = maxval(abs(rhs))
      analytic_start = builtin .and. .not. allocated(lambda) .and. energy_seed == 1.0_wp .and. &
         & shift == 0.0_wp .and. rhs_scale > 0.0_wp
      if (rhs_scale > 0.0_wp .and. (rhs_scale < sqrt(sqrt(tiny(1.0_wp))) .or. rhs_scale > max_unscaled)) then
         rhs = rhs/rhs_scale
      else
         rhs_scale = 1.0_wp
      end if

      tol = max(tolerance*sqrt(sum(rhs**2)/real(size(rhs), wp)), tiny(1.0_wp))
      warm = .false.
      if (allocated(lambda)) warm = all(shape(lambda) == shape(rhs))
      ! A zero objective has an exact zero solution; discard a nonzero warm start
      warm = warm .and. rhs_scale == 1.0_wp .and. any(rhs /= 0.0_wp)
      ! A previous objective can leave a multiplier too large to square its residual.
      if (warm) warm = all(abs(lambda) <= max_unscaled)
      use_precond = .false.
      if (present(precond)) then
         if (precond%built()) then
            call precond%check(size(self%tr, 1), size(self%tr, 2), error)
            if (allocated(error)) return
            call precond%attach()
            aux0 = precond%statistics()
            call precond%refresh(self%dcdt)
            call precond%set_transpose(.true.)
            if (self%single_inner .and. precond%can_apply_sp() .and. self%equation%supports_jvp_sp()) then
               allocate (transpose_cycle)
               transpose_cycle%equation => self%equation
               transpose_cycle%aux => precond
               transpose_cycle%derivative => self%dcdt
               transpose_cycle%transposed = .true.
            end if
            use_precond = .true.
         end if
      end if
      ! The off-shell extension G + c^T A F/2 gives lambda_a = -A c/2.
      ! With no real tail this is often exact. A reciprocal tail or lack of
      ! weighted symmetry still requires solving for the remaining residual.
      ! solve_adjoint verifies the original J^T lambda - rhs in either case.
      if (analytic_start) analytic_start = all(self%ur_lr == 0.0_wp)
      if (analytic_start) then
         allocate (lambda, mold=rhs)
         do col = 1, size(rhs, 2)
            lambda(:, col) = -0.5_wp*self%rho(col)*weight*self%c_work(:, col)/rhs_scale
         end do
         warm = .true.
      end if
      if (use_precond) then
         ! Omit an unallocated actual to avoid compiler-dependent presence checks on a class dummy.
         if (allocated(transpose_cycle)) then
            if (warm) then
               call solve_adjoint(self%ctx, evaluator, rhs, solution, error, tolerance=tol, preconditioner=precond, &
                  & guess=lambda, workspace_owner=self%solver, nkrylov=self%work%adjoint_krylov, transpose_cycle=transpose_cycle)
            else
               call solve_adjoint(self%ctx, evaluator, rhs, solution, error, tolerance=tol, preconditioner=precond, &
                  & workspace_owner=self%solver, nkrylov=self%work%adjoint_krylov, transpose_cycle=transpose_cycle)
            end if
            self%work%adjoint_single_jvp = transpose_cycle%full
            self%work%adjoint_products = self%work%adjoint_products + transpose_cycle%full
            self%work%adjoint_precision_retries = merge(1, 0, transpose_cycle%failed)
            deallocate (transpose_cycle)
         else if (warm) then
            call solve_adjoint(self%ctx, evaluator, rhs, solution, error, tolerance=tol, preconditioner=precond, &
               & guess=lambda, workspace_owner=self%solver, nkrylov=self%work%adjoint_krylov)
         else
            call solve_adjoint(self%ctx, evaluator, rhs, solution, error, tolerance=tol, preconditioner=precond, &
               & workspace_owner=self%solver, nkrylov=self%work%adjoint_krylov)
         end if
         call precond%set_transpose(.false.)
         call precond%detach()
      else if (warm) then
         call solve_adjoint(self%ctx, evaluator, rhs, solution, error, tolerance=tol, guess=lambda, &
            & workspace_owner=self%solver, nkrylov=self%work%adjoint_krylov)
      else
         call solve_adjoint(self%ctx, evaluator, rhs, solution, error, tolerance=tol, &
            & workspace_owner=self%solver, nkrylov=self%work%adjoint_krylov)
      end if
      if (self%ctx%verbosity(4)) then
         call printer%setup(unit=self%ctx%unit)
         call printer%stat_line("Adjoint Krylov iterations", self%work%adjoint_krylov)
         call printer%stat_line("Transpose products", self%work%adjoint_products)
         if (self%work%adjoint_single_jvp > 0 .or. self%work%adjoint_precision_retries > 0) then
            call printer%stat_line("FP32 transpose products", self%work%adjoint_single_jvp)
            call printer%stat_line("Adjoint FP64 retries", self%work%adjoint_precision_retries)
         end if
         if (use_precond) call print_aux_statistics(printer, precond, aux0)
      end if
      if (allocated(error)) then
         if (analytic_start) deallocate (lambda)
         return
      end if
      if (rhs_scale /= 1.0_wp) solution = solution*rhs_scale
      call move_alloc(solution, lambda)
      deallocate (rhs)

      ! mu = T'^T lambda. The same multiplier drives table and geometry derivatives.
      associate (mu => self%dc, dcdu => w_sr)
         if (present(grid_adjoint)) then
            call self%equation%adjoint(lambda, mu, error, wk=w_k, cr=self%c_work, grid_adjoint=grid_adjoint)
         else
            call self%equation%adjoint(lambda, mu, error, wk=w_k)
         end if
         if (allocated(error)) return
         if (builtin) then
            !$omp parallel do collapse(2) schedule(static) num_threads(nt)
            do col = 1, size(self%tr, 2)
               do i = 1, size(self%tr, 1)
                  w_sr(i, col) = w_sr(i, col) - self%beta*(1.0_wp + self%dcdt(i, col))*mu(i, col)
               end do
            end do
            !$omp end parallel do
            return
         end if
         allocate (w_lr, mold=self%tr)
         !$omp parallel do collapse(2) schedule(static) num_threads(nt) private(a)
         do col = 1, size(self%tr, 2)
            do i = 1, size(self%tr, 1)
               a = self%rho(col)*weight(i)
               w_sr(i, col) = uv_response_sr(a, dphi_dh(i, col), dphi_dc(i, col), mu(i, col), dcdu(i, col))
               w_lr(i, col) = uv_response_lr(a, dphi_dc(i, col), self%beta)
            end do
         end do
         !$omp end parallel do
      end associate
   end subroutine problem_response

   !> Take one solver update and refresh c_s
   !>
   !> When the input iterate meets the tolerance the solve ends on a checked
   !> field: see finish_solve
   !>
   !> @param[inout] self     solve-local context
   !> @param[in]    iter     outer iteration
   !> @param[out]   rmse     RMS residual of the input iterate
   !> @param[out]   feasible whether an update was accepted
   !> @param[out]   error    solver or closure failure
   subroutine iteration_advance(self, iter, rmse, feasible, error)
      !> Solve-local context
      class(uv3d_iteration_type), intent(inout) :: self
      !> Outer iteration
      integer, intent(in) :: iter
      !> RMS residual
      real(wp), intent(out) :: rmse
      !> Whether the update was accepted
      logical, intent(out) :: feasible
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      integer :: slot, key

      associate (it => iter); end associate
      associate (p => self%evaluator%problem)
         call p%solver%outer_step(self%evaluator, p%tr, self%gamma_new, rmse, feasible, error)
         if (allocated(error) .or. .not. feasible) return
         if (rmse < self%tolerance) then
            call finish_solve(self, rmse, feasible, error)
            return
         end if
         call copy_field(self%gamma_new, p%tr, p%ctx%get_num_threads())
         key = builtin_closure_key(p%closure)
         if (key /= 0 .and. allocated(p%cached_gamma)) then
            do slot = 1, 2
               if (p%cached_closure(slot) == key) then
                  if (fields_equal(p%tr, p%cached_gamma(:, :, slot), p%ctx%get_num_threads())) then
                     call copy_field(p%cached_cr(:, :, slot), p%cr, p%ctx%get_num_threads())
                     p%next_cache_slot = 3 - slot
                     return
                  end if
               end if
            end do
         end if
         call p%closure%apply(p%u_sr, p%tr, p%beta, 1.0_wp, p%cr, error)
         if (allocated(error)) feasible = .false.
      end associate
   end subroutine iteration_advance

   !> End a converged solve on the better of the input iterate and the update
   !>
   !> The solver measured the input; the update gets a fresh residual and is
   !> kept only when it is not worse. rmse becomes the residual of the kept
   !> field and cr = C(tr)
   !>
   !> @param[inout] self     solve-local context with the update in gamma_new
   !> @param[inout] rmse     residual of the input iterate; of the kept field on return
   !> @param[out]   feasible whether c_s of the kept field is usable
   !> @param[out]   error    closure failure on the kept field
   subroutine finish_solve(self, rmse, feasible, error)
      !> Solve-local context
      class(uv3d_iteration_type), intent(inout) :: self
      !> RMS residual
      real(wp), intent(inout) :: rmse
      !> Whether the kept field is usable
      logical, intent(out) :: feasible
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      type(error_type), allocatable :: trial_error
      real(wp) :: fresh
      logical :: usable

      associate (p => self%evaluator%problem)
         call self%evaluator%residual(self%gamma_new, self%residual, usable, trial_error)
         if (usable .and. .not. allocated(trial_error)) then
            fresh = sqrt(sum(self%residual**2)/real(size(self%residual), wp))
            if (fresh <= rmse) then
               call copy_field(self%gamma_new, p%tr, p%ctx%get_num_threads())
               rmse = fresh
            end if
         end if
         call p%closure%apply(p%u_sr, p%tr, p%beta, 1.0_wp, p%cr, error)
         feasible = .not. allocated(error)
      end associate
   end subroutine finish_solve

   !> Print one row of the iteration table with the running free energy, kcal/mol
   !>
   !> @param[inout] self    solve-local context
   !> @param[in]    iter    outer iteration
   !> @param[in]    rmse    RMS residual
   !> @param[in]    elapsed advance time, s
   subroutine iteration_observe(self, iter, rmse, elapsed)
      !> Solve-local context
      class(uv3d_iteration_type), intent(inout) :: self
      !> Outer iteration
      integer, intent(in) :: iter
      !> RMS residual and advance time
      real(wp), intent(in) :: rmse, elapsed
      type(error_type), allocatable :: energy_error
      real(wp) :: energy

      if (.not. associated(self%printer)) return
      associate (p => self%evaluator%problem)
         call p%free_energy(energy, energy_error)
         if (allocated(energy_error)) then
            call p%solver%print_row(self%printer, iter, elapsed, rmse, hmax=maxval(p%cr + p%tr))
         else
            call p%solver%print_row(self%printer, iter, elapsed, rmse, hmax=maxval(p%cr + p%tr), &
               & energy=energy*autokcal)
         end if
      end associate
   end subroutine iteration_observe

   !> Save the accepted iterate as an unconverged state
   !>
   !> - A failed save warns; the solve continues
   !>
   !> @param[inout] self  solve-local context
   !> @param[in]    iter  attempt-local iteration of the accepted iterate
   !> @param[in]    rmse  residual measured by its advance
   !> @param[out]   error never set
   subroutine iteration_checkpoint(self, iter, rmse, error)
      !> Solve-local context
      class(uv3d_iteration_type), intent(inout) :: self
      !> Outer iteration
      integer, intent(in) :: iter
      !> RMS residual
      real(wp), intent(in) :: rmse
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      if (.not. associated(self%store)) return
      call save_state(self%evaluator%problem, self%store, rmse, self%offset + iter, .false.)
   end subroutine iteration_checkpoint

   !> Step the closure ramp and restart the solver on the next closure
   !>
   !> - c_s of the accepted t_s comes from the next closure
   !> - Solver history restarts; the table notes the switch between its rows
   !>
   !> @param[inout] self     solve-local context
   !> @param[in]    rmse     RMS residual of the last iterate
   !> @param[out]   switched whether the closure changed
   !> @param[out]   error    closure failure on the accepted t_s
   subroutine iteration_ramp(self, rmse, switched, error)
      !> Solve-local context
      class(uv3d_iteration_type), intent(inout) :: self
      !> RMS residual
      real(wp), intent(in) :: rmse
      !> Whether the closure changed
      logical, intent(out) :: switched
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      associate (p => self%evaluator%problem)
         call p%ramp%step(p%closure, rmse, self%tolerance, switched)
         if (.not. switched) return
         p%cached_closure = 0
         call p%closure%apply(p%u_sr, p%tr, p%beta, 1.0_wp, p%cr, error)
         if (allocated(error)) return
         p%linearized = .false.
         if (associated(self%printer)) then
            call self%printer%note(p%solver%stage_summary())
            call self%printer%starred_note(p%ramp%note(rmse))
         end if
         call p%solver%begin_stage()
      end associate
   end subroutine iteration_ramp

   !> Selected cold start: c_s = 0 with t_s = T(0) (cs0) or t_s = 0 (ts0)
   !>
   !> @param[inout] self   problem
   !> @param[out]   error  map failure
   subroutine cold_start(self, error)
      !> Problem
      type(uv3d_problem_type), intent(inout) :: self
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      self%cr = 0.0_wp
      if (self%cold_guess == "ts0") then
         self%tr = 0.0_wp
      else
         call self%equation%map(self%cr, self%tr, error)
      end if
   end subroutine cold_start

   !> Make a supplied guess the starting field when it is usable
   !>
   !> - With `matched`, the start is the selected cold field with the guess at the
   !>   matched points; values at the other points are not used
   !> - A mask matching no point starts cold without a warning
   !> - Wrong shapes, non-finite used values and infeasible starts warn and start cold
   !>
   !> @param[inout] self     problem
   !> @param[inout] context  solve-local context; receives the residual of the start
   !> @param[in]    guess    short-range t_s(r), (ngrid, nv)
   !> @param[out]   warm     whether the start is the guess
   !> @param[in]    matched  points the guess holds values for, (ngrid)
   subroutine seed_guess(self, context, guess, warm, matched)
      !> Problem, also reached through the context
      type(uv3d_problem_type), intent(inout), target :: self
      !> Solve-local context
      type(uv3d_iteration_type), intent(inout) :: context
      !> Short-range guess
      real(wp), intent(in) :: guess(:, :)
      !> Whether the start is the guess
      logical, intent(out) :: warm
      !> Points the guess holds values for
      logical, intent(in), optional :: matched(:)
      type(error_type), allocatable :: guess_error
      integer :: col

      warm = .false.
      if (any(shape(guess) /= shape(self%tr))) then
         call self%ctx%warning("3D UV: guess shape does not match the grid, ignoring guess")
         return
      end if
      if (present(matched)) then
         if (size(matched) /= size(self%tr, 1)) then
            call self%ctx%warning("3D UV: guess mask does not match the grid, ignoring guess")
            return
         end if
         if (.not. any(matched)) return
         do col = 1, size(guess, 2)
            if (.not. all(ieee_is_finite(guess(:, col)) .or. .not. matched)) then
               call self%ctx%warning("3D UV: guess is not finite, ignoring guess")
               return
            end if
         end do
         if (all(matched)) then
            self%tr = guess
         else
            ! The cold path reports a failing cold start
            call cold_start(self, guess_error)
            if (allocated(guess_error)) return
            do col = 1, size(guess, 2)
               where (matched) self%tr(:, col) = guess(:, col)
            end do
         end if
      else
         if (.not. all(ieee_is_finite(guess))) then
            call self%ctx%warning("3D UV: guess is not finite, ignoring guess")
            return
         end if
         self%tr = guess
      end if
      call context%evaluator%residual(self%tr, context%residual, warm, guess_error)
      warm = warm .and. .not. allocated(guess_error)
      if (warm) then
         self%cr = self%c_work
      else if (allocated(guess_error)) then
         call self%ctx%warning("3D UV: guess is infeasible, ignoring guess: "//guess_error%message)
      else
         call self%ctx%warning("3D UV: guess is infeasible, ignoring guess")
      end if
   end subroutine seed_guess

   !> Accept a feasible starting field that already meets the tolerance
   !>
   !> - Uses the residual the guess check left in the context
   !>
   !> @param[inout] context    solve-local context with the residual of the starting field
   !> @param[in]    tolerance  RMS residual of a converged solve
   !> @param[out]   rmse       RMS residual of the starting field
   !> @param[out]   converged  whether it meets the tolerance
   subroutine accept_guess(context, tolerance, rmse, converged)
      !> Solve-local context
      type(uv3d_iteration_type), intent(inout) :: context
      !> Tolerance
      real(wp), intent(in) :: tolerance
      !> RMS residual of the starting field
      real(wp), intent(out) :: rmse
      !> Whether it meets the tolerance
      logical, intent(out) :: converged
      character(len=16) :: buf

      rmse = sqrt(sum(context%residual**2)/real(size(context%residual), wp))
      converged = rmse < tolerance .and. context%evaluator%problem%ramp%at_target()
      if (.not. associated(context%printer)) return
      write (buf, "(es9.2)") rmse
      if (converged) then
         call context%printer%note("Initial guess: RMS residual "//trim(adjustl(buf))//", accepted")
      else
         call context%printer%note("Initial guess: RMS residual "//trim(adjustl(buf)))
      end if
   end subroutine accept_guess

   !> Save the current iterate as a state of the store; a failed save warns
   !>
   !> @param[in]    problem    problem with an accepted iterate
   !> @param[inout] store      store with its header set
   !> @param[in]    rmse       last measured RMS residual
   !> @param[in]    niter      outer iterations so far
   !> @param[in]    converged  whether the field is converged
   subroutine save_state(problem, store, rmse, niter, converged)
      !> Problem
      type(uv3d_problem_type), intent(in) :: problem
      !> Store
      class(moz_checkpoint_type), intent(inout) :: store
      !> Last measured RMS residual
      real(wp), intent(in) :: rmse
      !> Outer iterations so far
      integer, intent(in) :: niter
      !> Whether the field is converged
      logical, intent(in) :: converged
      type(error_type), allocatable :: error

      ! Fields of a lower ramp rung do not solve the requested equations
      if (.not. problem%ramp%at_target()) return
      call store%record(problem%tr, problem%beta, problem%ur_lr, rmse, 1.0_wp, niter, converged, error)
      if (allocated(error)) call problem%ctx%warning("3D UV checkpoint not saved: "//error%message)
   end subroutine save_state

   !> Residual R(t_s) = t_s - T(C(t_s))
   !>
   !> @param[in]  self     evaluator bound to a problem
   !> @param[in]  gamma    iterate t_s(r), (ngrid, nv)
   !> @param[out] residual residual, (ngrid, nv)
   !> @param[out] feasible whether the residual is usable
   !> @param[out] error    shape mismatch, closure failure, 1 + h below zero, map failure or non-finite residual
   subroutine evaluator_residual(self, gamma, residual, feasible, error)
      !> Evaluator
      class(uv3d_evaluator_type), intent(in) :: self
      !> Iterate
      real(wp), intent(in) :: gamma(:, :)
      !> Residual
      real(wp), intent(out) :: residual(:, :)
      !> Whether the residual is usable
      logical, intent(out) :: feasible
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      integer :: slot, key

      feasible = .false.
      if (.not. associated(self%problem)) then
         call fatal_error(error, "3D UV evaluator is not bound to a problem")
         return
      end if
      associate (p => self%problem)
         ! A cache hit skips the field shape check in the equation map.
         if (any(shape(residual) /= shape(p%c_work))) then
            call fatal_error(error, "3D UV fields must have shape (ngrid, nv)")
            return
         end if
         key = builtin_closure_key(p%closure)
         if (key /= 0 .and. allocated(p%cached_gamma)) then
            do slot = 1, 2
               if (p%cached_closure(slot) == key) then
                  if (fields_equal(gamma, p%cached_gamma(:, :, slot), p%ctx%get_num_threads())) then
                     p%work%cache_hits = p%work%cache_hits + 1
                     call copy_field(p%cached_res(:, :, slot), residual, p%ctx%get_num_threads())
                     call copy_field(p%cached_cr(:, :, slot), p%c_work, p%ctx%get_num_threads())
                     p%next_cache_slot = 3 - slot
                     feasible = .true.
                     return
                  end if
               end if
            end do
         end if
         call p%closure%apply(p%u_sr, gamma, p%beta, 1.0_wp, p%c_work, error)
         if (allocated(error)) return
         if (.not. state_feasible(p%c_work, gamma, p%ctx%get_num_threads())) then
            call fatal_error(error, "3D UV closure gave 1 + h < 0")
            return
         end if
         p%work%maps = p%work%maps + 1
         call p%equation%map(p%c_work, residual, error)
         if (allocated(error)) return
         call residual_difference(gamma, residual, p%ctx%get_num_threads(), feasible)
         if (.not. feasible) then
            call fatal_error(error, "3D UV residual is not finite")
            return
         end if
         if (key == 0) return
         if (.not. allocated(p%cached_gamma)) then
            allocate (p%cached_gamma(size(gamma, 1), size(gamma, 2), 2), &
               & p%cached_res(size(residual, 1), size(residual, 2), 2), &
               & p%cached_cr(size(p%c_work, 1), size(p%c_work, 2), 2))
         end if
         slot = p%next_cache_slot
         call copy_field(gamma, p%cached_gamma(:, :, slot), p%ctx%get_num_threads())
         call copy_field(residual, p%cached_res(:, :, slot), p%ctx%get_num_threads())
         call copy_field(p%c_work, p%cached_cr(:, :, slot), p%ctx%get_num_threads())
         p%cached_closure(slot) = key
         p%next_cache_slot = 3 - slot
      end associate
   end subroutine evaluator_residual

   !> Analytic Jacobian-vector products are available once bound
   !>
   !> @param[in] self Evaluator
   logical function evaluator_has_jvp(self) result(available)
      !> Evaluator
      class(uv3d_evaluator_type), intent(in) :: self
      available = associated(self%problem)
   end function evaluator_has_jvp

   !> Decide before the first Krylov product at the current iterate. Stay at
   !> full accuracy once the target closure has crossed the threshold.
   subroutine evaluator_prepare_step(self, rmse)
      class(uv3d_evaluator_type), intent(in) :: self
      real(wp), intent(in) :: rmse
      if (.not. associated(self%problem)) return
      if (self%problem%ramp%at_target() .and. rmse <= self%full_jvp_rms) self%problem%allow_relaxed = .false.
   end subroutine evaluator_prepare_step

   !> Cache the closure derivative c'(t_s); the map itself is affine
   !>
   !> @param[in]  self     evaluator bound to a problem
   !> @param[in]  gamma    linearization point t_s(r), (ngrid, nv)
   !> @param[out] feasible whether a linearization was stored
   !> @param[out] error    closure failure or 1 + h below zero
   subroutine evaluator_linearize(self, gamma, feasible, error)
      !> Evaluator
      class(uv3d_evaluator_type), intent(in) :: self
      !> Linearization point
      real(wp), intent(in) :: gamma(:, :)
      !> Whether the linearization is usable
      logical, intent(out) :: feasible
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      feasible = .false.
      if (.not. associated(self%problem)) then
         call fatal_error(error, "3D UV evaluator is not bound to a problem")
         return
      end if
      associate (p => self%problem)
         p%linearized = .false.
         call p%closure%apply_and_derivative(p%u_sr, gamma, p%beta, 1.0_wp, p%c_work, p%dcdt, error)
         if (allocated(error)) return
         if (.not. state_feasible(p%c_work, gamma, p%ctx%get_num_threads())) then
            call fatal_error(error, "3D UV closure gave 1 + h < 0 at the linearization point")
            return
         end if
         feasible = .true.
         p%linearized = .true.
         ! The lent preconditioner freezes this derivative for the step's linear solve
         if (associated(self%aux)) call self%aux%refresh(p%dcdt)
      end associate
   end subroutine evaluator_linearize

   !> Exact product J v = v - T'(c' v) at the last linearization
   !>
   !> @param[in]  self      evaluator with a linearization
   !> @param[in]  direction v, flat (ngrid nv)
   !> @param[out] jv        J v, flat (ngrid nv)
   !> @param[out] feasible  whether the product is usable
   !> @param[out] error     no linearization, transform failure or non-finite product
   subroutine evaluator_jvp(self, direction, jv, feasible, error)
      !> Evaluator
      class(uv3d_evaluator_type), intent(in) :: self
      !> Direction
      real(wp), intent(in) :: direction(:)
      !> Product
      real(wp), intent(out) :: jv(:)
      !> Whether the product is usable
      logical, intent(out) :: feasible
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      logical :: relaxed

      feasible = .false.
      if (.not. associated(self%problem)) then
         jv = 0.0_wp
         call fatal_error(error, "3D UV evaluator is not bound to a problem")
         return
      end if
      associate (p => self%problem)
         if (.not. p%linearized) then
            jv = 0.0_wp
            call fatal_error(error, "3D UV Jacobian product requested without a linearization")
            return
         end if
         if (size(direction) /= size(p%tr) .or. size(jv) /= size(direction)) then
            jv = 0.0_wp
            call fatal_error(error, "3D UV Jacobian vectors must have ngrid nv entries")
            return
         end if
         if (associated(self%single)) then
            if (self%single%failed) p%allow_relaxed = .false.
         end if
         call scale_flat(p%dcdt, direction, p%dc, p%ctx%get_num_threads())
         call p%equation%jvp(p%dc, p%dt, error, inexact=p%allow_relaxed, relaxed=relaxed)
         if (allocated(error)) then
            jv = 0.0_wp
            return
         end if
         if (relaxed) then
            p%work%relaxed_jvp = p%work%relaxed_jvp + 1
         else
            p%work%full_jvp = p%work%full_jvp + 1
         end if
         call subtract_flat(direction, p%dt, jv, p%ctx%get_num_threads(), feasible)
         if (.not. feasible) call fatal_error(error, "3D UV Jacobian product is not finite")
      end associate
   end subroutine evaluator_jvp

   !> Transpose products are available once bound
   !>
   !> @param[in] self  evaluator
   pure logical function evaluator_has_adjoint(self) result(has)
      !> Evaluator
      class(uv3d_evaluator_type), intent(in) :: self
      has = associated(self%problem)
   end function evaluator_has_adjoint

   !> Exact transpose J^T v = v - c' T'^T v at the last linearization
   !>
   !> @param[in]  self       evaluator with a linearization
   !> @param[in]  direction  v, flat (ngrid nv)
   !> @param[out] jtv        J^T v, flat (ngrid nv)
   !> @param[out] feasible   whether the product is usable
   !> @param[out] error      no linearization, transform failure or non-finite product
   subroutine evaluator_adjoint(self, direction, jtv, feasible, error)
      !> Evaluator
      class(uv3d_evaluator_type), intent(in) :: self
      !> Direction
      real(wp), intent(in) :: direction(:)
      !> Transpose product
      real(wp), intent(out) :: jtv(:)
      !> Whether the product is usable
      logical, intent(out) :: feasible
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      feasible = .false.
      if (.not. associated(self%problem)) then
         jtv = 0.0_wp
         call fatal_error(error, "3D UV evaluator is not bound to a problem")
         return
      end if
      associate (p => self%problem)
         if (.not. p%linearized) then
            jtv = 0.0_wp
            call fatal_error(error, "3D UV transpose requested without a linearization")
            return
         end if
         if (size(direction) /= size(p%tr) .or. size(jtv) /= size(direction)) then
            jtv = 0.0_wp
            call fatal_error(error, "3D UV transpose vectors must have ngrid nv entries")
            return
         end if
         call unflatten(direction, p%dt, p%ctx%get_num_threads())
         p%work%adjoint_products = p%work%adjoint_products + 1
         call p%equation%adjoint(p%dt, p%dc, error)
         if (allocated(error)) then
            jtv = 0.0_wp
            return
         end if
         call subtract_flat(direction, p%dc, jtv, p%ctx%get_num_threads(), feasible, p%dcdt)
         if (.not. feasible) call fatal_error(error, "3D UV transpose product is not finite")
      end associate
   end subroutine evaluator_adjoint

   !> Bitwise equality check for two fields of identical shape
   logical function fields_equal(a, b, nthreads) result(same)
      real(wp), intent(in) :: a(:, :), b(:, :)
      integer, intent(in) :: nthreads
      integer :: i, col, nt

      same = .false.
      if (any(shape(a) /= shape(b))) return
      nt = max(1, nthreads)
      same = .true.
      !$omp parallel do collapse(2) schedule(static) num_threads(nt) if(nt > 1 .and. size(a) >= 65536) reduction(.and.:same)
      do col = 1, size(a, 2)
         do i = 1, size(a, 1)
            same = same .and. (a(i, col) == b(i, col))
         end do
      end do
      !$omp end parallel do
   end function fields_equal

end module moist_model_moz_3d_driver
