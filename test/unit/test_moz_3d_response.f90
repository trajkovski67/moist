!> UV transpose, host response and geometry-gradient finite differences; cartesian-aux
!> preconditioned solves give the same solution and energy as without, and a selected but
!> unlent preconditioner is refused
module test_moz_3d_response
   use, intrinsic :: iso_fortran_env, only: output_unit, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use mctc_env, only: wp, moist_error => error_type
   use mctc_io, only: structure_type, new
   use testdrive, only: unittest_type, new_unittest, error_type, check, test_failed
   use moist_context, only: moist_context_type, new_context
   use moist_math_grid_3d_base, only: moist_math_grid_3d_type
   use moist_math_grid_3d_adjoint, only: volume_adjoint_type
   use moist_math_grid_3d_cartesian, only: moist_math_grid_3d_cartesian_type, new_cartesian_point_grid
   use moist_math_grid_3d_molecular, only: moist_math_grid_3d_molecular_type, new_molecular_point_grid, molecular_grid_set_kgrid
   use moist_math_grid_atomic_recipe, only: moist_math_grid_atomic_recipe_type
   use moist_model_moz_3d_equation, only: uv3d_equation_type
   use moist_model_moz_3d_susceptibility, only: uv3d_susceptibility_type
   use moist_model_moz_3d_parameters, only: model_moz_3d_parameters_type
   use moist_model_moz_3d_driver, only: uv3d_problem_type, uv3d_evaluator_type, new_uv3d_problem
   use moist_model_moz_3d_preconditioner, only: uv3d_aux_statistics_type, uv3d_aux_response_source_type, &
      & uv3d_aux_preconditioner_type
   use moist_model_moz_solver, only: moist_model_moz_solver_statistics_type
   use moist_model_moz_3d_type, only: model_moz_3d_type, new_moz_3d_model
   use moist_model_moz_solvent_vv, only: solvent_vv_type
   use moist_model_moz_thermodynamics, only: model_moz_3d_thermodynamics_type
   use moist_model_moz_potential, only: lj_cspce, coulomb_spce, monopole_type, ec_charges_type, potential_sites_type, &
      & custom_lj_type, new_custom_lj, fixed_charges_type, new_fixed_charges
   use moist_channels_coupling, only: coupling_type
   use moist_channels_response, only: response_type, response_item_type, atomic_charge_adjoint_response_type, &
      & potential_adjoint_response_type
   use test_moz_fixtures, only: new_cspce_water_solvent
   use test_helpers, only: check_moist_error, get_qc_handymod_recipe
   use test_moz_fixtures, only: make_uv3d_grid, make_uv3d_data
   implicit none(type, external)
   private
   public :: collect_moz_3d_response

   !> Synthetic response of `make_data` at the k-points of the preconditioner's lattices
   type, extends(uv3d_aux_response_source_type) :: lattice_source_type
   contains
      procedure :: tabulate => lattice_tabulate
   end type lattice_source_type

contains

   subroutine collect_moz_3d_response(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("equation_cartesian", equation_cartesian), &
         & new_unittest("equation_molecular", equation_molecular), &
         & new_unittest("single_cycle_reuse", single_cycle_reuse), &
         & new_unittest("tables_cartesian", tables_cartesian), &
         & new_unittest("tables_molecular", tables_molecular), &
         & new_unittest("tables_weighted_cartesian", tables_weighted_cartesian), &
         & new_unittest("tables_weighted_molecular", tables_weighted_molecular), &
         & new_unittest("host_charges", host_charges), &
         & new_unittest("host_field", host_field), &
         & new_unittest("host_field_dipoles", host_field_dipoles), &
         & new_unittest("host_field_quadrupoles", host_field_quadrupoles), &
         & new_unittest("fixed_terms", fixed_terms), &
         & new_unittest("scf_tables_cartesian", scf_tables_cartesian), &
         & new_unittest("scf_tables_molecular", scf_tables_molecular), &
         & new_unittest("scf_fallback", scf_fallback), &
         & new_unittest("cold_guesses", cold_guesses), &
         & new_unittest("scf_host", scf_host), &
         & new_unittest("geometry_cartesian", geometry_cartesian), &
         & new_unittest("geometry_molecular", geometry_molecular), &
         & new_unittest("gradient_cartesian", gradient_cartesian), &
         & new_unittest("gradient_charges", gradient_charges), &
         & new_unittest("gradient_molecular", gradient_molecular), &
         & new_unittest("gradient_ec", gradient_ec), &
         & new_unittest("gradient_ec_dipoles", gradient_ec_dipoles), &
         & new_unittest("gradient_ec_quadrupoles", gradient_ec_quadrupoles), &
         & new_unittest("gradient_drism_cartesian", gradient_drism_cartesian), &
         & new_unittest("gradient_drism_charges", gradient_drism_charges), &
         & new_unittest("gradient_drism_molecular", gradient_drism_molecular), &
         & new_unittest("gradient_drism_ec", gradient_drism_ec), &
         & new_unittest("aux_cartesian", aux_cartesian), &
         & new_unittest("aux_molecular", aux_molecular), &
         & new_unittest("aux_model", aux_model), &
         & new_unittest("aux_unlent", aux_unlent, should_fail=.true.)]
   end subroutine collect_moz_3d_response



   !> `make_uv3d_data` response for a lattice of the preconditioner
   subroutine lattice_tabulate(self, grid, response, error)
      class(lattice_source_type), intent(in) :: self
      class(moist_math_grid_3d_type), intent(in) :: grid
      type(uv3d_susceptibility_type), intent(out) :: response
      type(moist_error), allocatable, intent(out) :: error
      real(wp), allocatable :: sr(:, :), lr(:, :)
      complex(wp), allocatable :: uk(:, :)
      call make_uv3d_data(grid, response, sr, lr, uk)
   end subroutine lattice_tabulate



   subroutine equation_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call equation_case(1, error)
   end subroutine equation_cartesian

   subroutine equation_molecular(error)
      type(error_type), allocatable, intent(out) :: error
      call equation_case(2, error)
      if (.not. allocated(error)) call check_single_equation(error)
   end subroutine equation_molecular

   !> Verify the complete residual Jacobian, changing solvent response and plan tolerance
   subroutine check_single_equation(error)
      use, intrinsic :: iso_fortran_env, only: sp => real32
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_equation_type) :: eq
      type(uv3d_susceptibility_type) :: response
      real(wp), allocatable :: sr(:, :), lr(:, :), ref(:, :)
      complex(wp), allocatable :: uk(:, :)
      real(sp), allocatable :: x(:, :), dc(:, :), y(:, :)
      logical :: relaxed, ok
      integer :: i, j

      call make_uv3d_grid(2, grid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      select type (grid)
      type is (moist_math_grid_3d_molecular_type)
         call molecular_grid_set_kgrid(grid, 1.1_wp, err, nufft_tol=1.0e-7_wp)
      end select
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      call check_two_site_cycle(grid, response, sr, lr, uk, error)
      if (allocated(error)) return
      call check_adjoint_weight_range(grid, response, sr, lr, uk, error)
      if (allocated(error)) return
      allocate (ref, mold=sr)
      x = real(20.0_wp*sr, sp)
      dc = real(15.0_wp*lr, sp)
      allocate (y, mold=x)
      eq%nthreads = 2
      do i = 1, 3
         if (i == 2) then
            eq%jvp_tol = 0.0_wp
            response%values = 0.5_wp*response%values
         else if (i == 3) then
            ! This diagonal rounds to unity in FP32. Amplify its correction
            ! so that the final product is well resolved in both directions.
            response%values = 0.0_wp
            do j = 1, response%nv
               response%values(j, j, :) = 1.0_wp + 2.0_wp**(-26)
            end do
            dc = 2.0_sp**26
         end if
         call eq%setup(grid, response, uk, 1.7_wp, err)
         if (.not. allocated(err)) call eq%jvp(real(dc, wp)*real(x, wp), ref, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         ref = x - ref
         do j = 1, 3
            relaxed = j /= 2
            call eq%jvp_sp(dc, x, y, relaxed, ok)
            call check(error, ok .and. (relaxed .eqv. (j /= 2 .and. i == 1)), more="unexpected single plan selection")
            if (allocated(error)) return
            call check(error, all(abs(y - ref) <= merge(1.0e-2_wp, 1.0e-4_wp, relaxed)*maxval(abs(ref))), &
               & more="fused molecular Jacobian disagrees with reference")
            if (allocated(error)) return
         end do
         ! Nonuniform weights and nonsymmetric sites distinguish J from J^T.
         call eq%adjoint(real(x, wp), ref, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         ref = real(x, wp) - real(dc, wp)*ref
         relaxed = .true.
         call eq%jvp_sp(dc, x, y, relaxed, ok, transposed=.true.)
         call check(error, ok .and. .not. relaxed, more="transpose used a relaxed plan or failed")
         if (allocated(error)) return
         call check(error, maxval(abs(y - ref)) <= 1.0e-5_wp*maxval(abs(ref)), &
            & more="single transpose disagrees with double precision")
         if (allocated(error)) return
      end do
   end subroutine check_single_equation

   !> The two-site system needs neither a water layout nor a preset to use the FP32 cycle.
   subroutine check_two_site_cycle(grid, response, sr, lr, uk, error)
      class(moist_math_grid_3d_type), intent(in) :: grid
      type(uv3d_susceptibility_type), intent(in) :: response
      real(wp), intent(in) :: sr(:, :), lr(:, :)
      complex(wp), intent(in) :: uk(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      type(model_moz_3d_parameters_type) :: params
      type(lattice_source_type) :: source
      type(uv3d_aux_preconditioner_type) :: aux
      type(uv3d_problem_type) :: mixed, reference
      real(wp), parameter :: beta = 1.7_wp, rho(2) = [0.01_wp, 0.014_wp]
      real(wp) :: rmse, energy, ref_energy
      real(wp), parameter :: shift = 0.4_wp, tol = 1.0e-10_wp, large_seed = 1.0e180_wp
      real(wp), allocatable :: wr(:, :), wl(:, :), lambda(:, :), rhs(:, :), mu(:, :), saved(:, :)
      complex(wp), allocatable :: wk(:, :)
      integer :: niter
      logical :: converged

      call new_context(ctx, nthreads=2, verbosity=0)
      params%closure = "KH"
      params%tolerance = 1.0e-11_wp
      params%precond = "cartesian-aux"
      call aux%setup(grid, source, beta, 8, 4, 8, 0.005_wp, 2, err, precision=params%aux_precision, verify=params%aux_verify)
      if (.not. allocated(err)) call new_uv3d_problem(mixed, ctx, grid, response, sr, lr, uk, rho, beta, params, err)
      if (.not. allocated(err)) call mixed%solve(params%tolerance, params%maxiter, converged, rmse, niter, err, precond=aux)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. mixed%work%single_jvp > 0 .and. mixed%work%precision_retries == 0, &
         & more="two-site KH solve did not complete in mixed precision")
      if (allocated(error)) return

      ! Compare against an independent unpreconditioned FP64 solve.
      params%precond = "none"
      params%inner_precision = "fp64"
      call new_uv3d_problem(reference, ctx, grid, response, sr, lr, uk, rho, beta, params, err)
      if (.not. allocated(err)) call reference%solve(params%tolerance, params%maxiter, converged, rmse, niter, err)
      if (.not. allocated(err)) call reference%free_energy(ref_energy, err)
      if (.not. allocated(err)) call mixed%free_energy(energy, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. reference%work%single_jvp == 0, more="two-site FP64 control failed")
      if (allocated(error)) return
      call check(error, energy, ref_energy, thr=5.0e-12_wp, more="two-site mixed and double energies differ")
      if (allocated(error)) return
      call check(error, maxval(abs(mixed%tr - reference%tr)), 0.0_wp, thr=5.0e-10_wp, more="two-site fields differ")
      if (allocated(error)) return

      ! A pure moment objective gives a simple independent FP64 J^T lambda - rhs check.
      call mixed%response(shift, tol, wr, wl, wk, lambda, err, free_energy_weight=0.0_wp, precond=aux)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, mixed%work%adjoint_single_jvp > 0 .and. mixed%work%adjoint_precision_retries == 0 .and. &
         & mixed%work%adjoint_single_jvp == mixed%work%adjoint_krylov, more="FP32 adjoint cycle was bypassed")
      if (allocated(error)) return
      allocate (mu, mold=lambda)
      call mixed%equation%adjoint(lambda, mu, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      rhs = shift*spread(grid%w, 2, 2)*spread(rho, 1, grid%ngrid)*mixed%dcdt/beta
      call check(error, norm2(lambda - mixed%dcdt*mu - rhs) <= tol*norm2(rhs), more="FP64 transpose residual too large")
      if (allocated(error)) return

      ! The returned multiplier keeps the objective's scale. Reuse it for an ordinary seed.
      saved = lambda
      call mixed%response(large_seed*shift, tol, wr, wl, wk, lambda, err, free_energy_weight=0.0_wp, precond=aux)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, norm2(lambda/large_seed - saved) <= 5*tol*norm2(saved), more="large adjoint lost its scale")
      if (allocated(error)) return
      call mixed%response(shift, tol, wr, wl, wk, lambda, err, free_energy_weight=0.0_wp, precond=aux)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, norm2(lambda - saved) <= 5*tol*norm2(saved), more="large warm start changed the ordinary adjoint")
      if (allocated(error)) return

      ! Start partway to the solution so the warm transpose needs a correction.
      ! A short restart forces the regular solver to retry at the same iterate.
      lambda = 0.5_wp*saved
      mixed%solver%adjoint%restart = 1
      call mixed%response(shift, tol, wr, wl, wk, lambda, err, free_energy_weight=0.0_wp, precond=aux)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, mixed%work%adjoint_precision_retries == 1 .and. mixed%work%adjoint_single_jvp == 1 .and. &
         & mixed%work%adjoint_krylov > 1, more="adjoint restart did not retry in FP64")
      if (allocated(error)) return
      call check(error, norm2(lambda - saved) <= 5*tol*norm2(saved), more="adjoint retry changed the solution")
      if (allocated(error)) return

      ! Exhaust the warm attempt after one accepted FP32 step. Retrying cold
      ! must keep the product count without reporting a rejected direction.
      call mixed%solve(params%tolerance, 1, converged, rmse, niter, err, precond=aux, guess=lr)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, niter == 2 .and. mixed%work%single_jvp > 0 .and. mixed%work%precision_retries == 0 .and. &
         & mixed%work%full_jvp + mixed%work%relaxed_jvp > mixed%work%single_jvp, &
         & more="cold retry must use FP64 and preserve the successful warm FP32 work")
   end subroutine check_two_site_cycle

   !> The transpose restricts Krylov vectors with inverse quadrature weights.
   !> Even a normalized direction can exceed FP32 on the auxiliary lattice.
   subroutine check_adjoint_weight_range(grid, response, sr, lr, uk, error)
      use, intrinsic :: ieee_exceptions, only: ieee_flag_type, ieee_get_flag, ieee_set_flag, ieee_overflow, ieee_invalid
      class(moist_math_grid_3d_type), intent(in) :: grid
      type(uv3d_susceptibility_type), intent(in) :: response
      real(wp), intent(in) :: sr(:, :), lr(:, :)
      complex(wp), intent(in) :: uk(:, :)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      class(moist_math_grid_3d_type), allocatable :: scaled
      type(model_moz_3d_parameters_type) :: params
      type(lattice_source_type) :: source
      type(uv3d_aux_preconditioner_type) :: aux
      type(uv3d_aux_statistics_type) :: before, after
      type(uv3d_problem_type) :: problem
      type(ieee_flag_type), parameter :: flags(*) = [ieee_overflow, ieee_invalid]
      real(wp), parameter :: beta = 1.7_wp, rho(2) = [0.01_wp, 0.014_wp], shift = 0.4_wp, tol = 1.0e-10_wp
      real(wp), allocatable :: wr(:, :), wl(:, :), lambda(:, :), mu(:, :), rhs(:, :)
      complex(wp), allocatable :: wk(:, :)
      real(wp) :: rmse
      integer :: niter
      logical :: converged, previous(size(flags)), raised(size(flags))

      ! IEEE flags are thread-local.
      call new_context(ctx, nthreads=1, verbosity=0)
      allocate (scaled, source=grid)
      scaled%nthreads = 1
      scaled%w = 1.0e-50_wp*grid%w
      params%closure = "KH"
      params%precond = "cartesian-aux"
      call aux%setup(scaled, source, beta, 8, 4, 8, 0.005_wp, 1, err)
      if (.not. allocated(err)) call new_uv3d_problem(problem, ctx, scaled, response, sr, lr, uk, rho, beta, params, err)
      if (.not. allocated(err)) call problem%solve(tol, params%maxiter, converged, rmse, niter, err, precond=aux)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged, more="KH solve with small quadrature weights failed")
      if (allocated(error)) return

      before = aux%statistics()
      call ieee_get_flag(flags, previous)
      call ieee_set_flag(flags, .false.)
      call problem%response(shift, tol, wr, wl, wk, lambda, err, free_energy_weight=0.0_wp, precond=aux)
      call ieee_get_flag(flags, raised)
      call ieee_set_flag(flags, previous)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, .not. any(raised), more="transpose with small quadrature weights raised overflow or invalid")
      if (allocated(error)) return
      after = aux%statistics()
      call check(error, after%napply > before%napply .and. all(after%nfallback == before%nfallback), &
         & more="expected a successful auxiliary transpose solve with small weights")
      if (allocated(error)) return
      allocate (mu, mold=lambda)
      call problem%equation%adjoint(lambda, mu, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      rhs = shift*spread(scaled%w, 2, 2)*spread(rho, 1, scaled%ngrid)*problem%dcdt/beta
      call check(error, norm2(lambda - problem%dcdt*mu - rhs) <= tol*norm2(rhs), &
         & more="small-weight transpose residual too large")
   end subroutine check_adjoint_weight_range

   !> Grow the restart on one grid, then reuse the same FP32 cycle on a larger grid.
   !>
   !> @param[out] error  Test failure
   subroutine single_cycle_reuse(error)
      use, intrinsic :: iso_fortran_env, only: sp => real32
      use moist_model_moz_3d_single, only: uv3d_single_cycle_type
      use test_helpers, only: get_test_water
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(structure_type) :: mol
      type(moist_math_grid_atomic_recipe_type) :: recipe
      type(moist_math_grid_3d_molecular_type) :: grid
      type(uv3d_susceptibility_type) :: response
      type(lattice_source_type) :: source
      type(uv3d_equation_type), target :: eq
      type(uv3d_aux_preconditioner_type), target :: aux
      type(uv3d_single_cycle_type) :: cycle
      real(wp), allocatable, target :: dc(:, :)
      real(wp), allocatable :: field(:, :), rhs(:), delta(:), dt(:, :)
      complex(wp), allocatable :: uk(:, :)
      ! The one-step relative residual is about 5e-4 on both grids.
      real(wp), parameter :: eta = 1.0e-4_wp
      real(wp), parameter :: scales(*) = [1.0_wp, 1.0e25_wp, 1.0e-25_wp]
      real(wp) :: slope, saved
      integer :: nrad, steps, previous_size, i
      logical :: ok

      call get_test_water(mol)
      eq%nthreads = 2
      cycle%equation => eq
      cycle%aux => aux
      previous_size = 0
      do nrad = 7, 8
         call get_qc_handymod_recipe(recipe, err, nrad=nrad, degree=5, rmax=4.0_wp)
         if (.not. allocated(err)) call new_molecular_point_grid(grid, err, recipe=recipe, dr=1.1_wp, nufft_tol=1.0e-7_wp)
         if (.not. allocated(err)) call grid%update(mol, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, grid%ngrid > previous_size, more="FP32 reuse test needs a larger field")
         if (allocated(error)) return
         previous_size = grid%ngrid

         call make_uv3d_data(grid, response, field, dc, uk)
         call eq%setup(grid, response, uk, 1.7_wp, err)
         if (.not. allocated(err)) call aux%setup(grid, source, 1.7_wp, 8, 4, 8, 0.005_wp, 2, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         dc = 15.0_wp*dc
         cycle%derivative => dc
         call aux%attach()
         call aux%refresh(dc)
         rhs = reshape(field, [size(field)])
         allocate (delta(size(rhs)), dt(grid%ngrid, response%nv))
         if (nrad == 7) then
            ! Direct callers may omit allow_relaxed, even for a loose cycle.
            call cycle%solve(rhs, delta, 1, 0.95_wp, .true., steps, slope, ok)
            call check(error, ok .and. steps == 1 .and. cycle%full == 1 .and. cycle%relaxed == 0, &
               & more="an unbound relaxation flag should select the full plan")
            if (allocated(error)) return

            ! Check the cycle's own range guard before refreshing the lattice.
            saved = dc(1, 1)
            dc(1, 1) = 2.0_wp*real(huge(1.0_sp), wp)
            call cycle%solve(rhs, delta, 1, 0.95_wp, .true., steps, slope, ok)
            call check(error, .not. ok .and. steps == 0, more="oversized FP32 derivative reached Arnoldi")
            if (allocated(error)) return
            call aux%refresh(dc)
            call check(error, .not. aux%can_apply_sp(), more="oversized derivative allowed FP32 lattice products")
            if (allocated(error)) return
            dc(1, 1) = saved
            call aux%refresh(dc)
            call check(error, aux%can_apply_sp(), more="FP32 lattice stayed disabled after a safe refresh")
            if (allocated(error)) return
         end if
         ! Include scales whose squared norms overflow or underflow in FP32.
         do i = 1, size(scales)
            call cycle%solve(scales(i)*rhs, delta, 30, eta, .true., steps, slope, ok)
            call check(error, ok .and. steps > 1 .and. .not. cycle%failed, more="resized FP32 cycle failed")
            if (allocated(error)) return
            call check(error, abs(slope/scales(i)**2/dot_product(rhs, rhs) + 1.0_wp) < 1.0e-5_wp, &
               & more="FP32 cycle lost the scale of the slope")
            if (allocated(error)) return
            ! Recompute the true residual with the double-precision operator.
            delta = delta/scales(i)
            call eq%jvp(dc*reshape(delta, shape(field)), dt, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, norm2(reshape(delta, shape(field)) - dt - field) <= eta*norm2(field), &
               & more="resized FP32 cycle missed its residual target")
            if (allocated(error)) return
         end do
         call aux%detach()
         deallocate (delta, dt)
      end do
   end subroutine single_cycle_reuse

   !> Equation dot identities, complex tail finite differences and J^T pairing.
   subroutine equation_case(kind, error)
      integer, intent(in) :: kind
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response, regular
      type(uv3d_equation_type) :: eq, plus, minus
      type(uv3d_problem_type), target :: problem
      type(uv3d_evaluator_type) :: evaluator
      type(model_moz_3d_parameters_type) :: params
      real(wp), allocatable :: sr(:, :), lr(:, :), v(:, :), seed(:, :), jv(:, :), wc(:, :), tp(:, :), tm(:, :)
      real(wp), allocatable :: flat(:), other(:), out(:), adj(:)
      complex(wp), allocatable :: uk(:, :), du(:, :), wk(:, :)
      real(wp) :: lhs, rhs
      real(wp), parameter :: eps = 1.0e-4_wp, beta = 1.7_wp
      logical :: feasible
      integer :: route, i, col
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      call make_uv3d_grid(kind, grid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      regular = response
      deallocate (regular%charge_response)
      allocate (v, seed, jv, wc, tp, tm, mold=sr)
      allocate (du, mold=uk)
      do col = 1, 2
         do i = 1, grid%ngrid
            v(i, col) = sin(0.17_wp*i + col)
            seed(i, col) = cos(0.23_wp*i*col)
         end do
         do i = 1, grid%npts_k
            du(i, col) = cmplx(cos(0.31_wp*i*col), sin(0.19_wp*i + col), wp)
         end do
      end do
      do route = 1, 2
         if (route == 1) then
            call eq%setup(grid, regular, uk, beta, err)
            if (.not. allocated(err)) call plus%setup(grid, regular, uk + eps*du, beta, err)
            if (.not. allocated(err)) call minus%setup(grid, regular, uk - eps*du, beta, err)
         else
            call eq%setup(grid, response, uk, beta, err)
            if (.not. allocated(err)) call plus%setup(grid, response, uk + eps*du, beta, err)
            if (.not. allocated(err)) call minus%setup(grid, response, uk - eps*du, beta, err)
         end if
         call check(error, .not. eq%supports_jvp_sp(), more="Cartesian or tight transform accepted single precision")
         if (allocated(error)) return
         if (.not. allocated(err)) call eq%jvp(v, jv, err)
         if (.not. allocated(err)) call eq%adjoint(seed, wc, err, wk=wk)
         if (.not. allocated(err)) call plus%map(sr, tp, err)
         if (.not. allocated(err)) call minus%map(sr, tm, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         lhs = sum(seed*jv)
         rhs = sum(wc*v)
         call check(error, lhs, rhs, thr=2.0e-9_wp*max(1.0_wp, abs(lhs)), more="equation transpose")
         if (allocated(error)) return
         lhs = sum(seed*(tp - tm))/(2.0_wp*eps)
         rhs = real(sum(conjg(wk)*du), wp)
         call check(error, lhs, rhs, thr=2.0e-8_wp*max(1.0_wp, abs(lhs)), more="complex tail transpose")
         if (allocated(error)) return
      end do
      call new_uv3d_problem(problem, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], beta, params, err)
      if (.not. allocated(err)) call problem%equation%map(problem%cr, problem%tr, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      flat = reshape(v, [size(v)])
      other = reshape(seed, [size(seed)])
      allocate (out, adj, mold=flat)
      out = 1.0_wp
      call evaluator%jvp(flat, out, feasible, err)
      call check(error, allocated(err) .and. .not. feasible .and. all(out == 0.0_wp), &
         & more="an unbound Jacobian product must return a zero field")
      if (allocated(error)) return
      deallocate (err)
      evaluator%problem => problem
      adj = 1.0_wp
      call evaluator%adjoint(other, adj, feasible, err)
      call check(error, allocated(err) .and. .not. feasible .and. all(adj == 0.0_wp), &
         & more="a transpose without a linearization must return a zero field")
      if (allocated(error)) return
      deallocate (err)
      if (.not. allocated(err)) then
         call evaluator%linearize(problem%tr, feasible, err)
      end if
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, feasible, more="initial UV linearization is infeasible")
      if (allocated(error)) return
      out = 1.0_wp
      call evaluator%jvp(flat(:size(flat) - 1), out, feasible, err)
      call check(error, allocated(err) .and. .not. feasible .and. all(out == 0.0_wp), &
         & more="a Jacobian product with a wrong size must return a zero field")
      if (allocated(error)) return
      deallocate (err)
      call evaluator%jvp(flat, out, feasible, err)
      if (.not. allocated(err)) call evaluator%adjoint(other, adj, feasible, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      lhs = sum(other*out)
      rhs = sum(flat*adj)
      call check(error, lhs, rhs, thr=2.0e-9_wp*max(1.0_wp, abs(lhs)), more="closure and equation J transpose")
      call ctx%delete()
   end subroutine equation_case

   subroutine tables_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call tables_case(1, error)
   end subroutine tables_cartesian

   subroutine tables_molecular(error)
      type(error_type), allocatable, intent(out) :: error
      call tables_case(2, error)
   end subroutine tables_molecular

   !> Check response consistency with nonuniform stored Cartesian weights
   !>
   !> @param[out] error Test failure
   subroutine tables_weighted_cartesian(error)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      call tables_case(4, error)
   end subroutine tables_weighted_cartesian

   !> Check response consistency with modified stored molecular weights
   !>
   !> @param[out] error Test failure
   subroutine tables_weighted_molecular(error)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      call tables_case(3, error)
   end subroutine tables_weighted_molecular

   !> All closures, all tables (real and imaginary k seeds), varied energy and
   !> moment seeds, warm starts and a zero objective, against converged energies.
   subroutine tables_case(kind, error)
      integer, intent(in) :: kind
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response
      type(uv3d_problem_type) :: problem
      type(model_moz_3d_parameters_type) :: params
      character(len=4), parameter :: closures(5) = ["HNC ", "KH  ", "PSE2", "PSE3", "PSE4"]
      real(wp), parameter :: shifts(4) = [0.0_wp, 0.7_wp, 0.4_wp, 0.7_wp]
      real(wp), parameter :: weights(4) = [1.0_wp, 1.0_wp, 2.5_wp, 0.0_wp]
      real(wp), parameter :: beta = 1.7_wp
      real(wp), allocatable :: sr(:, :), lr(:, :), wr(:, :), wl(:, :), lambda(:, :), direction(:, :)
      real(wp), allocatable :: vs(:, :), vl(:, :), old_wr(:, :), old_wl(:, :)
      complex(wp), allocatable :: uk(:, :), wk(:, :), dk(:, :), vk(:, :), old_wk(:, :)
      real(wp) :: gp, gm, dp, dm, fd, dot, dots(4, size(shifts)), max_error, eps
      integer :: ic, is, itab, i, col
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      call make_uv3d_grid(kind, grid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      ! Keep the weighted Cartesian KH stencil local to its closure branch
      eps = 1.0e-4_wp
      if (kind == 4) eps = 1.0e-5_wp
      allocate (direction, mold=sr)
      allocate (dk, mold=uk)
      do col = 1, 2
         do i = 1, grid%ngrid
            direction(i, col) = sin(0.17_wp*i + col)
         end do
         do i = 1, grid%npts_k
            dk(i, col) = cmplx(cos(0.23_wp*i + col), sin(0.31_wp*i*col), wp)
         end do
      end do
      params%tolerance = 1.0e-12_wp
      max_error = 0.0_wp
      params%solver%jfnk%restart = 12
      params%solver%adjoint%restart = 9
      params%solver%adjoint%max_krylov = 50
      do ic = 1, size(closures)
         params%closure = trim(closures(ic))
         ! All seeds use the same primal. Contract each response before the
         ! displaced solves replace the problem, then reuse both differences.
         call solve_terms(sr, lr, uk, gp, dp)
         if (allocated(error)) return
         do is = 1, size(shifts)
            call problem%response(shifts(is), 1.0e-10_wp, wr, wl, wk, lambda, err, free_energy_weight=weights(is))
            if (allocated(err)) then
               write (*, "(a,a,a,i0)") "  response failed for ", trim(closures(ic)), ", seed=", is
            end if
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, problem%solver%workspace%capacity() == 12, &
               & more="3D response ignored its configured restart")
            if (allocated(error)) return
            dots(1, is) = sum(wr*direction)
            dots(2, is) = sum(wl*direction)
            dots(3, is) = real(sum(conjg(wk)*real(dk, wp)), wp)
            dots(4, is) = real(sum(conjg(wk)*cmplx(0.0_wp, 1.0_wp, wp)*aimag(dk)), wp)
         end do
         call check(error, maxval(abs(dots(:, 2) - dots(:, 1) - dots(:, 4))), 0.0_wp, &
            & thr=1.0e-8_wp*max(1.0e-3_wp, maxval(abs(dots))), more="raw + moment table adjoints differ")
         if (allocated(error)) return
         do itab = 1, 4
            vs = sr
            vl = lr
            vk = uk
            select case (itab)
            case (1)
               vs = sr + eps*direction
            case (2)
               vl = lr + eps*direction
            case (3)
               vk = uk + eps*real(dk, wp)
            case default
               vk = uk + cmplx(0.0_wp, eps, wp)*aimag(dk)
            end select
            call solve_terms(vs, vl, vk, gp, dp)
            if (allocated(error)) return
            select case (itab)
            case (1)
               vs = sr - eps*direction
            case (2)
               vl = lr - eps*direction
            case (3)
               vk = uk - eps*real(dk, wp)
            case default
               vk = uk - cmplx(0.0_wp, eps, wp)*aimag(dk)
            end select
            call solve_terms(vs, vl, vk, gm, dm)
            if (allocated(error)) return
            do is = 1, size(shifts)
               dot = dots(itab, is)
               fd = (weights(is)*(gp - gm) + shifts(is)*(dp - dm)/beta)/(2.0_wp*eps)
               max_error = max(max_error, abs(fd - dot)/max(1.0e-3_wp, abs(fd)))
               call check(error, dot, fd, thr=2.0e-6_wp*max(1.0e-3_wp, abs(fd)), &
                  & more=trim(closures(ic))//" potential-table energy response")
               if (allocated(error)) return
            end do
         end do
      end do
      call solve_terms(sr, lr, uk, gp, dp)
      if (allocated(error)) return
      old_wr = wr
      old_wl = wl
      old_wk = wk
      call problem%response(shifts(4), 1.0e-10_wp, wr, wl, wk, lambda, err, free_energy_weight=weights(4))
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, maxval(abs(wr - old_wr)) + maxval(abs(wl - old_wl)) + maxval(abs(wk - old_wk)) &
         & <= 1.0e-8_wp*max(1.0e-3_wp, maxval(abs(old_wr))), more="warm-started response differs")
      if (allocated(error)) return
      ! Squaring a very small coefficient in an unscaled residual norm would
      ! incorrectly accept a zero adjoint. Compare in the original units.
      call problem%response(1.0e-180_wp*shifts(4), 1.0e-10_wp, wr, wl, wk, lambda, err, free_energy_weight=0.0_wp)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, maxval(abs(wr/1.0e-180_wp - old_wr)) + maxval(abs(wl/1.0e-180_wp - old_wl)) &
         & + maxval(abs(wk/1.0e-180_wp - old_wk)) <= 1.0e-8_wp*max(1.0e-3_wp, maxval(abs(old_wr))), &
         & more="tiny moment response lost the implicit contribution")
      if (allocated(error)) return
      call problem%response(0.0_wp, 1.0e-10_wp, wr, wl, wk, lambda, err, free_energy_weight=0.0_wp)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, maxval(abs(wr)) + maxval(abs(wl)) + maxval(abs(wk)) + maxval(abs(lambda)), 0.0_wp, &
         & thr=1.0e-25_wp, more="zero objective has nonzero adjoints")
      if (allocated(error)) return
      if (kind == 1 .or. kind == 2) then
         ! With zero tails and a diagonal susceptibility the raw analytic
         ! multiplier solves the transpose equation for both grid types.
         response%values(1, 2, :) = 0.0_wp
         response%values(2, 1, :) = 0.0_wp
         lr = 0.0_wp
         uk = 0.0_wp
         call solve_terms(sr, lr, uk, gp, dp)
         if (allocated(error)) return
         deallocate (lambda)
         call problem%response(0.0_wp, 1.0e-10_wp, wr, wl, wk, lambda, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, problem%work%adjoint_krylov == 0 .and. problem%work%adjoint_products == 1, &
            & more="analytic multiplier should need just one true residual check")
         if (allocated(error)) return
         do col = 1, size(wr, 2)
            call check(error, maxval(abs(wr(:, col) - problem%rho(col)*grid%w* &
               & (1.0_wp + problem%tr(:, col) + problem%cr(:, col)))), 0.0_wp, thr=1.0e-10_wp, &
               & more="unsplit analytic response differs from the distribution function")
            if (allocated(error)) return
         end do
      end if
      write (*, "(a,i0,a,es12.4)") "  3D table FD grid=", kind, " max scaled error=", max_error
      call ctx%delete()

   contains

      subroutine solve_terms(t_sr, t_lr, t_k, g, d)
         real(wp), intent(in) :: t_sr(:, :), t_lr(:, :)
         complex(wp), intent(in) :: t_k(:, :)
         real(wp), intent(out) :: g, d
         logical :: converged
         real(wp) :: rmse
         integer :: niter
         call new_uv3d_problem(problem, ctx, grid, response, t_sr, t_lr, t_k, [0.01_wp, 0.014_wp], &
            & beta, params, err)
         if (.not. allocated(err)) call problem%solve(params%tolerance, params%maxiter, converged, rmse, niter, err)
         if (.not. allocated(err)) then
            if (.not. converged) then
               call test_failed(error, "3D UV solve of the finite-difference test did not converge")
               return
            end if
            call problem%free_energy(g, err)
         end if
         if (.not. allocated(err)) call problem%direct_moment(d, err)
         call check_moist_error(error, err)
      end subroutine solve_terms

   end subroutine tables_case

   subroutine scf_tables_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call scf_tables_case(1, error)
   end subroutine scf_tables_cartesian

   subroutine scf_tables_molecular(error)
      type(error_type), allocatable, intent(out) :: error
      call scf_tables_case(2, error)
   end subroutine scf_tables_molecular

   !> Changing both parts of the tail preserves physical t and converges to cold references.
   !> All closures and solvers, fixed Cartesian/molecular grids and retained JFNK storage are exercised.
   subroutine scf_tables_case(kind, error)
      integer, intent(in) :: kind
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response
      type(uv3d_problem_type) :: warm, cold
      type(model_moz_3d_parameters_type) :: params
      type(moist_model_moz_solver_statistics_type) :: before, after
      character(len=4), parameter :: closures(9) = ["HNC ", "KH  ", "PSE2", "PSE3", "PSE4", "KH  ", "KH  ", "KH  ", &
         & "KH  "]
      character(len=6), parameter :: solvers(9) = ["JFNK  ", "JFNK  ", "JFNK  ", "JFNK  ", "JFNK  ", &
         & "PICARD", "DIIS  ", "HYBRID", "JFNK  "]
      real(wp), allocatable :: sr(:, :), lr(:, :), changed_sr(:, :), changed_lr(:, :)
      real(wp), allocatable :: previous_t(:, :), previous_lr(:, :)
      complex(wp), allocatable :: uk(:, :), changed_k(:, :)
      real(wp), parameter :: beta = 1.7_wp
      real(wp) :: rmse, ew, ec
      logical :: converged, kept
      !> Workspace allocation stamp before an SCF update
      integer(int64) :: stamp
      integer :: ic, step, nw, nc, warm_steps, cold_steps
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      call make_uv3d_grid(kind, grid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      params%tolerance = 1.0e-12_wp
      params%solver%jfnk%restart = 8
      params%solver%picard%damping = 0.5_wp
      warm_steps = 0
      cold_steps = 0
      do ic = 1, size(closures)
         params%closure = closures(ic)
         params%solver%name = solvers(ic)
         ! The last case is exact Newton: exact products and a tight fixed forcing term
         if (ic == size(closures)) then
            params%solver%jfnk%use_exact_jvp = .true.
            params%solver%jfnk%eta0 = 1.0e-8_wp
            params%solver%jfnk%eta_min = 1.0e-8_wp
            params%solver%jfnk%eta_max = 1.0e-8_wp
            params%solver%jfnk%alpha_max = 1.0_wp
         end if
         call new_uv3d_problem(warm, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], beta, params, err)
         if (.not. allocated(err)) call warm%solve(params%tolerance, params%maxiter, converged, rmse, nw, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, converged, more="initial SCF table solve did not converge")
         if (allocated(error)) return
         previous_lr = lr
         do step = 1, 3
            changed_sr = sr*(1.0_wp + 0.01_wp*step)
            changed_lr = lr*(1.0_wp + 0.02_wp*step)
            changed_k = uk*(1.0_wp + 0.02_wp*step)
            previous_t = warm%tr
            before = warm%solver%get_statistics()
            if (params%solver%name == "JFNK") then
               ! A rebuilt or reset workspace gets a new allocation stamp
               call check(error, allocated(warm%solver%workspace), more="JFNK storage released after solve")
               if (allocated(error)) return
               stamp = warm%solver%workspace%allocation_stamp()
            end if
            call warm%update_potential(changed_sr, changed_lr, changed_k, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, maxval(abs(warm%tr - previous_t - beta*(previous_lr - changed_lr))), &
               & 0.0_wp, thr=1.0e-14_wp, more="Ng update did not preserve physical t")
            if (allocated(error)) return
            call warm%solve(params%tolerance, params%maxiter, converged, rmse, nw, err, reuse_initial_guess=.true.)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, converged .and. rmse < params%tolerance, more="warm SCF table solve did not converge")
            if (allocated(error)) return
            after = warm%solver%get_statistics()
            if (params%solver%name == "JFNK") then
               kept = .false.
               if (allocated(warm%solver%workspace)) kept = warm%solver%workspace%allocation_stamp() == stamp
               call check(error, after%nresidual > before%nresidual .and. kept, &
                  & more="SCF update rebuilt or reset JFNK storage")
               if (allocated(error)) return
            end if
            call new_uv3d_problem(cold, ctx, grid, response, changed_sr, changed_lr, changed_k, &
               & [0.01_wp, 0.014_wp], beta, params, err)
            if (.not. allocated(err)) call cold%solve(params%tolerance, params%maxiter, converged, rmse, nc, err)
            if (.not. allocated(err)) call warm%free_energy(ew, err)
            if (.not. allocated(err)) call cold%free_energy(ec, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, converged, more="cold SCF reference did not converge")
            if (allocated(error)) return
            call check(error, ew, ec, thr=5.0e-12_wp, more="warm and cold SCF energies differ")
            if (allocated(error)) return
            call check(error, maxval(abs(warm%tr - cold%tr)), 0.0_wp, thr=5.0e-10_wp, more="SCF t fields differ")
            if (allocated(error)) return
            call check(error, maxval(abs(warm%cr - cold%cr)), 0.0_wp, thr=5.0e-10_wp, more="SCF c fields differ")
            if (allocated(error)) return
            warm_steps = warm_steps + nw
            cold_steps = cold_steps + nc
            previous_lr = changed_lr
         end do
      end do
      write (*, "(a,2i6)") "  SCF table outer iterations warm/cold=", warm_steps, cold_steps
      call ctx%delete()
   end subroutine scf_tables_case

   !> Invalid guesses, a failed feasible warm attempt, rejected updates and recovery.
   subroutine scf_fallback(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response
      type(uv3d_problem_type) :: problem
      type(model_moz_3d_parameters_type) :: params
      real(wp), allocatable :: sr(:, :), lr(:, :), old_t(:, :), bad_sr(:, :)
      real(wp), allocatable :: wr(:, :), wl(:, :), lambda(:, :)
      complex(wp), allocatable :: wk(:, :)
      complex(wp), allocatable :: uk(:, :)
      real(wp) :: rmse
      logical :: converged
      integer :: i, niter
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      call make_uv3d_grid(1, grid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      ! Identity chi makes T independent of c. The cold field has exactly zero residual.
      response%values = 0.0_wp
      do i = 1, size(response%values, 3)
         response%values(1, 1, i) = 1.0_wp
         response%values(2, 2, i) = 1.0_wp
      end do
      params%closure = "KH"
      params%solver%name = "PICARD"
      call new_uv3d_problem(problem, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], 1.7_wp, params, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call problem%response(0.0_wp, 1.0e-10_wp, wr, wl, wk, lambda, err)
      call check(error, allocated(err), more="response before a primal solve was accepted")
      if (allocated(error)) return
      deallocate (err)
      if (.not. allocated(err)) call problem%solve(1.0e-12_wp, 2, converged, rmse, niter, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged, more="fallback reference did not converge")
      if (allocated(error)) return
      old_t = problem%tr
      call problem%update_potential(sr, lr, uk, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call problem%response(0.0_wp, 1.0e-10_wp, wr, wl, wk, lambda, err)
      call check(error, allocated(err), more="retained warm guess was accepted as a current solution")
      if (allocated(error)) return
      call problem%update_potential(sr, lr, uk(:, :1), err)
      call check(error, allocated(err) .and. all(problem%tr == old_t), more="invalid update damaged the kept fields")
      if (allocated(error)) return
      deallocate (err)
      problem%tr(1, 1) = ieee_value(0.0_wp, ieee_quiet_nan)
      call problem%solve(1.0e-12_wp, 2, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter == 1 .and. all(problem%tr == old_t), more="nonfinite guess did not fall back")
      if (allocated(error)) return
      problem%tr = old_t + 1000.0_wp
      call problem%solve(1.0e-12_wp, 2, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter == 3 .and. all(problem%tr == old_t), more="failed warm solve did not retry cold")
      if (allocated(error)) return
      bad_sr = sr
      bad_sr(1, 1) = ieee_value(0.0_wp, ieee_quiet_nan)
      call problem%update_potential(bad_sr, lr, uk, err)
      if (.not. allocated(err)) call problem%solve(1.0e-12_wp, 2, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check(error, allocated(err) .and. .not. converged, more="invalid cold and warm potentials were accepted")
      if (allocated(error)) return
      deallocate (err)
      call problem%response(0.0_wp, 1.0e-10_wp, wr, wl, wk, lambda, err)
      call check(error, allocated(err), more="response after a failed solve was accepted")
      if (allocated(error)) return
      call problem%update_potential(sr, lr, uk, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call problem%response(0.0_wp, 1.0e-10_wp, wr, wl, wk, lambda, err)
      call check(error, allocated(err), more="stale response after changing tables was accepted")
      if (allocated(error)) return
      deallocate (err)
      if (.not. allocated(err)) call problem%solve(1.0e-12_wp, 2, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter == 1 .and. all(problem%tr == old_t), more="failed solve poisoned recovery")
      if (allocated(error)) return
      call problem%response(0.0_wp, 1.0e-10_wp, wr, wl, wk, lambda, err)
      call check_moist_error(error, err)
      call ctx%delete()
   end subroutine scf_fallback

   !> Both cold starts solve the same equations and retain warm-start semantics
   subroutine cold_guesses(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response
      type(uv3d_problem_type) :: cs0, ts0
      type(model_moz_3d_parameters_type) :: params
      character(len=4), parameter :: closures(4) = ["KH  ", "HNC ", "PSE3", "KH  "]
      character(len=6), parameter :: solvers(4) = ["JFNK  ", "JFNK  ", "DIIS  ", "PICARD"]
      real(wp), allocatable :: sr(:, :), lr(:, :), wcs(:, :), lcs(:, :), acs(:, :)
      real(wp), allocatable :: wts(:, :), lts(:, :), ats(:, :)
      complex(wp), allocatable :: uk(:, :), kcs(:, :), kts(:, :)
      real(wp) :: rmse, ecs, ets, dcs, dts
      integer :: kind, ic, niter
      logical :: converged
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      params%solver%picard%damping = 0.5_wp
      params%solver%jfnk%restart = 8
      do kind = 1, 2
         call make_uv3d_grid(kind, grid, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call make_uv3d_data(grid, response, sr, lr, uk)
         do ic = 1, size(closures)
            params%closure = closures(ic)
            params%solver%name = solvers(ic)
            params%cold_guess = "cs0"
            call new_uv3d_problem(cs0, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], 1.7_wp, params, err)
            if (.not. allocated(err)) call cs0%solve(1.0e-12_wp, 128, converged, rmse, niter, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, converged, more="cs0 reference did not converge")
            if (allocated(error)) return
            params%cold_guess = "TS0"
            call new_uv3d_problem(ts0, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], 1.7_wp, params, err)
            if (.not. allocated(err)) call ts0%solve(1.0e-12_wp, 128, converged, rmse, niter, err)
            if (.not. allocated(err)) call cs0%free_energy(ecs, err)
            if (.not. allocated(err)) call ts0%free_energy(ets, err)
            if (.not. allocated(err)) call cs0%direct_moment(dcs, err)
            if (.not. allocated(err)) call ts0%direct_moment(dts, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, converged, more="ts0 solve did not converge")
            if (allocated(error)) return
            call check(error, ecs, ets, thr=5.0e-12_wp, more="cold-guess energies differ")
            if (allocated(error)) return
            call check(error, dcs, dts, thr=5.0e-12_wp, more="cold-guess direct moments differ")
            if (allocated(error)) return
            call check(error, maxval(abs(cs0%tr - ts0%tr)), 0.0_wp, thr=5.0e-10_wp, more="cold-guess t fields differ")
            if (allocated(error)) return
            call check(error, maxval(abs(cs0%cr - ts0%cr)), 0.0_wp, thr=5.0e-10_wp, more="cold-guess c fields differ")
            if (allocated(error)) return
            if (ic == 1) then
               if (allocated(acs)) deallocate (acs, ats)
               call cs0%response(0.04_wp, 1.0e-11_wp, wcs, lcs, kcs, acs, err)
               if (.not. allocated(err)) call ts0%response(0.04_wp, 1.0e-11_wp, wts, lts, kts, ats, err)
               call check_moist_error(error, err)
               if (allocated(error)) return
               call check(error, maxval(abs(wcs - wts)), 0.0_wp, thr=5.0e-10_wp, more="cold-guess SR responses differ")
               if (allocated(error)) return
               call check(error, maxval(abs(lcs - lts)), 0.0_wp, thr=5.0e-10_wp, more="cold-guess LR responses differ")
               if (allocated(error)) return
               call check(error, maxval(abs(kcs - kts)), 0.0_wp, thr=5.0e-10_wp, more="cold-guess k responses differ")
               if (allocated(error)) return
            end if
            ! A valid retained solution takes precedence over ts0 and is accepted without iterations.
            call ts0%solve(1.0e-12_wp, 1, converged, rmse, niter, err, reuse_initial_guess=.true.)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, converged .and. niter == 0, more="ts0 displaced a valid warm guess")
            if (allocated(error)) return
         end do
      end do
      params%cold_guess = "unknown"
      call new_uv3d_problem(ts0, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], 1.7_wp, params, err)
      call check(error, allocated(err), more="standalone constructor accepted an unknown cold guess")
      if (allocated(error)) return
      call ctx%delete()
      call ts0_fallback(error)
   end subroutine cold_guesses

   !> A failed warm attempt and an infeasible guess both recover through ts0
   subroutine ts0_fallback(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response
      type(uv3d_problem_type) :: problem
      type(model_moz_3d_parameters_type) :: params
      real(wp), allocatable :: sr(:, :), lr(:, :), reference(:, :)
      complex(wp), allocatable :: uk(:, :)
      real(wp) :: rmse
      integer :: i, niter, cold_steps
      logical :: converged
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      call make_uv3d_grid(1, grid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      response%values = 0.0_wp
      do i = 1, size(response%values, 3)
         response%values(1, 1, i) = 1.0_wp
         response%values(2, 2, i) = 1.0_wp
      end do
      params%closure = "KH"
      params%cold_guess = "ts0"
      params%solver%name = "PICARD"
      params%solver%picard%damping = 0.5_wp
      call new_uv3d_problem(problem, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], 1.7_wp, params, err)
      if (.not. allocated(err)) call problem%solve(1.0e-8_wp, 32, converged, rmse, cold_steps, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. cold_steps > 1, more="ts0 fallback reference did not converge")
      if (allocated(error)) return
      reference = problem%tr
      problem%tr = reference + 1.0e8_wp
      call problem%solve(1.0e-8_wp, 32, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter == 32 + cold_steps, more="failed warm solve did not retry the selected ts0 path")
      if (allocated(error)) return
      call check(error, maxval(abs(problem%tr - reference)), 0.0_wp, thr=1.0e-13_wp, more="ts0 retry changed the cold solution")
      if (allocated(error)) return
      problem%tr(1, 1) = ieee_value(0.0_wp, ieee_quiet_nan)
      call problem%solve(1.0e-8_wp, 32, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter == cold_steps, more="infeasible warm guess did not start from ts0")
      if (allocated(error)) return

      ! At fixed geometry a large change can leave a finite but unusable HNC field.
      ! With the identity response, Picard halves the distance on every step.
      params%closure = "HNC"
      params%closure_ramp = .true.
      call new_uv3d_problem(problem, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], 1.7_wp, params, err)
      if (.not. allocated(err)) call problem%solve(1.0e-8_wp, 64, converged, rmse, cold_steps, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged, more="HNC ramp reference did not converge")
      if (allocated(error)) return
      reference = problem%tr
      problem%tr = reference + 2.0_wp
      call problem%solve(1.0e-8_wp, 64, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter == cold_steps, more="large retained HNC field skipped the cold ramp")
      if (allocated(error)) return
      call check(error, maxval(abs(problem%tr - reference)), 0.0_wp, thr=1.0e-13_wp, more="HNC restart changed the root")
      if (allocated(error)) return

      ! The same displacement supplied explicitly must be tried, even with a ramp.
      call problem%solve(1.0e-8_wp, 64, converged, rmse, niter, err, guess=reference + 2.0_wp)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter /= cold_steps, more="explicit HNC field silently replaced")
      if (allocated(error)) return
      call problem%solve(1.0e-8_wp, 64, converged, rmse, niter, err, reuse_initial_guess=.true.)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged .and. niter == 0, more="converged HNC field did not survive reuse")
      call ctx%delete()
   end subroutine ts0_fallback

   !> Real EC fields at fixed geometry: warm/cold energies, fields and response, then an update.
   subroutine scf_host(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      type(solvent_vv_type) :: solvent
      type(model_moz_3d_type), target :: warm, cold
      type(potential_sites_type) :: sites
      type(structure_type) :: mol
      real(wp), allocatable :: phi(:), field(:), direction(:), dw(:), dc(:)
      real(wp), allocatable :: cw(:, :), tw(:, :), hw(:, :), cc(:, :), tc(:, :), hc(:, :)
      real(wp) :: r(3), ew, ec, repeated
      integer :: step, i, a

      call new_context(ctx, nthreads=2, verbosity=0)
      call host_model(ctx, "PC+", 2, warm, solvent, err, reuse_initial_guess=.true.)
      if (.not. allocated(err)) call host_model(ctx, "PC+", 2, cold, solvent, err, reuse_initial_guess=.false.)
      if (.not. allocated(err)) call solvent%potential%sites(sites, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      mol = solvent%structure()
      allocate (phi(warm%grid%ngrid), direction(warm%grid%ngrid))
      do i = 1, size(phi)
         r = warm%grid%point(i)
         phi(i) = 0.0_wp
         do a = 1, mol%nat
            phi(i) = phi(i) + sites%q(a)/max(0.1_wp, norm2(r - mol%xyz(:, a)))
         end do
         direction(i) = 0.1_wp*sin(0.4_wp*r(1))*exp(-sum(r**2)/40.0_wp)
      end do
      do step = 0, 3
         field = phi + 0.001_wp*step*direction
         call host_energy(warm, field, .true., ew, err)
         if (.not. allocated(err)) call host_energy(cold, field, .true., ec, err)
         if (.not. allocated(err)) call warm%correlations(cw, tw, hw, err)
         if (.not. allocated(err)) call cold%correlations(cc, tc, hc, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, ew, ec, thr=1.0e-9_wp, more="EC SCF warm/cold energies differ")
         if (allocated(error)) return
         call check(error, maxval(abs(hw - hc)), 0.0_wp, thr=1.0e-8_wp, more="EC SCF warm/cold correlations differ")
         if (allocated(error)) return
      end do
      call host_response(warm, field, .true., dw, err)
      if (.not. allocated(err)) call host_response(cold, field, .true., dc, err)
      if (.not. allocated(err)) call host_energy(warm, field, .true., repeated, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, repeated == ew, more="EC response discarded the cached UV energy")
      if (allocated(error)) return
      call check(error, maxval(abs(dw - dc)), 0.0_wp, thr=1.0e-8_wp, more="EC SCF warm/cold responses differ")
      if (allocated(error)) return
      mol%xyz(1, 2) = mol%xyz(1, 2) + 0.01_wp
      call warm%update(mol, err)
      if (.not. allocated(err)) call cold%update(mol, err)
      if (.not. allocated(err)) call warm%correlations(cw, tw, hw, err)
      call check(error, allocated(err), more="geometry update kept a current UV solution")
      if (allocated(error)) return
      deallocate (err)
      call host_energy(warm, field, .true., ew, err)
      if (.not. allocated(err)) call host_energy(cold, field, .true., ec, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, ew == ec, more="geometry update reused an old initial guess")
   end subroutine scf_host

   !> Real cSPCE-water solution, with fixed bulk shared across the FD perturbations.
   subroutine host_model(ctx, correction, mode, model, solvent, err, reuse_initial_guess, drism, reuse_bulk, aux_n, &
         & ec_order, aux_guess, hnc_ramp, pc_plus_response)
      type(moist_context_type), intent(in), target :: ctx
      character(len=*), intent(in) :: correction
      integer, intent(in) :: mode
      type(model_moz_3d_type), intent(out) :: model
      type(solvent_vv_type), intent(inout) :: solvent
      type(moist_error), allocatable, intent(out) :: err
      logical, intent(in), optional :: reuse_initial_guess
      logical, intent(in), optional :: drism
      !> Reuse a fixed bulk solution with matching settings across test cases
      logical, intent(in), optional :: reuse_bulk
      character(len=*), intent(in), optional :: aux_guess
      !> Select HNC and enable or disable its closure ramp
      logical, intent(in), optional :: hnc_ramp
      logical, intent(in), optional :: pc_plus_response
      !> Use the cartesian-aux preconditioner with this lattice and half of it nested
      integer, intent(in), optional :: aux_n
      !> EC tail multipole order of mode 2; charges (0) by default
      integer, intent(in), optional :: ec_order
      type(moist_math_grid_3d_cartesian_type) :: grid
      type(model_moz_3d_parameters_type) :: params
      type(monopole_type) :: charges
      type(ec_charges_type) :: ec
      type(custom_lj_type) :: zero_lj
      type(fixed_charges_type) :: weak_charges
      type(potential_sites_type) :: sites
      logical :: keep_bulk

      params%closure = "KH"
      params%tolerance = 1.0e-11_wp
      params%solvent%npts = 1024
      params%solvent%dr = 0.06_wp
      params%solvent%tolerance = 1.0e-11_wp
      if (present(drism)) then
         if (drism) params%solvent%theory = "DRISM"
      end if
      params%correction = correction
      if (present(pc_plus_response)) params%pc_plus_response = pc_plus_response
      if (present(hnc_ramp)) then
         params%closure = "HNC"
         params%closure_ramp = hnc_ramp
      end if
      if (present(aux_guess)) then
         params%aux_guess = aux_guess
         params%precond_aux_n = 16
      end if
      if (present(aux_n)) then
         params%precond = "cartesian-aux"
         params%precond_aux_n = aux_n
         params%precond_coarse_n = aux_n/2
      end if
      if (present(reuse_initial_guess)) params%reuse_initial_guess = reuse_initial_guess
      keep_bulk = .false.
      if (present(reuse_bulk)) keep_bulk = reuse_bulk
      if (.not. keep_bulk .or. .not. solvent%is_solved(params%solvent)) then
         call new_cspce_water_solvent(ctx, solvent, err)
      end if
      if (keep_bulk .and. .not. allocated(err)) then
         if (.not. solvent%is_solved(params%solvent)) call solvent%solve(err, params%solvent)
      end if
      if (.not. allocated(err)) call new_cartesian_point_grid(grid, err, 32, 32, 32, 0.6_wp, margin=8.0_wp)
      if (.not. allocated(err)) call new_moz_3d_model(model, ctx, grid, solvent, err, params)
      if (.not. allocated(err)) then
         if (mode == 3) then
            call solvent%potential%sites(sites, err)
            if (.not. allocated(err)) call new_custom_lj(zero_lj, sites%pair%sigma, 0.0_wp*sites%pair%epsilon, err)
            if (.not. allocated(err)) call model%potential%add(zero_lj, err)
         else
            call model%potential%add(lj_cspce, err)
         end if
      end if
      if (.not. allocated(err)) then
         select case (mode)
         case (1)
            call model%potential%add(charges, err)
         case (2)
            ec%radii = [1.5_wp, 1.5_wp, 1.5_wp]
            ec%switch_width = 1.5_wp
            ec%charge_penalty = 0.0_wp
            ec%multipole_order = 0
            if (present(ec_order)) ec%multipole_order = ec_order
            call model%potential%add(ec, err)
         case (3)
            call new_fixed_charges(weak_charges, 0.002_wp*sites%q, err)
            if (.not. allocated(err)) call model%potential%add(weak_charges, err)
         case default
            call model%potential%add(coulomb_spce, err)
         end select
      end if
      if (.not. allocated(err)) call model%update(solvent%structure(), err)
   end subroutine host_model

   !> Answer either atomic charges or a point potential in the active phase.
   subroutine host_energy(model, data, field, energy, err)
      type(model_moz_3d_type), intent(inout), target :: model
      real(wp), intent(in) :: data(:)
      logical, intent(in) :: field
      real(wp), intent(out) :: energy
      type(moist_error), allocatable, intent(out) :: err
      type(coupling_type), pointer :: coupling

      energy = 0.0_wp
      call model%new_coupling(coupling, err)
      if (allocated(err)) return
      call model%prepare_energy(coupling, err)
      if (.not. allocated(err)) then
         if (coupling%next()) then
            if (field) then
               call coupling%answer("phi", data, err)
            else
               call coupling%answer("q", data, err)
            end if
         end if
      end if
      if (.not. allocated(err)) call model%get_energy(coupling, energy, err)
      call model%release_coupling(coupling)
   end subroutine host_energy

   subroutine host_response(model, data, field, derivative, err)
      type(model_moz_3d_type), intent(inout), target :: model
      real(wp), intent(in) :: data(:)
      logical, intent(in) :: field
      real(wp), allocatable, intent(out) :: derivative(:)
      type(moist_error), allocatable, intent(out) :: err
      type(coupling_type), pointer :: coupling
      type(response_type) :: response
      class(response_item_type), allocatable :: item

      call model%new_coupling(coupling, err)
      if (allocated(err)) return
      call model%prepare_response(coupling, err)
      if (.not. allocated(err)) then
         if (coupling%next()) then
            if (field) then
               call coupling%answer("phi", data, err)
            else
               call coupling%answer("q", data, err)
            end if
         end if
      end if
      if (.not. allocated(err)) call model%get_response(coupling, response, err)
      call model%release_coupling(coupling)
      if (allocated(err)) return
      do while (response%next())
         item = response%item()
         select type (item)
         type is (atomic_charge_adjoint_response_type)
            derivative = item%dg_dq
         type is (potential_adjoint_response_type)
            derivative = item%w_phi
         end select
      end do
   end subroutine host_response

   !> Host atomic-charge response for none/PC/PC+, including net-charge directions.
   !> Requesting the response before any energy must solve and cache the primal.
   subroutine host_charges(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      type(solvent_vv_type) :: solvent
      type(model_moz_3d_type), target :: model
      type(potential_sites_type) :: sites
      character(len=4), parameter :: corrections(3) = ["none", "PC  ", "PC+ "]
      real(wp), parameter :: eps = 1.0e-4_wp
      real(wp), allocatable :: q(:), derivative(:), repeated(:)
      real(wp) :: ep, em, e0, e1, fd, max_error
      integer :: ic, i

      call new_context(ctx, nthreads=2, verbosity=0)
      max_error = 0.0_wp
      do ic = 1, size(corrections)
         call host_model(ctx, trim(corrections(ic)), 1, model, solvent, err)
         if (.not. allocated(err)) call solvent%potential%sites(sites, err)
         if (.not. allocated(err)) call host_response(model, sites%q, .false., derivative, err)
         if (.not. allocated(err)) call host_energy(model, sites%q, .false., e0, err)
         if (.not. allocated(err)) call host_energy(model, sites%q, .false., e1, err)
         if (.not. allocated(err)) call host_response(model, sites%q, .false., repeated, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, allocated(derivative) .and. allocated(repeated), more="missing host charge response")
         if (allocated(error)) return
         call check(error, e0 == e1, more="repeated energy changed after response")
         if (allocated(error)) return
         call check(error, maxval(abs(derivative - repeated)), 0.0_wp, thr=1.0e-9_wp, &
            & more="repeated response differs")
         if (allocated(error)) return
         do i = 1, size(sites%q)
            q = sites%q
            q(i) = q(i) + eps
            call host_energy(model, q, .false., ep, err)
            q(i) = q(i) - 2.0_wp*eps
            if (.not. allocated(err)) call host_energy(model, q, .false., em, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            fd = (ep - em)/(2.0_wp*eps)
            max_error = max(max_error, abs(fd - derivative(i))/max(1.0e-4_wp, abs(fd)))
            call check(error, derivative(i), fd, thr=2.0e-5_wp*max(1.0e-4_wp, abs(fd)), &
               & more=trim(corrections(ic))//" host charge response")
            if (allocated(error)) return
         end do
      end do
      write (*, "(a,es12.4)") "  3D host-charge FD max scaled error=", max_error
   end subroutine host_charges

   !> EC field response includes both direct field and fitted-tail charge paths.
   subroutine host_field(error)
      type(error_type), allocatable, intent(out) :: error
      call host_field_case(error, 0)
   end subroutine host_field

   !> Host-field response with fitted tail charges and atomic dipoles (EC multipole_order 1)
   subroutine host_field_dipoles(error)
      type(error_type), allocatable, intent(out) :: error
      call host_field_case(error, 1)
   end subroutine host_field_dipoles

   !> Host-field response with fitted tail charges, dipoles and quadrupoles (EC multipole_order 2)
   subroutine host_field_quadrupoles(error)
      type(error_type), allocatable, intent(out) :: error
      call host_field_case(error, 2)
   end subroutine host_field_quadrupoles

   !> Host-potential response of an EC tail against central differences of the energy
   !>
   !> @param[out] error     test failure
   !> @param[in]  ec_order  EC tail multipole order
   subroutine host_field_case(error, ec_order)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: ec_order
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      type(solvent_vv_type) :: solvent
      type(model_moz_3d_type), target :: model
      type(potential_sites_type) :: sites
      type(structure_type) :: mol
      real(wp), parameter :: eps = 1.0e-5_wp
      real(wp), allocatable :: phi(:), direction(:), derivative(:), raw(:), post(:)
      real(wp) :: r(3), ep, em, fd, dot, eplus, eraw, escf, epost
      type(model_moz_3d_thermodynamics_type) :: thermo
      integer :: i, a

      call new_context(ctx, nthreads=2, verbosity=0)
      call host_model(ctx, "PC+", 2, model, solvent, err, ec_order=ec_order)
      if (.not. allocated(err)) call solvent%potential%sites(sites, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      mol = solvent%structure()
      allocate (phi(model%grid%ngrid), direction(model%grid%ngrid))
      phi = 0.0_wp
      do i = 1, size(phi)
         r = model%grid%point(i)
         do a = 1, mol%nat
            phi(i) = phi(i) + sites%q(a)/max(0.1_wp, norm2(r - mol%xyz(:, a)))
         end do
         direction(i) = 0.1_wp*sin(0.4_wp*r(1))*exp(-sum(r**2)/40.0_wp)
      end do
      call host_response(model, phi, .true., derivative, err)
      if (.not. allocated(err)) call host_energy(model, phi, .true., eplus, err)
      if (.not. allocated(err)) call host_energy(model, phi + eps*direction, .true., ep, err)
      if (.not. allocated(err)) call host_energy(model, phi - eps*direction, .true., em, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, allocated(derivative), more="missing host potential adjoint")
      if (allocated(error)) return
      dot = sum(derivative*direction)
      fd = (ep - em)/(2.0_wp*eps)
      call check(error, dot, fd, thr=2.0e-5_wp*max(1.0e-4_wp, abs(fd)), more="EC field and fitted-tail response")
      write (*, "(a,i0,a,es12.4)") "  3D host-field FD (EC order ", ec_order, ") scaled error=", &
         & abs(dot - fd)/max(1.0e-4_wp, abs(fd))
      if (allocated(error)) return

      ! At the same host input post-SCF PC+ must reproduce both independent references.
      call host_model(ctx, "none", 2, model, solvent, err, ec_order=ec_order, reuse_bulk=.true.)
      if (.not. allocated(err)) call host_energy(model, phi, .true., eraw, err)
      if (.not. allocated(err)) call host_response(model, phi, .true., raw, err)
      if (.not. allocated(err)) call host_model(ctx, "pc+", 2, model, solvent, err, ec_order=ec_order, &
         & reuse_bulk=.true., pc_plus_response=.false.)
      if (.not. allocated(err)) call host_response(model, phi, .true., post, err)
      if (.not. allocated(err)) call host_energy(model, phi, .true., escf, err)
      if (.not. allocated(err)) call model%thermodynamics(thermo, err)
      if (.not. allocated(err)) call thermo%corrected_energy("PC+", epost, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, allocated(raw) .and. allocated(post), more="missing EC response without PC+ feedback")
      if (allocated(error)) return
      call check(error, escf, eraw, thr=1.0e-12_wp, more="PC+ leaked into the SCF energy")
      if (allocated(error)) return
      call check(error, epost, eplus, thr=1.0e-12_wp, more="post-SCF PC+ energy changed at fixed input")
      if (allocated(error)) return
      call check(error, maxval(abs(post - raw)), 0.0_wp, thr=1.0e-11_wp, more="PC+ leaked into the host response")
      if (allocated(error)) return
      call check(error, maxval(abs(derivative - post)) > 1.0e-9_wp, more="PC+ test has no field sensitivity")
      if (allocated(error)) return
      call host_energy(model, phi + eps*direction, .true., ep, err)
      if (.not. allocated(err)) call host_energy(model, phi - eps*direction, .true., em, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      fd = (ep - em)/(2.0_wp*eps)
      call check(error, sum(post*direction), fd, thr=2.0e-5_wp*max(1.0e-4_wp, abs(fd)), more="raw EC field response")
      if (allocated(error)) return
      if (ec_order == 0) then
         call host_model(ctx, "PC+", 1, model, solvent, err, reuse_bulk=.true., pc_plus_response=.false.)
         call check(error, allocated(err), more="post-SCF PC+ accepted without EC")
      end if
   end subroutine host_field_case

   !> Fixed potentials yield an empty host response despite their RISM adjoint.
   subroutine fixed_terms(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      type(solvent_vv_type) :: solvent
      type(model_moz_3d_type), target :: model
      real(wp), allocatable :: derivative(:)

      call new_context(ctx, nthreads=2, verbosity=0)
      call host_model(ctx, "none", 0, model, solvent, err)
      if (.not. allocated(err)) call host_response(model, [0.0_wp], .false., derivative, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error,.not. allocated(derivative), more="fixed potential returned a host response")
   end subroutine fixed_terms

   subroutine geometry_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call geometry_case(1, error)
   end subroutine geometry_cartesian

   subroutine geometry_molecular(error)
      type(error_type), allocatable, intent(out) :: error
      call geometry_case(2, error)
   end subroutine geometry_molecular

   !> Synthetic, converged RISM energies isolate geometry from potential tables.
   !> All closures, both energy/moment seeds and a zero objective are exercised.
   subroutine geometry_case(kind, error)
      integer, intent(in) :: kind
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid, moved
      type(uv3d_susceptibility_type) :: response
      type(uv3d_problem_type) :: problem
      type(model_moz_3d_parameters_type) :: params
      type(volume_adjoint_type) :: acc
      character(len=4), parameter :: closures(5) = ["HNC ", "KH  ", "PSE2", "PSE3", "PSE4"]
      real(wp), parameter :: beta = 1.7_wp, eps = 2.0e-5_wp
      real(wp), allocatable :: sr(:, :), lr(:, :), wr(:, :), wl(:, :), lambda(:, :), dx(:, :), dw(:)
      real(wp), allocatable :: old_wr(:, :), old_wl(:, :)
      complex(wp), allocatable :: uk(:, :), wk(:, :), old_wk(:, :)
      real(wp) :: ep, em, g, d, gp, gm, dp, dm, dot, seed, shift, max_error
      integer :: i, ic, is
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      call make_uv3d_grid(kind, grid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      allocate (dx(3, grid%ngrid), dw(grid%ngrid))
      do i = 1, grid%ngrid
         dx(:, i) = [sin(0.13_wp*i), cos(0.17_wp*i), sin(0.23_wp*i)]
         dw(i) = 0.1_wp*cos(0.11_wp*i)
      end do
      if (kind == 1) then
         ! Cartesian quadrature is fixed by dr, so it has no independent
         ! geometry direction. The model test below moves its centroid.
         dx = 0.0_wp
         dw = 0.0_wp
      end if
      params%tolerance = 1.0e-12_wp
      max_error = 0.0_wp
      do ic = 1, size(closures)
         params%closure = trim(closures(ic))
         ! Geometry perturbations are independent of the objective weights.
         ! The Cartesian direction is identically zero.
         gp = 0.0_wp
         gm = 0.0_wp
         dp = 0.0_wp
         dm = 0.0_wp
         if (kind /= 1) then
            allocate (moved, source=grid)
            moved%xyz = grid%xyz + eps*dx
            moved%w = grid%w + eps*dw
            call solve_geometry(moved, gp, dp)
            if (allocated(error)) return
            moved%xyz = grid%xyz - eps*dx
            moved%w = grid%w - eps*dw
            call solve_geometry(moved, gm, dm)
            if (allocated(error)) return
            deallocate (moved)
         end if
         call solve_geometry(grid, g, d)
         if (allocated(error)) return
         do is = 1, 3
            seed = 1.0_wp
            shift = 0.0_wp
            if (is == 2) then
               seed = 2.5_wp
               shift = 0.7_wp
            else if (is == 3) then
               seed = 0.0_wp
            end if
            call problem%response(shift, 1.0e-11_wp, old_wr, old_wl, old_wk, lambda, err, free_energy_weight=seed)
            call acc%init(grid%ngrid)
            if (.not. allocated(err)) call problem%response(shift, 1.0e-11_wp, wr, wl, wk, lambda, err, &
               & free_energy_weight=seed, grid_adjoint=acc)
            call check_moist_error(error, err)
            if (allocated(error)) return
            if (is == 3) then
               call check(error, maxval(abs(acc%w_xyz)) + maxval(abs(acc%w_w)) + maxval(abs(acc%w_kref)), &
                  & 0.0_wp, thr=0.0_wp, more="zero objective has geometry sensitivities")
               if (allocated(error)) return
            end if
            call check(error, maxval(abs(wr - old_wr)) + maxval(abs(wl - old_wl)) + maxval(abs(wk - old_wk)), &
               & 0.0_wp, thr=1.0e-10_wp, more="geometry request changed table response")
            if (allocated(error)) return
            dot = sum(acc%w_xyz*dx) + sum(acc%w_w*dw)
            ep = seed*gp + shift*dp/beta
            em = seed*gm + shift*dm/beta
            d = (ep - em)/(2.0_wp*eps)
            max_error = max(max_error, abs(dot - d)/max(1.0e-5_wp, abs(d)))
            call check(error, dot, d, thr=2.0e-6_wp*max(1.0e-5_wp, abs(d)), &
               & more=trim(closures(ic))//" geometry energy/moment derivative")
            if (allocated(error)) return
         end do
      end do
      write (*, "(a,i0,a,es12.4)") "  3D geometry FD grid=", kind, " max scaled error=", max_error
      call ctx%delete()

   contains

      subroutine solve_geometry(active, energy, moment)
         class(moist_math_grid_3d_type), intent(in) :: active
         real(wp), intent(out) :: energy, moment
         logical :: converged
         real(wp) :: rmse
         integer :: niter
         call new_uv3d_problem(problem, ctx, active, response, sr, lr, uk, [0.01_wp, 0.014_wp], beta, params, err)
         if (.not. allocated(err)) call problem%solve(params%tolerance, params%maxiter, converged, rmse, niter, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, converged, more="geometry FD primal did not converge")
         if (allocated(error)) return
         call problem%free_energy(energy, err)
         if (.not. allocated(err)) call problem%direct_moment(moment, err)
         call check_moist_error(error, err)
      end subroutine solve_geometry

   end subroutine geometry_case

   subroutine gradient_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 0, error)
   end subroutine gradient_cartesian

   subroutine gradient_charges(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 1, error)
   end subroutine gradient_charges

   subroutine gradient_molecular(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(2, 3, error)
   end subroutine gradient_molecular

   subroutine gradient_ec(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 2, error)
      if (.not. allocated(error)) call gradient_case(1, 2, error, pc_plus_response=.false.)
   end subroutine gradient_ec

   !> Cartesian gradient with fitted tail charges and atomic dipoles
   subroutine gradient_ec_dipoles(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 2, error, ec_order=1)
      if (.not. allocated(error)) call gradient_case(1, 2, error, ec_order=1, pc_plus_response=.false.)
   end subroutine gradient_ec_dipoles

   !> Cartesian gradient with fitted tail charges, dipoles and quadrupoles
   subroutine gradient_ec_quadrupoles(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 2, error, ec_order=2)
      if (.not. allocated(error)) call gradient_case(1, 2, error, ec_order=2, pc_plus_response=.false.)
   end subroutine gradient_ec_quadrupoles

   subroutine gradient_drism_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 3, error, drism=.true.)
   end subroutine gradient_drism_cartesian

   subroutine gradient_drism_charges(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 1, error, drism=.true.)
   end subroutine gradient_drism_charges

   subroutine gradient_drism_molecular(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(2, 3, error, drism=.true.)
   end subroutine gradient_drism_molecular

   subroutine gradient_drism_ec(error)
      type(error_type), allocatable, intent(out) :: error
      call gradient_case(1, 2, error, drism=.true.)
   end subroutine gradient_drism_ec

   !> Physical fixed-bulk water, with a weak solute on the coarse molecular grid;
   !> molecular point membership and k lattice stay
   !> fixed, with both reference owners tested. The EC case adds the host's
   !> fixed-point contraction of a geometry-dependent analytic potential.
   !> Molecular cases use a smaller grid, one deformation and one FD step.
   !> EC multipole tails (ec_order > 0) check PC+ only, with one deformation and one FD step: the
   !> corrections and the translation do not touch the multipole terms and are covered by the charge-only case
   subroutine gradient_case(kind, mode, error, drism, ec_order, pc_plus_response)
      integer, intent(in) :: kind, mode
      type(error_type), allocatable, intent(out) :: error
      logical, intent(in), optional :: drism
      !> EC tail multipole order of mode 2; charges by default
      integer, intent(in), optional :: ec_order
      logical, intent(in), optional :: pc_plus_response
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      type(solvent_vv_type) :: solvent
      type(model_moz_3d_type), target :: model
      type(moist_math_grid_3d_molecular_type) :: grid
      type(moist_math_grid_atomic_recipe_type) :: recipe
      type(potential_sites_type) :: sites
      type(structure_type) :: mol, moved
      type(coupling_type), pointer :: coupling
      type(response_type) :: response
      class(response_item_type), allocatable :: item
      character(len=4), parameter :: corrections(3) = ["none", "PC  ", "PC+ "]
      real(wp), parameter :: steps(2) = [2.0e-4_wp, 1.0e-4_wp]
      real(wp), parameter :: translation(3) = [0.17_wp, -0.13_wp, 0.11_wp]
      real(wp), allocatable :: grad(:, :), delta(:, :), phi(:), spatial(:, :), host_delta(:), wphi(:)
      real(wp), allocatable :: q(:), dq(:), wq(:)
      real(wp) :: e0, e1, dot, fd, eps, max_error
      real(wp) :: ep(size(corrections)), em(size(corrections)), dots(2, size(corrections))
      integer :: ic, ic0, ref, nref, direction, istep, nstep, ndirection, fd_evaluations, nrad, degree
      logical :: compact, multipole, post_scf

      call new_context(ctx, nthreads=2, verbosity=0)
      max_error = 0.0_wp
      fd_evaluations = 0
      nref = 1
      if (kind == 2) nref = 2
      compact = kind == 2 .and. mode == 3
      multipole = .false.
      if (present(ec_order)) multipole = ec_order > 0
      nstep = merge(1, size(steps), compact .or. multipole)
      ndirection = merge(1, 2, compact .or. multipole)
      post_scf = .false.
      if (present(pc_plus_response)) post_scf = .not. pc_plus_response
      ic0 = merge(size(corrections), 1, multipole .or. post_scf)
      nrad = merge(18, 36, compact)
      degree = merge(7, 11, compact)
      do ref = 1, nref
         do ic = ic0, size(corrections)
            if (kind == 2) then
               write (output_unit, "(a,i0,a,a)") "  Molecular gradient reference=", ref, &
                  & " correction=", trim(corrections(ic))
               flush (output_unit)
            end if
            call host_model(ctx, trim(corrections(ic)), mode, model, solvent, err, drism=drism, &
               & reuse_bulk=.true., ec_order=ec_order, pc_plus_response=pc_plus_response)
            if (.not. allocated(err)) call solvent%potential%sites(sites, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            mol = solvent%structure()
            if (kind == 2) then
               call get_qc_handymod_recipe(recipe, err, nrad=nrad, degree=degree, rmax=6.0_wp)
               if (.not. allocated(err)) call new_molecular_point_grid(grid, err, recipe=recipe, dr=0.8_wp, &
                  & nufft_tol=1.0e-12_wp, weight_threshold=0.0_wp, pruning_threshold=0.0_wp)
               if (.not. allocated(err)) call grid%update(mol, err)
               if (ref == 2 .and. .not. allocated(err)) call molecular_grid_set_kgrid(grid, 0.8_wp, err, buffer=2.0_wp, &
                  & reference=sum(mol%xyz, dim=2)/real(mol%nat, wp))
               if (allocated(model%grid)) deallocate (model%grid)
               allocate (model%grid, source=grid)
               model%grid%nthreads = 2
               if (.not. allocated(err)) call model%update(mol, err)
               call check_moist_error(error, err)
               if (allocated(error)) return
            end if
            if (.not. allocated(grad)) allocate (grad(3, mol%nat), delta(3, mol%nat))
            do direction = 1, ndirection
               call set_direction(direction)
               ! Exercise both gradient-first and cached-energy paths at the same geometry.
               if (direction == 2 .or. compact) then
                  call current_energy(mol, e0)
                  if (allocated(error)) return
               end if
               if (.not. allocated(err)) call model%new_coupling(coupling, err)
               if (.not. allocated(err)) call model%prepare_gradient(coupling, err)
               if (.not. allocated(err) .and. mode == 2) then
                  call analytic_host(model%grid, mol, sites%q, delta, phi, spatial, host_delta)
                  if (coupling%next()) then
                     call coupling%answer("phi", phi, err)
                     if (.not. allocated(err)) call coupling%answer("dphi_dr", spatial, err)
                  end if
               else if (.not. allocated(err) .and. mode == 1) then
                  call analytic_charges(mol, sites%q, delta, q, dq)
                  if (coupling%next()) call coupling%answer("q", q, err)
               end if
               grad = 0.37_wp
               if (.not. allocated(err)) call model%get_gradient(coupling, response, grad, err)
               call model%release_coupling(coupling)
               call check_moist_error(error, err)
               if (allocated(error)) return
               grad = grad - 0.37_wp
               dot = sum(grad*delta)
               if (mode == 2) then
                  if (allocated(wphi)) deallocate (wphi)
                  do while (response%next())
                     item = response%item()
                     select type (item)
                     type is (potential_adjoint_response_type)
                        wphi = item%w_phi
                     end select
                  end do
                  call check(error, allocated(wphi), more="gradient omitted the EC host response")
                  if (allocated(error)) return
                  dot = dot + sum(wphi*host_delta)
               else if (mode == 1) then
                  if (allocated(wq)) deallocate (wq)
                  do while (response%next())
                     item = response%item()
                     select type (item)
                     type is (atomic_charge_adjoint_response_type)
                        wq = item%dg_dq
                     end select
                  end do
                  call check(error, allocated(wq), more="gradient omitted the host charge response")
                  if (allocated(error)) return
                  dot = dot + sum(wq*dq)
               else
                  call check(error,.not. response%next(), more="fixed terms returned a host response")
                  if (allocated(error)) return
               end if
               if (direction == 1 .and. .not. compact) call current_energy(mol, e0)
               if (allocated(error)) return
               call current_energy(mol, e1)
               if (allocated(error)) return
               call check(error, e0 == e1, more="gradient changed cached energy")
               if (allocated(error)) return
               if (compact) then
                  call check(error, sum(sum(grad, dim=2)*translation), 0.0_wp, thr=1.0e-9_wp, &
                     & more="whole-system translation changes energy")
                  if (allocated(error)) return
               end if
               dots(direction, ic) = dot
               if (direction == 2) then
                  call check(error, dot, 0.0_wp, thr=1.0e-9_wp, more="whole-system translation changes energy")
                  if (allocated(error)) return
               end if
            end do
         end do

         ! Every displaced UV solution gives all three pressure corrections.
         ! Use the last model for the differences after testing each selected gradient.
         do direction = 1, ndirection
            call set_direction(direction)
            do istep = 1, nstep
               eps = steps(istep)
               moved = mol
               moved%xyz = mol%xyz + eps*delta
               call geometry_energies(moved, ep)
               if (allocated(error)) return
               moved%xyz = mol%xyz - eps*delta
               call geometry_energies(moved, em)
               if (allocated(error)) return
               fd_evaluations = fd_evaluations + 2
               do ic = ic0, size(corrections)
                  dot = dots(direction, ic)
                  fd = (ep(ic) - em(ic))/(2.0_wp*eps)
                  max_error = max(max_error, abs(dot - fd)/max(1.0e-5_wp, abs(fd)))
                  call check(error, dot, fd, thr=5.0e-5_wp*max(1.0e-5_wp, abs(fd)), &
                     & more=trim(corrections(ic))//" model nuclear/host gradient")
                  if (allocated(error)) return
               end do
            end do
         end do
      end do
      write (*, "(a,i0,a,i0,a,es12.4)") "  3D model gradient FD grid=", kind, " host=", mode, " max scaled error=", max_error
      write (*, "(a,i0)") "  Displaced energy evaluations: ", fd_evaluations

   contains

      subroutine set_direction(index)
         integer, intent(in) :: index
         if (index == 1) then
            delta(:, 1) = [0.13_wp, -0.21_wp, 0.17_wp]
            delta(:, 2) = [-0.19_wp, 0.11_wp, -0.07_wp]
            delta(:, 3) = [0.23_wp, 0.09_wp, -0.13_wp]
         else
            delta = spread(translation, 2, mol%nat)
         end if
      end subroutine set_direction

      subroutine geometry_energies(active, energies)
         type(structure_type), intent(in) :: active
         real(wp), intent(out) :: energies(:)
         type(model_moz_3d_thermodynamics_type) :: thermo
         real(wp) :: selected
         integer :: k

         call model%update(active, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call current_energy(active, selected)
         if (allocated(error)) return
         call model%thermodynamics(thermo, err)
         do k = ic0, size(corrections)
            if (allocated(err)) exit
            call thermo%corrected_energy(merge("none", corrections(k), post_scf), energies(k), err)
         end do
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, selected, energies(size(corrections)), thr=1.0e-12_wp, &
            & more="reported energy differs from the selected correction")
      end subroutine geometry_energies

      subroutine current_energy(active, energy)
         type(structure_type), intent(in) :: active
         real(wp), intent(out) :: energy
         if (mode == 2) call analytic_host(model%grid, active, sites%q, delta, phi, spatial, host_delta)
         if (mode == 1) call analytic_charges(active, sites%q, delta, q, dq)
         if (.not. allocated(err)) then
            if (mode == 2) then
               call host_energy(model, phi, .true., energy, err)
            else if (mode == 1) then
               call host_energy(model, q, .false., energy, err)
            else
               call host_energy(model, [0.0_wp], .false., energy, err)
            end if
         end if
         call check_moist_error(error, err)
      end subroutine current_energy

   end subroutine gradient_case

   !> Neutral charge transfer depending on the solute geometry, and its direction.
   subroutine analytic_charges(mol, charges, delta, q, dq)
      type(structure_type), intent(in) :: mol
      real(wp), intent(in) :: charges(:), delta(:, :)
      real(wp), allocatable, intent(out) :: q(:), dq(:)
      q = charges
      q(1) = q(1) + 0.01_wp*(mol%xyz(1, 2) - mol%xyz(1, 3))
      q(2) = q(2) - 0.01_wp*(mol%xyz(1, 2) - mol%xyz(1, 3))
      allocate (dq(size(charges)), source=0.0_wp)
      dq(1) = 0.01_wp*(delta(1, 2) - delta(1, 3))
      dq(2) = -dq(1)
   end subroutine analytic_charges

   !> Smooth analytic host with moving charge centers and geometry-dependent
   !> charges. spatial is dphi/dr; host_delta holds dphi/dR at fixed r.
   subroutine analytic_host(grid, mol, charges, delta, phi, spatial, host_delta)
      class(moist_math_grid_3d_type), intent(in) :: grid
      type(structure_type), intent(in) :: mol
      real(wp), intent(in) :: charges(:), delta(:, :)
      real(wp), allocatable, intent(out) :: phi(:), spatial(:, :), host_delta(:)
      real(wp), allocatable :: q(:), dq(:)
      real(wp) :: d(3), radius
      integer :: i, a
      call analytic_charges(mol, charges, delta, q, dq)
      allocate (phi(grid%ngrid), spatial(3, grid%ngrid), host_delta(grid%ngrid))
      phi = 0.0_wp
      spatial = 0.0_wp
      host_delta = 0.0_wp
      do i = 1, grid%ngrid
         do a = 1, mol%nat
            d = grid%point(i) - mol%xyz(:, a)
            radius = sqrt(sum(d**2) + 0.04_wp)
            phi(i) = phi(i) + q(a)/radius
            spatial(:, i) = spatial(:, i) - q(a)*d/radius**3
            host_delta(i) = host_delta(i) + q(a)*sum(d*delta(:, a))/radius**3 + dq(a)/radius
         end do
      end do
   end subroutine analytic_host

   !> Cubic Cartesian grid of the H-O test solute
   !>
   !> @param[out] grid  Cartesian grid
   !> @param[out] err   error handling
   subroutine cubic_grid(grid, err)
      !> Cartesian grid
      class(moist_math_grid_3d_type), allocatable, intent(out) :: grid
      !> Error handling
      type(moist_error), allocatable, intent(out) :: err
      type(structure_type) :: mol
      type(moist_math_grid_3d_cartesian_type) :: cart

      call new(mol, [1, 8], reshape([-0.4_wp, 0.2_wp, 0.1_wp, 0.9_wp, -0.1_wp, 0.3_wp], [3, 2]))
      call new_cartesian_point_grid(cart, err, 8, 8, 8, 0.9_wp, margin=0.0_wp)
      if (.not. allocated(err)) call cart%update(mol, err)
      if (.not. allocated(err)) allocate (grid, source=cart)
      if (.not. allocated(err)) grid%nthreads = 2
   end subroutine cubic_grid

   !> cartesian-aux on a cubic Cartesian grid: the lattice is the grid, so with tight lattice
   !> solves every Newton step takes one Krylov step; same solution and energy as without
   subroutine aux_cartesian(error)
      type(error_type), allocatable, intent(out) :: error
      call aux_problem_case(1, error)
   end subroutine aux_cartesian

   !> cartesian-aux nested on a molecular grid with the default inner settings: same
   !> solution and energy as without
   subroutine aux_molecular(error)
      type(error_type), allocatable, intent(out) :: error
      call aux_problem_case(2, error)
   end subroutine aux_molecular

   !> Refused: a solve that selects cartesian-aux but is not lent a preconditioner
   !>
   !> - A failing fixture, a refusal for another reason, or a solve that iterated return no
   !>   test error, so they show as an unexpected pass
   subroutine aux_unlent(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response
      type(uv3d_problem_type) :: pre
      type(model_moz_3d_parameters_type) :: params
      real(wp), allocatable :: sr(:, :), lr(:, :)
      complex(wp), allocatable :: uk(:, :)
      real(wp) :: rmse
      integer :: n_pre
      logical :: converged
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      n_pre = -1
      call cubic_grid(grid, err)
      if (.not. allocated(err)) then
         call make_uv3d_data(grid, response, sr, lr, uk)
         params%closure = "KH"
         params%solver%name = "JFNK"
         params%precond = "cartesian-aux"
         call new_uv3d_problem(pre, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], 1.7_wp, params, err)
         if (.not. allocated(err)) call pre%solve(params%tolerance, params%maxiter, converged, rmse, n_pre, err)
      end if
      call ctx%delete()
      if (allocated(err)) then
         if (index(err%message, "new_uv3d_preconditioner") == 0 .or. n_pre /= 0) return
      end if
      call check_moist_error(error, err)
   end subroutine aux_unlent

   !> KH solves without and with the preconditioner on synthetic tables: same energy and t;
   !> test the response with and without explicitly lending it again. New tables at the same
   !> geometry reuse it; HYBRID lends it to its Newton stage; a solve stopped early returns
   !> it for the next one
   !>
   !> @param[in]  kind   1 cubic Cartesian grid with tight lattice solves, 2 molecular grid
   !>                    with a nested coarse lattice and the default inner settings
   !> @param[out] error  test failure
   subroutine aux_problem_case(kind, error)
      !> Case
      integer, intent(in) :: kind
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(moist_math_grid_3d_type), allocatable :: grid
      type(uv3d_susceptibility_type) :: response
      type(lattice_source_type) :: source
      type(uv3d_aux_preconditioner_type) :: precond
      type(uv3d_problem_type) :: plain, pre, hybrid, near_root
      type(model_moz_3d_parameters_type) :: params
      type(moist_model_moz_solver_statistics_type) :: stats_plain, stats_pre
      type(uv3d_aux_statistics_type) :: aux, before
      real(wp), allocatable :: sr(:, :), lr(:, :), wr_plain(:, :), wl_plain(:, :), lam_plain(:, :)
      real(wp), allocatable :: wr_pre(:, :), wl_pre(:, :), lam_pre(:, :)
      complex(wp), allocatable :: uk(:, :), wk_plain(:, :), wk_pre(:, :)
      real(wp), parameter :: beta = 1.7_wp
      real(wp) :: rmse, e_plain, e_pre, e_hybrid
      integer :: n_plain, n_pre
      logical :: converged
      type(moist_context_type), target :: ctx

      call new_context(ctx, nthreads=2, verbosity=0)
      if (kind == 1) then
         call cubic_grid(grid, err)
      else
         call make_uv3d_grid(2, grid, err)
      end if
      call check_moist_error(error, err)
      if (allocated(error)) return
      call make_uv3d_data(grid, response, sr, lr, uk)
      params%closure = "KH"
      params%tolerance = 1.0e-12_wp
      params%solver%name = "JFNK"
      params%solver%jfnk%restart = 20
      params%jvp_tol = 1.0e-3_wp
      call new_uv3d_problem(plain, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], beta, params, err)
      if (.not. allocated(err)) call plain%solve(params%tolerance, params%maxiter, converged, rmse, n_plain, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged, more="unpreconditioned solve did not converge")
      if (allocated(error)) return
      stats_plain = plain%solver%get_statistics()
      call check(error, plain%work%maps > 0 .and. plain%work%cache_hits > 0 .and. plain%work%full_jvp > 0 .and. &
         & plain%work%full_jvp + plain%work%relaxed_jvp == stats_plain%njvp, more="incorrect residual or product counts")
      if (allocated(error)) return
      if (kind == 1) then
         call check(error, plain%work%relaxed_jvp == 0, more="Cartesian products counted as relaxed")
      else
         call check(error, plain%work%relaxed_jvp > 0, more="no early molecular products used the relaxed plan")
      end if
      if (allocated(error)) return

      if (kind == 2) then
         ! Start below the switch threshold. A one-step delay would use
         ! relaxed transforms for the very first Krylov solve here.
         call new_uv3d_problem(near_root, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], beta, params, err)
         if (.not. allocated(err)) call near_root%solve(params%tolerance, params%maxiter, converged, rmse, n_pre, err, &
            & guess=plain%tr + 1.0e-6_wp)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, converged .and. near_root%work%relaxed_jvp == 0 .and. near_root%work%full_jvp > 0, &
            & more="a small initial residual must select full products immediately")
         if (allocated(error)) return
      end if
      params%jvp_tol = 0.0_wp
      params%precond = "cartesian-aux"
      call new_uv3d_problem(pre, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], beta, params, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      if (kind == 1) then
         call precond%setup(grid, source, beta, 8, 8, 60, 1.0e-12_wp, 2, err, ctx=ctx)
      else
         call precond%setup(grid, source, beta, 16, 8, 2, 0.1_wp, 2, err, ctx=ctx)
      end if
      if (.not. allocated(err)) then
         call pre%solve(params%tolerance, params%maxiter, converged, rmse, n_pre, err, precond=precond)
      end if
      if (.not. allocated(err)) call plain%free_energy(e_plain, err)
      if (.not. allocated(err)) call pre%free_energy(e_pre, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, converged, more="preconditioned solve did not converge")
      if (allocated(error)) return
      stats_pre = pre%solver%get_statistics()
      call check(error, pre%work%relaxed_jvp == 0 .and. pre%work%full_jvp == stats_pre%njvp, &
         & more="jvp_tol = 0 must disable all relaxed products")
      if (allocated(error)) return
      aux = precond%statistics()
      call check(error, aux%napply > 0 .and. sum(aux%nfallback) == 0 .and. .not. precond%attached(), &
         & more="preconditioner not used, fell back, or still lent")
      if (allocated(error)) return
      call check(error, e_pre, e_plain, thr=5.0e-12_wp, more="energies differ with the preconditioner")
      if (allocated(error)) return
      call check(error, maxval(abs(pre%tr - plain%tr)), 0.0_wp, thr=5.0e-10_wp, more="t fields differ")
      if (allocated(error)) return
      if (kind == 1) then
         call check(error, stats_pre%nkrylov <= n_pre, &
            & more="an exact lattice inverse must take one Krylov step per Newton step")
      else
         call check(error, precond%nested() .and. aux%niteration(2) > 0, more="coarse lattice not used")
         if (allocated(error)) return
         call check(error, stats_pre%nkrylov < stats_plain%nkrylov, &
            & more="the molecular auxiliary preconditioner did not reduce Krylov steps")
      end if
      if (allocated(error)) return
      write (*, "(a,4i6)") "  Newton/Krylov without and with cartesian-aux:", n_plain, stats_plain%nkrylov, &
         & n_pre, stats_pre%nkrylov

      ! The response after a preconditioned solve is the one without, and leaves it alone
      before = precond%statistics()
      call plain%response(0.04_wp, 1.0e-11_wp, wr_plain, wl_plain, wk_plain, lam_plain, err)
      if (.not. allocated(err)) call pre%response(0.04_wp, 1.0e-11_wp, wr_pre, wl_pre, wk_pre, lam_pre, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      aux = precond%statistics()
      call check(error, maxval(abs(wr_pre - wr_plain)) <= 1.0e-7_wp*max(1.0_wp, maxval(abs(wr_plain))) .and. &
         & maxval(abs(wl_pre - wl_plain)) <= 1.0e-7_wp*max(1.0_wp, maxval(abs(wl_plain))), &
         & more="responses differ after a preconditioned solve")
      if (allocated(error)) return
      call check(error, aux%napply == before%napply .and. .not. precond%attached(), &
         & more="the response used the preconditioner")
      if (allocated(error)) return

      ! A fresh adjoint must use the lent transpose operator and return it detached.
      deallocate (lam_pre)
      before = aux
      call pre%response(0.04_wp, 1.0e-11_wp, wr_pre, wl_pre, wk_pre, lam_pre, err, precond=precond)
      call check_moist_error(error, err)
      if (allocated(error)) return
      aux = precond%statistics()
      call check(error, aux%napply > before%napply .and. .not. precond%attached() .and. &
         & pre%work%adjoint_krylov > 0 .and. pre%work%adjoint_products >= pre%work%adjoint_krylov, &
         & more="missing preconditioned transpose work or preconditioner still attached")
      if (allocated(error)) return
      call check(error, maxval(abs(lam_pre - lam_plain)) <= 1.0e-7_wp*max(1.0_wp, maxval(abs(lam_plain))) .and. &
         & maxval(abs(wr_pre - wr_plain)) <= 1.0e-7_wp*max(1.0_wp, maxval(abs(wr_plain))) .and. &
         & maxval(abs(wl_pre - wl_plain)) <= 1.0e-7_wp*max(1.0_wp, maxval(abs(wl_plain))) .and. &
         & maxval(abs(wk_pre - wk_plain)) <= 1.0e-7_wp*max(1.0_wp, maxval(abs(wk_plain))), &
         & more="preconditioned adjoint or response differs from the reference")
      if (allocated(error)) return

      ! Cartesian solves have no FP32 transpose cycle, with or without a guess.
      ! The same multiplier should pass the initial residual check on reuse.
      if (kind == 1) then
         call check(error, pre%work%adjoint_single_jvp == 0 .and. pre%work%adjoint_precision_retries == 0, &
            & more="Cartesian adjoint attempted an FP32 cycle")
         if (allocated(error)) return
         call pre%response(0.04_wp, 1.0e-11_wp, wr_pre, wl_pre, wk_pre, lam_pre, err, precond=precond)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, pre%work%adjoint_krylov == 0 .and. pre%work%adjoint_products == 1 .and. &
            & .not. precond%attached(), more="Cartesian adjoint did not reuse the converged multiplier")
         if (allocated(error)) return
      end if

      ! New tables at the same geometry, as in an SCF cycle: the same preconditioner serves
      sr = 1.2_wp*sr
      lr = 0.8_wp*lr
      uk = 0.8_wp*uk
      before = aux
      call plain%update_potential(sr, lr, uk, err)
      if (.not. allocated(err)) call pre%update_potential(sr, lr, uk, err)
      if (.not. allocated(err)) call plain%solve(params%tolerance, params%maxiter, converged, rmse, n_plain, err, &
         & reuse_initial_guess=.true.)
      if (.not. allocated(err)) call pre%solve(params%tolerance, params%maxiter, converged, rmse, n_pre, err, &
         & reuse_initial_guess=.true., precond=precond)
      if (.not. allocated(err)) call plain%free_energy(e_plain, err)
      if (.not. allocated(err)) call pre%free_energy(e_pre, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      aux = precond%statistics()
      call check(error, converged .and. aux%napply > before%napply, more="SCF update: preconditioned solve")
      if (allocated(error)) return
      call check(error, e_pre, e_plain, thr=5.0e-12_wp, more="SCF update: energies differ")
      if (allocated(error)) return

      ! HYBRID: MDIIS down to 1e-6, then JFNK with the preconditioner
      params%solver%name = "HYBRID"
      params%solver%hybrid%switch_rmse = 1.0e-6_wp
      before = aux
      call new_uv3d_problem(hybrid, ctx, grid, response, sr, lr, uk, [0.01_wp, 0.014_wp], beta, params, err)
      if (.not. allocated(err)) then
         call hybrid%solve(params%tolerance, params%maxiter, converged, rmse, n_pre, err, precond=precond)
      end if
      if (.not. allocated(err)) call hybrid%free_energy(e_hybrid, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      aux = precond%statistics()
      call check(error, converged .and. aux%napply > before%napply .and. .not. precond%attached(), &
         & more="HYBRID did not hand the preconditioner to its Newton stage")
      if (allocated(error)) return
      call check(error, e_hybrid, e_plain, thr=5.0e-12_wp, more="HYBRID: energy differs")
      if (allocated(error)) return

      ! A solve stopped after one iteration returns the preconditioner, which serves the next
      before = aux
      call pre%solve(params%tolerance, 1, converged, rmse, n_pre, err, precond=precond)
      call check_moist_error(error, err)
      if (allocated(error)) return
      aux = precond%statistics()
      call check(error, .not. converged .and. .not. precond%attached() .and. aux%napply > before%napply, &
         & more="an unconverged solve kept the preconditioner or did not use it")
      if (allocated(error)) return
      before = aux
      call pre%solve(params%tolerance, params%maxiter, converged, rmse, n_pre, err, precond=precond)
      if (.not. allocated(err)) call pre%free_energy(e_pre, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      aux = precond%statistics()
      call check(error, converged .and. .not. precond%attached() .and. aux%napply > before%napply, &
         & more="the preconditioner did not serve the solve after an unconverged one")
      if (allocated(error)) return
      call check(error, e_pre, e_plain, thr=5.0e-12_wp, more="after an unconverged solve: energy differs")
      call ctx%delete()
   end subroutine aux_problem_case

   !> Weak solute in physical water on the compact molecular grid of the gradient tests,
   !> through the model: the same energy with cartesian-aux, whose work the solve reports,
   !> also after a geometry update, which builds the preconditioner again
   subroutine aux_model(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(moist_context_type), target :: ctx
      type(solvent_vv_type) :: solvent
      type(model_moz_3d_type), target :: model
      type(moist_math_grid_3d_molecular_type) :: grid
      type(moist_math_grid_atomic_recipe_type) :: recipe
      type(structure_type) :: mol, moved
      type(coupling_type), pointer :: coupling
      type(response_type) :: response
      real(wp) :: energy(4), moved_energy(4), grad(3, 3, 4), hnc_energy(2)
      character(len=200) :: line
      integer :: variant, unit, stat, napply, pos, nreport, nused, nguess, npse3, nskip

      open (newunit=unit, status="scratch", action="readwrite")
      call new_context(ctx, nthreads=2, verbosity=4, unit=unit)
      ! Independent initialization and preconditioning, with a shared fixed solvent.
      do variant = 1, 4
         select case (variant)
         case (1)
            call host_model(ctx, "none", 3, model, solvent, err, reuse_bulk=.true.)
         case (2)
            call host_model(ctx, "none", 3, model, solvent, err, reuse_bulk=.true., aux_n=16, aux_guess="auto")
         case (3)
            call host_model(ctx, "none", 3, model, solvent, err, reuse_bulk=.true., aux_guess="on")
         case default
            call host_model(ctx, "none", 3, model, solvent, err, reuse_bulk=.true., aux_n=16, aux_guess="off")
         end select
         if (.not. allocated(err)) then
            mol = solvent%structure()
            call get_qc_handymod_recipe(recipe, err, nrad=18, degree=7, rmax=6.0_wp)
         end if
         if (.not. allocated(err)) call new_molecular_point_grid(grid, err, recipe=recipe, dr=0.8_wp, &
            & nufft_tol=1.0e-12_wp, weight_threshold=0.0_wp, pruning_threshold=0.0_wp)
         if (.not. allocated(err)) call grid%update(mol, err)
         if (.not. allocated(err)) then
            if (allocated(model%grid)) deallocate (model%grid)
            allocate (model%grid, source=grid)
            model%grid%nthreads = 2
            call model%update(mol, err)
         end if
         if (.not. allocated(err)) call host_energy(model, [0.0_wp], .false., energy(variant), err)
         if (.not. allocated(err)) then
            grad(:, :, variant) = 0.0_wp
            call model%new_coupling(coupling, err)
            if (.not. allocated(err)) call model%prepare_gradient(coupling, err)
            if (.not. allocated(err)) call model%get_gradient(coupling, response, grad(:, :, variant), err)
            call model%release_coupling(coupling)
         end if
         ! A geometry update drops the problem and its preconditioner; both are built again
         if (.not. allocated(err)) then
            moved = mol
            moved%xyz(1, 1) = moved%xyz(1, 1) + 0.05_wp
            call model%update(moved, err)
         end if
         if (.not. allocated(err)) call host_energy(model, [0.0_wp], .false., moved_energy(variant), err)
         call check_moist_error(error, err)
         if (allocated(error)) return
      end do
      do variant = 2, 4
         call check(error, energy(variant), energy(1), rel=.true., thr=1.0e-8_wp, more="auxiliary start or solve energy")
         if (allocated(error)) return
         call check(error, maxval(abs(grad(:, :, variant) - grad(:, :, 1))), 0.0_wp, &
            & thr=1.0e-7_wp*max(1.0_wp, maxval(abs(grad(:, :, 1)))), more="auxiliary start or solve gradient")
         if (allocated(error)) return
         call check(error, moved_energy(variant), moved_energy(1), rel=.true., thr=1.0e-8_wp, &
            & more="auxiliary start or solve after a geometry update")
         if (allocated(error)) return
      end do
      ! The 32^3 Cartesian target takes a 16^3 standalone PSE3 start for
      ! ramped HNC. Without ramping it must skip the auxiliary solve.
      do variant = 1, 2
         call host_model(ctx, "none", 3, model, solvent, err, reuse_bulk=.true., aux_guess="on", hnc_ramp=variant == 1)
         if (.not. allocated(err)) call host_energy(model, [0.0_wp], .false., hnc_energy(variant), err)
         call check_moist_error(error, err)
         if (allocated(error)) return
      end do
      call check(error, hnc_energy(1), hnc_energy(2), rel=.true., thr=1.0e-8_wp, more="Cartesian HNC warm and cold energies")
      if (allocated(error)) return
      ! Two target solves and one adjoint with preconditioning per enabled variant.
      npse3 = 0
      nskip = 0
      nguess = 0
      nreport = 0
      nused = 0
      rewind (unit)
      do
         read (unit, "(a)", iostat=stat) line
         if (stat /= 0) exit
         if (index(line, "Auxiliary guess 16^3 KH") > 0) nguess = nguess + 1
         if (index(line, "Auxiliary guess 16^3 PSE3") > 0) npse3 = npse3 + 1
         if (index(line, "Skipping auxiliary guess for HNC") > 0) nskip = nskip + 1
         call check(error, index(line, "Auxiliary guess failed") == 0 .and. index(line, "did not converge") == 0, &
            & more=trim(line))
         if (allocated(error)) return
         pos = index(line, "Preconditioner applies")
         if (pos == 0) cycle
         nreport = nreport + 1
         napply = -1
         read (line(index(line, "...") + 3:), *, iostat=stat) napply
         if (stat == 0 .and. napply > 0) nused = nused + 1
      end do
      call ctx%delete()
      close (unit)
      call check(error, npse3 == 1 .and. nskip == 1, more="HNC must use PSE3 only with ramping")
      if (allocated(error)) return
      call check(error, nguess == 4, more="only auto with preconditioning and standalone on should build guesses")
      if (allocated(error)) return
      call check(error, nreport == 6 .and. nused == 6, more="incorrect primal or adjoint preconditioner use")
   end subroutine aux_model

end module test_moz_3d_response
