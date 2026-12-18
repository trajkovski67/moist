!> RISM input file of a 3D UV model and its constructor overload
!>
!> - UV keys at the root, nested `[solvent]` VV settings; shared groups from moist_model_moz_input
!> - `new_moz_3d_model(model, ctx, input, error)`: solvent from `[solvent]`, grid, solute potential
!>   and checkpoint stores from the input; the model still needs `update(mol)`
!> - `new_moz_3d_model(model, ctx, input, system, error)`: the same with a host solvent system
module moist_model_moz_3d_input
   use mctc_env, only: wp, error_type, fatal_error
   use mctc_io_utils, only: to_lower
   use moist_model_parameters, only: reading_input
   use moist_context, only: moist_context_type
   use moist_model_type, only: solvation_model_type
   use moist_math_grid_3d_base, only: moist_math_grid_3d_type
   use moist_math_grid_3d_factory, only: new_spatial_grid
   use moist_model_moz_potential_factory, only: configure_potential
   use moist_model_moz_solvent_vv, only: solvent_vv_type
   use moist_model_moz_checkpoint_file, only: moz_file_checkpoint_type
   use moist_model_moz_input, only: model_moz_input_type, moz_input_defaults, moz_input_entries, &
      & moz_input_validate, new_input_solvent, new_uv_checkpoint
   use moist_model_moz_3d_parameters, only: model_moz_3d_parameters_type
   use moist_model_moz_3d_type, only: model_moz_3d_type, new_moz_3d_model
   use moist_solvent_system, only: solvent_system_type
   implicit none(type, external)
   private
   public :: model_moz_3d_input_type, new_moz_3d_model

   !> Automatic name of the UV checkpoint file
   character(len=*), parameter :: uv_checkpoint_file = "uv_rism_3d.mbin"

   !> Only the 3D input owns both the grid and the UV solver.
   character(len=*), parameter :: preset_names(*) = [character(len=9) :: "coarse", "default", "fine", "ultrafine"]

   !> Settings of a 3D RISM input file
   type, extends(model_moz_input_type) :: model_moz_3d_input_type
      !> Settings of the UV and VV solves
      type(model_moz_3d_parameters_type) :: uv
      !> Name of the starting recipe, independent of subsequent explicit overrides
      character(len=:), allocatable, private :: preset
   contains
      procedure :: set_molecular_preset
      procedure :: init_defaults => input_3d_defaults
      procedure :: register_entries => input_3d_entries
      procedure :: validate => input_3d_validate
      procedure :: new_model_system => input_3d_new_model
   end type model_moz_3d_input_type

   !> Construct from an input file's settings, with the solvent of the file or of the host
   interface new_moz_3d_model
      module procedure new_moz_3d_model_file
      module procedure new_moz_3d_model_input
   end interface new_moz_3d_model

contains

   !> Construct a 3D UV model from input settings with the `[solvent]` solvent; update it with the solute next
   !>
   !> @param[out] self   model
   !> @param[in]  ctx    borrowed context, outlives the model
   !> @param[in]  input  input settings with restored defaults and a solvent name
   !> @param[out] error  missing solvent, invalid settings or construction failure
   subroutine new_moz_3d_model_file(self, ctx, input, error)
      !> Model
      type(model_moz_3d_type), intent(out) :: self
      !> Borrowed context, outlives the model
      type(moist_context_type), intent(in), target :: ctx
      !> Input settings with restored defaults and a solvent name
      type(model_moz_3d_input_type), intent(in) :: input
      !> Construction failure
      type(error_type), allocatable, intent(out) :: error
      type(solvent_system_type) :: system

      call input%new_system(system, error)
      if (.not. allocated(error)) call new_moz_3d_model(self, ctx, input, system, error)
   end subroutine new_moz_3d_model_file

   !> Construct a 3D UV model from input settings and a host solvent system; update it with the solute next
   !>
   !> - The settings are validated on a copy; the `[solvent]` name and state point are unused
   !>
   !> @param[out] self    model
   !> @param[in]  ctx     borrowed context, outlives the model
   !> @param[in]  input   input settings with restored defaults
   !> @param[in]  system  solvent at its state point
   !> @param[out] error   invalid settings, solvent, grid or construction failure
   subroutine new_moz_3d_model_input(self, ctx, input, system, error)
      !> Model
      type(model_moz_3d_type), intent(out) :: self
      !> Borrowed context, outlives the model
      type(moist_context_type), intent(in), target :: ctx
      !> Input settings with restored defaults
      type(model_moz_3d_input_type), intent(in) :: input
      !> Solvent at its state point
      type(solvent_system_type), intent(in) :: system
      !> Construction failure
      type(error_type), allocatable, intent(out) :: error
      type(model_moz_3d_input_type) :: settings
      type(solvent_vv_type) :: solvent
      class(moist_math_grid_3d_type), allocatable :: grid
      type(moz_file_checkpoint_type) :: store

      settings = input
      call settings%validate(error)
      if (.not. allocated(error)) call new_input_solvent(settings, ctx, system, settings%uv%solvent, solvent, error)
      if (.not. allocated(error)) call new_spatial_grid(settings%grid, grid, error)
      if (allocated(error)) return
      call new_moz_3d_model(self, ctx, grid, solvent, error, settings%uv)
      if (.not. allocated(error)) call configure_potential(self%potential, settings%potential, error, &
         & mixing=solvent%potential%mixing())
      if (allocated(error)) return
      if (settings%checkpoint%enabled) then
         call new_uv_checkpoint(settings%checkpoint%uv, uv_checkpoint_file, store)
         call self%set_checkpoint(store)
      end if
   end subroutine new_moz_3d_model_input

   !> Restore the 3D defaults
   !>
   !> @param[inout] self  input settings
   subroutine input_3d_defaults(self)
      !> Input settings
      class(model_moz_3d_input_type), intent(inout) :: self
      if (allocated(self%preset)) deallocate (self%preset)
      call self%uv%init_defaults()
      call moz_input_defaults(self)
   end subroutine input_3d_defaults

   !> Select numerical settings before applying any individual overrides.
   !> Preserve the physical model, solvent, potentials and checkpoint choices.
   subroutine set_molecular_preset(self, name, error)
      class(model_moz_3d_input_type), intent(inout) :: self
      character(len=*), intent(in) :: name
      type(error_type), allocatable, intent(out) :: error
      character(len=:), allocatable :: key

      key = to_lower(trim(adjustl(name)))
      call check_preset(key, error)
      if (allocated(error)) return
      self%preset = key
      call apply_preset(self)
      call preset_forcing(self%uv)
   end subroutine set_molecular_preset

   !> The first two linear solves after switching to HNC can change the
   !> solution branch. Request the same reduction as in later Newton steps.
   subroutine preset_forcing(uv)
      type(model_moz_3d_parameters_type), intent(inout) :: uv

      if (to_lower(adjustl(uv%closure)) == "hnc") uv%solver%jfnk%eta0 = 0.1_wp
   end subroutine preset_forcing

   subroutine check_preset(name, error)
      character(len=*), intent(in) :: name
      type(error_type), allocatable, intent(out) :: error

      if (.not. any(name == preset_names)) then
         call fatal_error(error, "Unknown grid.molecular.preset '"//name//"' (choose coarse, default, fine or ultrafine)")
      end if
   end subroutine check_preset

   !> Expand once. Validation, construction and output must never reapply defaults.
   subroutine apply_preset(self)
      class(model_moz_3d_input_type), intent(inout) :: self

      self%grid%kind = "molecular"
      call self%grid%molecular%init_defaults()
      call self%uv%solver%init_defaults()
      associate (grid => self%grid%molecular, uv => self%uv)
         grid%power_width = 6.0_wp
         grid%radial%mapping = "stretched"
         grid%radial%npts = 64
         grid%radial%rmax = 24.0_wp
         grid%angular%policy = "arc"
         grid%angular%edges = [1.2_wp, 6.5_wp, 14.0_wp]
         grid%angular%spacing = [0.40_wp, 0.25_wp, 0.50_wp, 1.00_wp]
         grid%angular%min_points = 110
         grid%angular%max_points = 5810
         grid%nufft_tolerance = 1.0e-7_wp

         uv%tolerance = 1.0e-9_wp
         uv%maxiter = 128
         uv%closure_ramp = .true.
         uv%closure_ramp_rmse = 1.0e-5_wp
         uv%aux_guess = "auto"
         uv%solver%name = "JFNK"
         uv%jvp_tol = 1.0e-3_wp
         uv%inner_precision = "fp32"
         uv%precond = "cartesian-aux"
         uv%precond_aux_n = 0
         uv%precond_coarse_n = 0
         uv%precond_inner_max_iter = 8
         uv%precond_inner_rtol = 0.005_wp
         uv%aux_precision = "auto"
         uv%aux_verify = .false.
         uv%solvent%tolerance = 1.0e-11_wp

         select case (self%preset)
         case ("coarse")
            grid%angular%edges = [1.2_wp, 6.0_wp, 12.0_wp]
            grid%angular%spacing = [0.50_wp, 0.36_wp, 0.70_wp, 1.45_wp]
            grid%angular%min_points = 50
            grid%angular%max_points = 2354
            grid%nufft_tolerance = 1.0e-6_wp
            uv%tolerance = 1.0e-8_wp
         case ("fine")
            grid%radial%npts = 80
            grid%radial%rmax = 30.0_wp
            grid%dr = 0.55_wp
         case ("ultrafine")
            grid%radial%npts = 96
            grid%radial%rmax = 36.0_wp
            grid%dr = 0.50_wp
            grid%angular%spacing = [0.35_wp, 0.22_wp, 0.44_wp, 0.70_wp]
            grid%angular%min_points = 146
            uv%tolerance = 1.0e-10_wp
         case default
            ! The default preset uses the common settings above.
         end select
      end associate
   end subroutine apply_preset

   !> Read the preset first, independent of the order of the input tables.
   !> Every other field is registered normally over its starting value.
   !>
   !> @param[inout] self  input settings
   subroutine input_3d_entries(self)
      !> Input settings
      class(model_moz_3d_input_type), intent(inout), target :: self
      logical :: infer_precond, infer_forcing

      call self%register_alloc_string("grid.molecular.preset", self%preset, level=2)
      infer_precond = .false.
      infer_forcing = .false.
      if (reading_input(self) .and. allocated(self%preset)) then
         self%preset = to_lower(trim(adjustl(self%preset)))
         call apply_preset(self)
         ! The nested reader consumes keys. Record explicit settings before registration.
         infer_precond = .not. reading_input(self, "solver.jfnk.precond")
         infer_forcing = .not. reading_input(self, "solver.jfnk.eta0")
      end if
      call self%register_group("", self%uv)
      if (infer_forcing) call preset_forcing(self%uv)
      if (infer_precond) then
         ! An explicit incompatible combination is still diagnosed by UV validation.
         if (.not. self%uv%solver%runs("jfnk") .or. .not. self%uv%solver%jfnk%use_exact_jvp .or. &
            & self%uv%solver%jfnk%recycle > 0) self%uv%precond = "none"
      end if
      call moz_input_entries(self)
   end subroutine input_3d_entries

   !> Validate the shared and the UV settings
   !>
   !> @param[inout] self   input settings
   !> @param[out]   error  first invalid setting
   subroutine input_3d_validate(self, error)
      !> Input settings
      class(model_moz_3d_input_type), intent(inout) :: self
      !> First invalid setting
      type(error_type), allocatable, intent(out) :: error
      if (allocated(self%preset)) then
         call check_preset(self%preset, error)
         if (allocated(error)) return
         if (to_lower(trim(adjustl(self%grid%kind))) /= "molecular") then
            call fatal_error(error, "grid.molecular.preset requires grid.kind = 'molecular' or omitted grid.kind")
            return
         end if
      end if
      call moz_input_validate(self, error)
      if (.not. allocated(error)) call self%uv%validate(error)
   end subroutine input_3d_validate

   !> Construct the 3D UV model of the input with a host solvent system, not yet updated
   !>
   !> @param[in]  self    input settings
   !> @param[in]  ctx     borrowed context, outlives the model
   !> @param[in]  system  solvent at its state point
   !> @param[out] model   constructed model
   !> @param[out] error   invalid settings, solvent or construction failure
   subroutine input_3d_new_model(self, ctx, system, model, error)
      !> Input settings
      class(model_moz_3d_input_type), intent(in) :: self
      !> Borrowed context, outlives the model
      type(moist_context_type), intent(in), target :: ctx
      !> Solvent at its state point
      type(solvent_system_type), intent(in) :: system
      !> Constructed model
      class(solvation_model_type), allocatable, intent(out) :: model
      !> Construction failure
      type(error_type), allocatable, intent(out) :: error
      type(model_moz_3d_type), allocatable :: uv

      allocate (uv)
      call new_moz_3d_model(uv, ctx, self, system, error)
      if (.not. allocated(error)) call move_alloc(uv, model)
   end subroutine input_3d_new_model

end module moist_model_moz_3d_input
