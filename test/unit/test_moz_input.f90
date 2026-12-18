!> RISM input files and the input constructors of the UV models, without solving VV or UV
module test_moz_input
   use mctc_env, only: wp, moist_error => error_type
   use mctc_io, only: structure_type, new
   use testdrive, only: unittest_type, new_unittest, error_type, check
   use moist_context, only: moist_context_type, new_context
   use moist_model_type, only: solvation_model_type
   use moist_model_moz_input, only: model_moz_input_type, moz_checkpoint_files_type, new_vv_checkpoint, &
      & new_uv_checkpoint, vv_checkpoint_name
   use moist_model_moz_1d_input, only: model_moz_1d_input_type, new_moz_1d_model
   use moist_model_moz_3d_input, only: model_moz_3d_input_type, new_moz_3d_model
   use moist_model_moz_1d_type, only: model_moz_1d_type
   use moist_model_moz_3d_type, only: model_moz_3d_type
   use moist_model_moz_potential, only: lj_mixing_geometric, potential_sites_type
   use moist_model_moz_checkpoint_file, only: moz_file_checkpoint_type
   use moist_model_moz_solvent_vv, only: solvent_vv_parameters_type
   use moist_model_moz_solvent_water, only: new_spce_water_geometry
   use moist_math_grid_3d_factory, only: new_spatial_grid
   use moist_math_grid_3d_base, only: moist_math_grid_3d_type
   use moist_math_grid_3d_molecular, only: moist_math_grid_3d_molecular_type, &
      & partition_becke, partition_ssf, partition_pvoronoi
   use moist_solvent_system, only: solvent_system_type
   use test_moz_fixtures, only: water_id, new_water_system
   use test_helpers, only: check_moist_error
   implicit none(type, external)
   private
   public :: collect_moz_input

contains

   !> Register input-boundary regression cases
   subroutine collect_moz_input(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      testsuite = [new_unittest("native_schemas", check_native_schemas), &
         & new_unittest("strict_keys", check_strict_keys), &
         & new_unittest("grid_groups", check_grid_groups), &
         & new_unittest("molecular_presets", check_molecular_presets), &
         & new_unittest("molecular_overrides", check_molecular_overrides), &
         & new_unittest("molecular_bands", check_molecular_bands), &
         & new_unittest("molecular_partitions", check_molecular_partitions), &
         & new_unittest("radial_mappings", check_radial_mappings), &
         & new_unittest("molecular_degree_bounds", check_molecular_degree_bounds), &
         & new_unittest("radial_rules_and_policies", check_radial_rules_and_policies), &
         & new_unittest("invalid_grids", check_invalid_grids), &
         & new_unittest("water_presets", check_water_presets), &
         & new_unittest("construction", check_construction), &
         & new_unittest("solvent_settings", check_solvent_settings), &
         & new_unittest("lj_tables", check_lj_tables), &
         & new_unittest("charge_choices", check_charge_choices), &
         & new_unittest("ec_settings", check_ec_settings), &
         & new_unittest("checkpoint_settings", check_checkpoint_settings), &
         & new_unittest("checkpoint_names", check_checkpoint_names)]
   end subroutine collect_moz_input

   !> Read independent TOML, retain separate UV/VV controls and copy optional arrays
   subroutine check_native_schemas(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(model_moz_input_type), allocatable :: input, copy
      integer :: unit, stat, dim
      character(len=*), parameter :: path = "moist-test-moz-input-schemas.toml"

      do dim = 1, 2
         call new_input(input, dim)
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         write (unit, "(a)") 'closure = "HNC"', "[potential]", "q = [-1.0]", "[convergence]", "tolerance = 2e-8", &
            & "[solvent]", 'closure = "KH"', 'theory = "DRISM"', &
            & "[solvent.drism]", "smear = 0.71", &
            & "[solvent.convergence]", "tolerance = 3e-11"
         close (unit)
         call input%read_file(path, err)
         call remove_input(path)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, allocated(input%potential%q))
         if (allocated(error)) return
         select type (input)
         type is (model_moz_1d_input_type)
            call check(error, input%uv%closure == "HNC" .and. input%uv%solvent%closure == "KH" &
               & .and. input%uv%tolerance == 2.0e-8_wp .and. input%uv%solvent%tolerance == 3.0e-11_wp &
               & .and. input%uv%solvent%theory == "DRISM" &
               & .and. input%uv%solvent%drism_smear == 0.71_wp &
               & .and. input%grid%kind == "radial")
         type is (model_moz_3d_input_type)
            call check(error, input%uv%closure == "HNC" .and. input%uv%solvent%closure == "KH" &
               & .and. input%uv%tolerance == 2.0e-8_wp .and. input%uv%solvent%tolerance == 3.0e-11_wp &
               & .and. input%uv%solvent%theory == "DRISM" &
               & .and. input%uv%solvent%drism_smear == 0.71_wp &
               & .and. input%grid%kind == "cartesian")
         end select
         if (allocated(error)) return
         allocate (copy, source=input)
         copy%potential%q(1) = 1.0_wp
         call check(error, input%potential%q(1), -1.0_wp)
         if (allocated(error)) return
         deallocate (copy)
         call input%write_file(path, err)
         if (.not. allocated(err)) call input%read_file(path, err)
         call remove_input(path)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, input%potential%q(1), -1.0_wp)
         if (allocated(error)) return
         call input%init_defaults()
         call check(error,.not. allocated(input%potential%q))
         if (allocated(error)) return
      end do
   end subroutine check_native_schemas

   !> Reject unknown keys, removed keys, quoted dotted keys and 3D-only input in 1D
   !>
   !> - Removed: the `[system]` table, the charge `environment` and `lj_fallback`
   !> - EC fit settings only with `charges = "ec"`
   subroutine check_strict_keys(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_1d_input_type) :: input
      integer :: unit, stat, i
      character(len=*), parameter :: path = "moist-test-moz-input-strict.toml"
      character(len=40), parameter :: bad(9) = [character(len=40) :: &
         & 'correction = "PC+"', 'finite_size = "huenenberger"', "unknown = 2", &
         & '"convergence.tolerance" = 1e-8', "[grid]", "[system]", "[potential]", &
         & "[potential.ec]", "[potential]"]
      character(len=40), parameter :: second(9) = [character(len=40) :: &
         & "", "", "", "", "nx = 16", 'solvent = "water"', 'environment = "gas"', "outer_distance = 2.0", &
         & 'lj_fallback = "uff"']

      do i = 1, size(bad)
         call input%init_defaults()
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         write (unit, "(a)") trim(bad(i))
         if (len_trim(second(i)) > 0) write (unit, "(a)") trim(second(i))
         close (unit)
         call input%read_file(path, err)
         call remove_input(path)
         call check(error, allocated(err), more="accepted: "//trim(bad(i))//" "//trim(second(i)))
         if (allocated(error)) return
         call check(error, index(err%message, "Unknown parameter") > 0, more=err%message)
         if (allocated(error)) return
      end do
   end subroutine check_strict_keys

   !> Keep independent grid settings through TOML input, JSON output and default restoration
   !>
   !> @param[out] error Test failure
   subroutine check_grid_groups(error)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(model_moz_input_type), allocatable :: input
      integer :: unit, stat, dim
      character(len=9), parameter :: kinds(2) = ["radial   ", "cartesian"]
      character(len=*), parameter :: path = "moist-test-moz-input-grids.toml"
      character(len=*), parameter :: json_path = "moist-test-moz-input-grids.json"

      do dim = 1, 2
         call new_input(input, dim)
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         write (unit, "(a)", iostat=stat) "[potential]", 'charges = "none"', &
            & "[grid]", 'kind = "'//trim(kinds(dim))//'"', &
            & "[grid.radial]", "npts = 64", "dr = 0.2", &
            & "[grid.cartesian]", "nx = 12", "ny = 14", "nz = 16", "dr = 0.9", "margin = 3.0", &
            & "[grid.molecular]", "dr = 1.1", 'partition = "SSF"', "nufft_upsampfac = 1.5", &
            & "[grid.molecular.radial]", "npts = 24", "rmax = 8.0", "handymod_exponent = 0.7", 'mapping = "Linear"', &
            & "[grid.molecular.angular]", "degree = 31"
         call check(error, stat, 0)
         if (allocated(error)) return
         close (unit, iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         call input%read_file(path, err)
         call remove_input(path)
         if (.not. allocated(err)) call input%write_file(json_path, err)
         if (.not. allocated(err)) call input%read_file(json_path, err)
         call remove_input(json_path)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, input%grid%kind == trim(kinds(dim)) &
            & .and. input%grid%radial%npts == 64 .and. input%grid%radial%dr == 0.2_wp &
            & .and. input%grid%cartesian%nx == 12 .and. input%grid%cartesian%ny == 14 &
            & .and. input%grid%cartesian%nz == 16 .and. input%grid%cartesian%dr == 0.9_wp &
            & .and. input%grid%cartesian%margin == 3.0_wp &
            & .and. input%grid%molecular%radial%npts == 24 .and. input%grid%molecular%radial%rmax == 8.0_wp &
            & .and. input%grid%molecular%radial%handymod_exponent == 0.7_wp &
            & .and. input%grid%molecular%radial%mapping == "linear" &
            & .and. input%grid%molecular%angular%policy == "constant" &
            & .and. input%grid%molecular%angular%degree == 31 .and. input%grid%molecular%dr == 1.1_wp &
            & .and. input%grid%molecular%nufft_upsampfac == 1.5_wp &
            & .and. input%grid%molecular%partition == "ssf", "Grid groups lost their independent settings")
         if (allocated(error)) return
         call input%init_defaults()
         call check(error, input%grid%kind == trim(kinds(dim)) &
            & .and. input%grid%radial%dr == 0.015_wp .and. input%grid%cartesian%dr == 0.6_wp &
            & .and. input%grid%molecular%dr == 0.6_wp .and. input%grid%molecular%partition == "pvoronoi" &
            & .and. input%grid%molecular%power_width == 1.0_wp &
            & .and. input%grid%molecular%nufft_tolerance == 1.0e-6_wp &
            & .and. input%grid%molecular%radial%npts == 50 .and. input%grid%molecular%radial%rmax == 10.0_wp &
            & .and. input%grid%molecular%radial%handymod_exponent == 2.0_wp &
            & .and. input%grid%molecular%radial%mapping == "handymod" &
            & .and. input%grid%molecular%nufft_upsampfac == 0.0_wp &
            & .and. input%grid%molecular%angular%policy == "constant" &
            & .and. input%grid%molecular%angular%min_points == 0 &
            & .and. input%grid%molecular%angular%max_points == 0 &
            & .and. input%grid%molecular%angular%degree == 35, &
            & "Grid defaults retained earlier input values")
         if (allocated(error)) return
      end do
   end subroutine check_grid_groups

   !> The Fortran selector and the two file formats produce the same settings.
   subroutine check_molecular_presets(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input, copy
      character(len=*), parameter :: path = "moist-test-moz-presets.toml", json = "moist-test-moz-presets.json"
      character(len=*), parameter :: names(*) = [character(len=9) :: "coarse", "default", "fine", "ultrafine"]
      integer, parameter :: shells(*) = [64, 64, 80, 96]
      real(wp), parameter :: radii(*) = [24.0_wp, 24.0_wp, 30.0_wp, 36.0_wp]
      real(wp), parameter :: outer(*) = [1.45_wp, 1.00_wp, 1.00_wp, 0.70_wp]
      real(wp), parameter :: limits(*) = [1.e-8_wp, 1.e-9_wp, 1.e-9_wp, 1.e-10_wp]
      real(wp), parameter :: dr(*) = [0.60_wp, 0.60_wp, 0.55_wp, 0.50_wp]
      integer :: i, unit

      call input%init_defaults()
      input%potential%charges = [character(len=24) :: "none"]
      input%uv%closure = "KH"
      input%uv%correction = "PC+"
      do i = 1, size(names)
         input%uv%inner_precision = "fp64"
         call input%set_molecular_preset(names(i), err)
         if (.not. allocated(err)) call input%validate(err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, input%grid%kind == "molecular" .and. input%uv%closure == "KH" .and. &
            & input%uv%correction == "PC+" .and. input%uv%solver%name == "JFNK" .and. &
            & input%uv%precond == "cartesian-aux" .and. input%uv%precond_aux_n == 0 .and. &
            & input%uv%inner_precision == "fp32" .and. input%uv%aux_precision == "auto" .and. .not. input%uv%aux_verify .and. &
            & input%uv%precond_coarse_n == 0 .and. input%uv%precond_inner_max_iter == 8 .and. &
            & input%uv%precond_inner_rtol == 0.005_wp .and. input%uv%aux_guess == "auto" .and. &
            & input%uv%jvp_tol == 1.0e-3_wp .and. input%uv%solvent%tolerance == 1.0e-11_wp, &
            & "Preset lost UV settings or changed the physical model")
         if (allocated(error)) return
         associate (grid => input%grid%molecular)
            call check(error, grid%dr == dr(i) .and. grid%radial%npts == shells(i) .and. &
               & grid%radial%rmax == radii(i) .and. grid%radial%mapping == "stretched" .and. &
               & grid%angular%policy == "arc" .and. grid%power_width == 6.0_wp .and. &
               & grid%angular%max_points == merge(2354, 5810, i == 1) .and. grid%angular%spacing(4) == outer(i) .and. &
               & grid%nufft_tolerance == merge(1.0e-6_wp, 1.0e-7_wp, i == 1) .and. input%uv%tolerance == limits(i), &
               & "Wrong molecular preset resolution")
         end associate
         if (allocated(error)) return
         open (newunit=unit, file=path, status="replace", action="write")
         write (unit, "(a)") 'potential.charges = "none"', &
         & 'closure = "KH"', "[grid.molecular]", 'preset = "'//trim(names(i))//'"'
         close (unit)
         call copy%read_file(path, err)
         call remove_input(path)
         if (.not. allocated(err)) call copy%write_file(json, err)
         if (.not. allocated(err)) call copy%read_file(json, err)
         call remove_input(json)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, copy%grid%kind == "molecular" .and. copy%uv%precond == input%uv%precond .and. &
            & copy%uv%inner_precision == input%uv%inner_precision .and. &
            & copy%uv%tolerance == input%uv%tolerance .and. copy%grid%molecular%dr == input%grid%molecular%dr .and. &
            & copy%uv%solver%jfnk%eta0 == 0.5_wp .and. input%uv%solver%jfnk%eta0 == 0.5_wp .and. &
            & all(copy%grid%molecular%angular%spacing == input%grid%molecular%angular%spacing) .and. &
            & copy%grid%molecular%angular%policy == "arc" .and. copy%grid%molecular%radial%mapping == "stretched", &
            & "Molecular preset changed in a TOML to JSON round trip")
         if (allocated(error)) return
      end do
      call input%set_molecular_preset("fine-extra", err)
      call check(error, allocated(err) .and. input%grid%molecular%radial%npts == shells(4), &
         & "Invalid preset changed the preceding settings")
   end subroutine check_molecular_presets

   !> Ordered registration must respect explicit values, including compiled defaults.
   subroutine check_molecular_overrides(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      type(model_moz_1d_input_type) :: radial
      character(len=*), parameter :: path = "moist-test-moz-preset-overrides.toml"
      character(len=*), parameter :: bad(*) = [character(len=96) :: 'grid.molecular.preset = ""', &
         & 'grid.molecular.preset = "ultrafiner"', "grid.molecular.preset = 2", &
         & 'grid.kind = "cartesian"', "solver.jfnk.precond_aux_n = 13", &
         & 'solver.jfnk.inner_precision = "fp16"', &
         & "grid.molecular.nufft_tolerance = -1.0", "grid.molecular.unknown = 3", &
         & 'solver = { name = "diis", jfnk.precond = "cartesian-aux" }']
      integer :: i, unit

      open (newunit=unit, file=path, status="replace", action="write")
      write (unit, "(a)") 'potential.charges = "none"', &
         & 'closure = "PSE3"', "[convergence]", "maxiter = 78", "tolerance = 4e-9", &
         & 'aux_guess = "off"', "[solver.jfnk]", "precond_aux_n = 80", "precond_coarse_n = 40", &
         & 'inner_precision = "FP64"', &
         & "precond_inner_rtol = 0.1", "aux_verify = true", "jvp_tol = 0.0", "[grid.molecular]", &
         & "dr = 0.6", 'preset = "FiNe"', "nufft_tolerance = 1e-8", "[grid.molecular.radial]", &
         & "npts = 50", "rmax = 19.0", "[grid.molecular.angular]", "degree = 17", &
         & "[solvent.convergence]", "tolerance = 3e-11"
      close (unit)
      call input%read_file(path, err)
      if (.not. allocated(err)) call input%write_file(path, err)
      if (.not. allocated(err)) call input%read_file(path, err)
      call remove_input(path)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, input%uv%maxiter == 78 .and. input%uv%tolerance == 4.0e-9_wp .and. &
         & input%uv%aux_guess == "off" .and. input%uv%precond_aux_n == 80 .and. input%uv%precond_coarse_n == 40 .and. &
         & input%uv%precond_inner_rtol == 0.1_wp .and. input%uv%aux_verify .and. input%uv%jvp_tol == 0.0_wp .and. &
         & input%uv%inner_precision == "fp64" .and. &
         & input%uv%solvent%tolerance == 3.0e-11_wp, "Explicit solver controls lost to preset")
      if (allocated(error)) return
      associate (grid => input%grid%molecular)
         call check(error, grid%dr == 0.6_wp .and. grid%radial%npts == 50 .and. grid%radial%rmax == 19.0_wp .and. &
            & grid%nufft_tolerance == 1.0e-8_wp .and. grid%angular%policy == "constant" .and. &
            & grid%angular%degree == 17 .and. grid%angular%min_points == 0, "Explicit grid controls lost to preset")
      end associate
      if (allocated(error)) return
      open (newunit=unit, file=path, status="replace", action="write")
      write (unit, "(a)") 'potential.charges = "none"', &
         & 'grid.molecular.preset = "default"', 'solver.name = "diis"'
      close (unit)
      call input%read_file(path, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, input%uv%precond == "none", "DIIS inherited an unsupported preconditioner")
      if (allocated(error)) return
      call radial%read_file(path, err)
      call remove_input(path)
      call check(error, allocated(err), "1D accepted a 3D molecular preset")
      if (allocated(error)) return
      do i = 1, 2
         open (newunit=unit, file=path, status="replace", action="write")
         write (unit, "(a)") 'potential.charges = "none"', 'grid.molecular.preset = "default"', 'closure = "hnc"'
         if (i == 2) write (unit, "(a)") "solver.jfnk.eta0 = 0.2"
         close (unit)
         call input%read_file(path, err)
         call remove_input(path)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, input%uv%solver%jfnk%eta0 == merge(0.1_wp, 0.2_wp, i == 1), &
            & "Incorrect initial forcing term for HNC")
         if (allocated(error)) return
      end do
      do i = 1, size(bad)
         open (newunit=unit, file=path, status="replace", action="write")
         write (unit, "(a)") 'potential.charges = "none"'
         if (i > 3) write (unit, "(a)") 'grid.molecular.preset = "default"'
         write (unit, "(a)") trim(bad(i))
         close (unit)
         call input%read_file(path, err)
         call remove_input(path)
         call check(error, allocated(err), "Invalid molecular preset accepted: "//trim(bad(i)))
         if (allocated(error)) return
      end do
      open (newunit=unit, file=path, status="replace", action="write")
      write (unit, "(a)") 'potential.charges = "none"', &
         & 'grid.kind = "cartesian"'
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, input%uv%precond == "none" .and. input%grid%kind == "cartesian", &
         & "A preset leaked into another input")
   end subroutine check_molecular_overrides

   !> Changing a preset's shell policy must not carry over unrelated bands.
   subroutine check_molecular_bands(error)
      use moist_utils_prettyprint, only: prettyprinter, new_prettyprinter
      use test_helpers, only: read_printout, printed_entry
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      class(moist_math_grid_3d_type), allocatable :: grid
      character(len=*), parameter :: path = "moist-test-moz-bands.toml"
      character(len=*), parameter :: json = "moist-test-moz-bands.json"
      type(prettyprinter) :: pp
      character(len=128) :: lines(16)
      integer :: i, unit, nline

      call input%init_defaults()
      call input%set_molecular_preset("coarse", err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      associate (a => input%grid%molecular%angular)
         call a%set_policy("sector", err)
         a%degrees = [35]
         if (.not. allocated(err)) call a%validate(err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, .not. allocated(a%edges) .and. a%min_points == 0 .and. a%max_points == 0, &
            & "Sector inherited arc bands or point bounds")
         if (allocated(error)) return

         ! Explicit edges still require a matching number of degrees.
         a%edges = [2.0_wp]
         call a%validate(err)
         call check(error, allocated(err), "Ignored an explicit sector edge")
         if (allocated(error)) return
         a%degrees = [7, 17]
         a%min_points = 6
         call a%set_policy("sector", err)
         if (.not. allocated(err)) call a%validate(err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         open (newunit=unit, status="scratch", action="readwrite")
         pp = new_prettyprinter(unit=unit, fmt_int="i3.3")
         call a%print_table(pp)
         call read_printout(unit, lines, nline)
         close (unit)
         call check(error, printed_entry(lines, "degrees(1)", "007") .and. printed_entry(lines, "degrees(2)", "017") &
            & .and. printed_entry(lines, "edges(1)", "2.000000") .and. a%min_points == 6, &
            & "Angular table lost the integer degrees, real edges or explicit bounds")
         if (allocated(error)) return
         call a%set_policy("unknown", err)
         call check(error, allocated(err) .and. a%policy == "sector", "Invalid policy replaced the active policy")
         if (allocated(error)) return
      end associate

      do i = 1, 3
         open (newunit=unit, file=path, status="replace", action="write")
         write (unit, "(a)") 'potential.charges = "none"', &
         & "[grid.molecular]", 'preset = "coarse"', "[grid.molecular.radial]", &
            & 'mapping = "linear"', "handymod_exponent = 0.0", "[grid.molecular.angular]"
         select case (i)
         case (1)
            write (unit, "(a)") 'policy = "arc"', "spacing = [0.42]", "min_points = 0", "max_points = 0"
         case (2)
            write (unit, "(a)") 'policy = "sector"', "degrees = [35]"
         case default
            write (unit, "(a)") 'policy = "sector"', "degrees = [7, 17, 23, 35]"
         end select
         close (unit)
         call input%read_file(path, err)
         call remove_input(path)
         if (i == 3) then
            call check(error, allocated(err), "Sectors implicitly reused four preset bands")
            return
         end if
         if (.not. allocated(err)) call input%write_file(json, err)
         if (.not. allocated(err)) call input%read_file(json, err)
         call remove_input(json)
         if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         associate (a => input%grid%molecular%angular)
            call check(error, .not. allocated(a%edges) .and. a%min_points == 0 .and. a%max_points == 0, &
               & "Single band or zero bounds were lost upon re-reading the preset")
         end associate
         if (allocated(error)) return
      end do
   end subroutine check_molecular_bands

   !> Build all molecular partitions from input and retain their controls through a round trip
   !>
   !> @param[out] error Test failure
   subroutine check_molecular_partitions(error)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      class(moist_math_grid_3d_type), allocatable :: grid, wider
      type(structure_type) :: mol
      integer :: unit, stat, variant
      integer, parameter :: schemes(3) = [partition_becke, partition_ssf, partition_pvoronoi]
      real(wp), parameter :: upsampfac(3) = [0.0_wp, 1.25_wp, 2.0_wp]
      character(len=4), parameter :: factors(3) = ["0.0 ", "1.25", "2.0 "]
      character(len=8), parameter :: names(3) = ["BECKE   ", "SsF     ", "pvoronoi"]
      character(len=*), parameter :: path = "moist-test-moz-input-partitions.toml"

      call new(mol, [1, 8], reshape([0.0_wp, 0.0_wp, 0.0_wp, 1.5_wp, 0.0_wp, 0.0_wp], [3, 2]))
      do variant = 1, size(schemes)
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         write (unit, "(a)", iostat=stat) "[potential]", 'charges = "none"', &
            & "[grid]", 'kind = "Molecular"', "[grid.molecular]", &
            & 'partition = "'//trim(names(variant))//'"', "becke_k = 4", "ssf_a = 0.5", "power_width = 0.8", &
            & "weight_pruning_cutoff = 2e-14", "partition_pruning_cutoff = 1e-9", "dr = 1.2", "kbuffer = 1.5", &
            & "nufft_tolerance = 2e-6", "nufft_upsampfac = "//factors(variant), &
            & "[grid.molecular.radial]", "npts = 8", "rmax = 3.0", &
            & "handymod_exponent = 1.0", "[grid.molecular.angular]", "degree = 17"
         call check(error, stat, 0)
         if (allocated(error)) return
         close (unit, iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         call input%read_file(path, err)
         if (.not. allocated(err)) call input%write_file(path, err)
         if (.not. allocated(err)) call input%read_file(path, err)
         call remove_input(path)
         if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
         if (.not. allocated(err)) call grid%update(mol, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, input%grid%molecular%radial%mapping == "handymod", &
            & "An exponent without a mapping must select HandyMod")
         if (allocated(error)) return
         select type (grid)
         type is (moist_math_grid_3d_molecular_type)
            call check(error, grid%get_partition(), schemes(variant))
            if (allocated(error)) return
            select case (schemes(variant))
            case (partition_becke)
               call check(error, grid%get_becke_k(), 4)
            case (partition_ssf)
               call check(error, input%grid%molecular%ssf_a, 0.5_wp)
            case (partition_pvoronoi)
               call check(error, grid%get_power_width(), 0.8_wp)
            case default
               call check(error, .false., "Unknown partition in molecular input test")
            end select
            if (allocated(error)) return
            call check(error, grid%ngrid > 0 .and. all(grid%nrad_per_atom == 8) .and. all(grid%nang_per_atom == 110) &
               & .and. grid%get_dr() == 1.2_wp .and. grid%get_kbuffer() == 1.5_wp &
               & .and. grid%get_nufft_tol() == 2.0e-6_wp .and. grid%get_weight_threshold() == 2.0e-14_wp &
               & .and. grid%get_nufft_upsampfac() == upsampfac(variant) &
               & .and. grid%get_pruning_threshold() == 1.0e-9_wp, "Molecular grid did not use the input settings")
         class default
            call check(error, .false., "Molecular input constructed another grid kind")
         end select
         if (allocated(error)) return
         if (schemes(variant) == partition_ssf) then
            input%grid%molecular%ssf_a = 1.0_wp
            call new_spatial_grid(input%grid, wider, err)
            if (.not. allocated(err)) call wider%update(mol, err)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, wider%ngrid > grid%ngrid, "Increasing ssf_a did not expand the retained grid")
            if (allocated(error)) return
            deallocate (wider)
         end if
         deallocate (grid)
      end do
   end subroutine check_molecular_partitions

   !> Place the radial shells by each mapping: midpoint nodes x_i mapped onto [0, rmax]
   !>
   !> @param[out] error Test failure
   subroutine check_radial_mappings(error)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      class(moist_math_grid_3d_type), allocatable :: grid
      type(structure_type) :: mol
      integer :: unit, stat, variant, i, first
      integer, parameter :: npts = 8
      real(wp), parameter :: rmax = 4.0_wp, m = 1.0_wp
      real(wp) :: expected(npts), x, u, a, c
      character(len=8), parameter :: names(2) = ["HandyMod", "LINEAR  "], stored(2) = ["handymod", "linear  "]
      character(len=*), parameter :: path = "moist-test-moz-input-radial-mappings.toml"

      call new(mol, [1, 8], reshape([0.0_wp, 0.0_wp, 0.0_wp, 1.5_wp, 0.0_wp, 0.0_wp], [3, 2]))
      do variant = 1, size(names)
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         write (unit, "(a)", iostat=stat) "[potential]", 'charges = "none"', &
            & "[grid]", 'kind = "molecular"', "[grid.molecular.radial]", "npts = 8", "rmax = 4.0", &
            & "handymod_exponent = 1.0", 'mapping = "'//trim(names(variant))//'"', &
            & "[grid.molecular.angular]", "degree = 17"
         call check(error, stat, 0)
         if (allocated(error)) return
         close (unit, iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         call input%read_file(path, err)
         call remove_input(path)
         if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
         if (.not. allocated(err)) call grid%update(mol, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         call check(error, input%grid%molecular%radial%mapping == trim(stored(variant)), &
            & "Radial mapping name was not normalized")
         if (allocated(error)) return

         ! HandyMod with d = rmax, c = 2**m, a = c*(1 - c + d): r = d*u/(a - u*(d - c)), u = (1 + x)**m
         c = 2.0_wp**m
         a = c*(1.0_wp - c + rmax)
         do i = 1, npts
            x = -1.0_wp + real(2*i - 1, wp)/real(npts, wp)
            u = (1.0_wp + x)**m
            expected(i) = merge(rmax*u/(a - u*(rmax - c)), 0.5_wp*rmax*(1.0_wp + x), variant == 1)
         end do
         select type (grid)
         type is (moist_math_grid_3d_molecular_type)
            first = grid%atom_shell_offset(1)
            call check(error, grid%atom_shell_offset(2) - first, npts)
            if (allocated(error)) return
            call check(error, maxval(abs(grid%shell_r(first:first + npts - 1) - expected)) < 1.0e-12_wp, &
               & "Radial shells of "//trim(stored(variant))//" are not at the mapped midpoint nodes")
         class default
            call check(error, .false., "Molecular input constructed another grid kind")
         end select
         if (allocated(error)) return
         deallocate (grid)
      end do
   end subroutine check_radial_mappings

   !> The arc floor and cap must not constrain fixed degrees unless requested.
   !>
   !> @param[out] error Test failure
   subroutine check_molecular_degree_bounds(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      class(moist_math_grid_3d_type), allocatable :: grid
      type(structure_type) :: mol
      integer :: unit, stat, i
      character(len=*), parameter :: settings(*) = [character(len=54) :: &
         & '"degree": 3', '"degree": 35', '"degree": 101', &
         & '"policy": "constant", "degree": 131', &
         & '"degree": 3, "min_points": 50, "max_points": 50']
      integer, parameter :: expected(*) = [3, 35, 101, 131, 11]
      character(len=*), parameter :: path = "moist-test-moz-input-degrees.json"

      call new(mol, [8], reshape([0.0_wp, 0.0_wp, 0.0_wp], [3, 1]))
      do i = 1, size(settings)
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         write (unit, "(a)", iostat=stat) '{"potential": {"charges": "none"},', &
            & '"grid": {"kind": "molecular", "molecular": {', &
            & '"radial": {"npts": 2, "rmax": 6.0}, "angular": {'//trim(settings(i))//"}}}}"
         close (unit)
         call check(error, stat, 0)
         if (allocated(error)) return
         call input%read_file(path, err)
         call remove_input(path)
         if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
         if (.not. allocated(err)) call grid%update(mol, err)
         call check_moist_error(error, err)
         if (allocated(error)) return
         select type (grid)
         type is (moist_math_grid_3d_molecular_type)
            call check(error, all(grid%shell_degree == expected(i)), "Wrong Lebedev degree for "//trim(settings(i)))
         class default
            call check(error, .false., "Expected molecular grid")
         end select
         if (allocated(error)) return
         deallocate (grid)
      end do
   end subroutine check_molecular_degree_bounds

   !> Construct molecular grids with becke/knowles mappings, all radial rules, and arc/sector shell policies
   !>
   !> @param[out] error Test failure
   subroutine check_radial_rules_and_policies(error)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      class(moist_math_grid_3d_type), allocatable :: grid
      type(structure_type) :: mol
      integer :: unit, stat, first, last
      character(len=*), parameter :: path = "moist-test-moz-input-radial-policies.toml"
      character(len=*), parameter :: json_path = "moist-test-moz-input-radial-policies.json"

      call new(mol, [1, 8], reshape([0.0_wp, 0.0_wp, 0.0_wp, 1.5_wp, 0.0_wp, 0.0_wp], [3, 2]))

      ! 1) Knowles mapping + gauss_legendre rule + arc shell policy + TOML/JSON round trip
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)", iostat=stat) "[potential]", 'charges = "none"', &
         & "[grid]", 'kind = "molecular"', &
         & "[grid.molecular.radial]", 'rule = "gauss_legendre"', 'mapping = "knowles"', &
         & "npts = 16", "rmax = 8.0", "knowles_k = 3.0", "knowles_scale = 4.0", &
         & "[grid.molecular.angular]", 'policy = "arc"', "edges = [3.0]", "spacing = [0.8, 1.5]", &
         & "min_points = 26", "max_points = 434"
      call check(error, stat, 0)
      if (allocated(error)) return
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      if (.not. allocated(err)) call input%write_file(json_path, err)
      if (.not. allocated(err)) call input%read_file(json_path, err)
      call remove_input(json_path)
      if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
      if (.not. allocated(err)) call grid%update(mol, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      select type (grid)
      type is (moist_math_grid_3d_molecular_type)
         call check(error, maxval(grid%shell_r) <= 8.0_wp + 1.0e-12_wp, "Knowles shells exceeded rmax cutoff")
         if (allocated(error)) return
         call check(error, minval(grid%shell_npts) >= 26 .and. maxval(grid%shell_npts) <= 434, &
            & "Arc shell policy did not respect min_points/max_points")
         if (allocated(error)) return
         call check(error, minval(grid%shell_npts) < maxval(grid%shell_npts), &
            & "Arc shell policy produced constant angular counts")
      class default
         call check(error, .false., "Expected molecular grid")
      end select
      if (allocated(error)) return
      deallocate (grid)

      ! 2) Becke mapping (fixed scale & radius_factor) + chebyshev2 rule + sector shell policy
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)", iostat=stat) "[potential]", 'charges = "none"', &
         & "[grid]", 'kind = "molecular"', &
         & "[grid.molecular.radial]", 'rule = "chebyshev2"', 'mapping = "becke"', &
         & "npts = 16", "rmax = 6.0", "becke_radius_factor = 0.5", &
         & "[grid.molecular.angular]", 'policy = "sector"', "edges = [2.0]", "degrees = [7, 17]"
      call check(error, stat, 0)
      if (allocated(error)) return
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
      if (.not. allocated(err)) call grid%update(mol, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      select type (grid)
      type is (moist_math_grid_3d_molecular_type)
         first = grid%atom_shell_offset(1)
         last = grid%atom_shell_offset(2) - 1
         call check(error, maxval(grid%shell_r) <= 6.0_wp + 1.0e-12_wp, "Becke shells exceeded rmax cutoff")
         if (allocated(error)) return
         call check(error, minval(grid%shell_degree(first:last)) == 7 .and. &
            & maxval(grid%shell_degree(first:last)) == 17, "Sector shell policy degrees mismatch")
      class default
         call check(error, .false., "Expected molecular grid")
      end select
      if (allocated(error)) return
      deallocate (grid)

      ! 3) Stretched two-zone mapping + single-band arc policy with explicit empty edges
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)", iostat=stat) "[potential]", 'charges = "none"', &
         & "[grid]", 'kind = "molecular"', &
         & "[grid.molecular.radial]", 'mapping = "stretched"', "npts = 20", "rmax = 24.0", &
         & "stretched_ratio = 2.5", "stretched_transition = 0.55", "stretched_width = 0.12", &
         & "[grid.molecular.angular]", 'policy = "arc"', "edges = []", "spacing = [1.0]", &
         & "min_points = 14", "max_points = 302"
      call check(error, stat, 0)
      if (allocated(error)) return
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
      if (.not. allocated(err)) call grid%update(mol, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      select type (grid)
      type is (moist_math_grid_3d_molecular_type)
         first = grid%atom_shell_offset(1)
         last = grid%atom_shell_offset(2) - 1
         call check(error, (grid%shell_r(last) - grid%shell_r(last - 1)) > &
            & 1.5_wp*(grid%shell_r(first + 1) - grid%shell_r(first)), &
            & "Stretched mapping did not widen outer radial spacing")
      class default
         call check(error, .false., "Expected molecular grid")
      end select
      if (allocated(error)) return
      deallocate (grid)

      ! 4) Files without a preset retain the original PR grid
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)", iostat=stat) "[potential]", 'charges = "none"', "[grid]", 'kind = "molecular"'
      call check(error, stat, 0)
      if (allocated(error)) return
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      if (.not. allocated(err)) call new_spatial_grid(input%grid, grid, err)
      if (.not. allocated(err)) call grid%update(mol, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      select type (grid)
      type is (moist_math_grid_3d_molecular_type)
         call check(error, grid%ngrid > 0 .and. all(grid%nrad_per_atom == 50) .and. &
            & grid%get_power_width() == 1.0_wp .and. grid%get_nufft_tol() == 1.0e-6_wp, &
            & "A file without a preset changed its molecular grid")
      class default
         call check(error, .false., "Expected molecular grid")
      end select
      if (allocated(error)) return
      deallocate (grid)

      ! Reject mismatched arc spacing length
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)", iostat=stat) "[grid.molecular.angular]", 'policy = "arc"', "spacing = [0.5, 0.6]"
      call check(error, stat, 0)
      if (allocated(error)) return
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      call check(error, allocated(err), "Accepted mismatched arc spacing length")
      if (allocated(error)) return

      ! Reject unknown rule
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)", iostat=stat) "[grid.molecular.radial]", 'rule = "simpson"'
      call check(error, stat, 0)
      if (allocated(error)) return
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      call check(error, allocated(err), "Accepted unknown radial rule")
      if (allocated(error)) return

      call input%init_defaults()
      call check(error, input%grid%molecular%radial%rule == "midpoint" .and. &
         & input%grid%molecular%radial%mapping == "handymod" .and. &
         & input%grid%molecular%angular%policy == "constant" .and. &
         & allocated(input%grid%molecular%angular%edges) .and. &
         & allocated(input%grid%molecular%angular%spacing) .and. &
         & size(input%grid%molecular%angular%edges) == 3 .and. &
         & size(input%grid%molecular%angular%spacing) == 4 .and. &
         & .not. allocated(input%grid%molecular%angular%degrees) .and. &
         & .not. allocated(input%grid%molecular%radial%becke_scale), &
         & "Defaults did not restore expected molecular grid settings")
   end subroutine check_radial_rules_and_policies

   !> Reject invalid partition controls, grid sizes, thresholds and obsolete flat keys
   !>
   !> @param[out] error Test failure
   subroutine check_invalid_grids(error)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      integer :: unit, stat, i
      character(len=*), parameter :: path = "moist-test-moz-input-invalid-grids.toml"
      character(len=40), parameter :: bad(32) = [character(len=40) :: &
         & 'partition = "unknown"', "npts = 0", "degree = -1", "rmax = -1.0", &
         & "handymod_exponent = 0.0", "dr = 0.0", "kbuffer = -1.0", "nufft_tolerance = 0.0", &
         & "becke_k = 0", "ssf_a = 0.0", "ssf_a = 1.1", "power_width = 0.0", &
         & "weight_pruning_cutoff = -1.0", "partition_pruning_cutoff = -1.0", "partition_pruning_cutoff = 1.0", &
         & "nx = 1", "npts = 1", "dr = 0.6", "nrad = 50", &
         & "nrad = 50", "angular_degree = 17", "rmax = 10.0", "handymod_exponent = 2.0", &
         & "weight_threshold = 1e-14", "pruning_threshold = 0.0", &
         & "nufft_upsampfac = -1.0", "nufft_upsampfac = 0.5", "nufft_upsampfac = 1.0", &
         & "nufft_upsampfac = nan", "nufft_upsampfac = inf", "nufft_upsampfac = -inf", &
         & 'mapping = "logarithmic"']

      do i = 1, size(bad)
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         select case (i)
         case (2, 4, 5, 32)
            write (unit, "(a)", iostat=stat) "[grid.molecular.radial]", trim(bad(i))
         case (3)
            write (unit, "(a)", iostat=stat) "[grid.molecular.angular]", trim(bad(i))
         case (16)
            write (unit, "(a)", iostat=stat) "[grid.cartesian]", trim(bad(i))
         case (17)
            write (unit, "(a)", iostat=stat) "[grid.radial]", trim(bad(i))
         case (18:19)
            write (unit, "(a)", iostat=stat) "[grid]", trim(bad(i))
         case default
            write (unit, "(a)", iostat=stat) "[grid.molecular]", trim(bad(i))
         end select
         call check(error, stat, 0)
         if (allocated(error)) return
         close (unit, iostat=stat)
         call check(error, stat, 0)
         if (allocated(error)) return
         call input%read_file(path, err)
         call remove_input(path)
         call check(error, allocated(err), more="accepted invalid grid setting: "//trim(bad(i)))
         if (allocated(error)) return
         call check(error, index(err%message, "grid") > 0, more=err%message)
         if (allocated(error)) return
      end do
   end subroutine check_invalid_grids

   !> Read both water LJ presets with SPC/E charges, preserve them on round trip and build both models
   subroutine check_water_presets(error)
      !> Test error
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      class(model_moz_input_type), allocatable :: input
      type(moist_context_type), target :: ctx
      type(solvent_system_type) :: system
      type(structure_type) :: mol
      type(potential_sites_type) :: sites
      class(solvation_model_type), allocatable :: model
      integer :: unit, dim, variant
      character(len=5), parameter :: presets(2) = ["spce ", "cspce"]
      character(len=*), parameter :: path = "moist-test-moz-input-water-presets.toml"

      call new_context(ctx, verbosity=0, nthreads=1)
      call new_water_system(system, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call new_spce_water_geometry(mol)
      do dim = 1, 2
         do variant = 1, size(presets)
            call new_input(input, dim)
            call check(error, size(input%solvent_potential%lj) == 4 .and. input%solvent_potential%lj(1) == "cspce" &
               & .and. size(input%solvent_potential%charges) == 2 .and. input%solvent_potential%charges(1) == "spce" &
               & .and. input%solvent_potential%charges(2) == "resp-solvent", &
               & "Default solvent must select cSPC/E and SPC/E first")
            if (allocated(error)) return
            open (newunit=unit, file=path, status="replace", action="write")
            write (unit, "(a)") "[potential]", &
               & 'lj = "'//trim(presets(variant))//'"', 'charges = "spce"', &
               & "[solvent.potential]", 'lj = "'//trim(presets(variant))//'"', 'charges = "spce"'
            close (unit)
            call input%read_file(path, err)
            if (.not. allocated(err)) call input%write_file(path, err)
            if (.not. allocated(err)) call input%read_file(path, err)
            call remove_input(path)
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, size(input%potential%lj) == 1 .and. input%potential%lj(1) == trim(presets(variant)) &
               & .and. size(input%potential%charges) == 1 .and. input%potential%charges(1) == "spce" &
               & .and. size(input%solvent_potential%lj) == 1 &
               & .and. input%solvent_potential%lj(1) == trim(presets(variant)) &
               & .and. size(input%solvent_potential%charges) == 1 .and. input%solvent_potential%charges(1) == "spce")
            if (allocated(error)) return
            call small_grid(input)
            call input%new_model(ctx, system, model, err)
            if (.not. allocated(err)) call model%update(mol, err)
            if (.not. allocated(err)) then
               select type (model)
               type is (model_moz_1d_type)
                  call model%potential%sites(sites, err)
               type is (model_moz_3d_type)
                  call model%potential%sites(sites, err)
               end select
            end if
            call check_moist_error(error, err)
            if (allocated(error)) return
            call check(error, all(sites%q == [-0.8476_wp, 0.4238_wp, 0.4238_wp]) &
               & .and. all(sites%pair%covered))
            if (allocated(error)) return
            if (variant == 1) then
               call check(error, all(sites%pair%epsilon(2:3) == 0.0_wp))
            else
               call check(error, all(sites%pair%epsilon(2:3) > 0.0_wp))
            end if
            if (allocated(error)) return
            deallocate (model)
         end do
      end do
   end subroutine check_water_presets

   !> The input overloads build models that wait for update; update checks the solute charge
   !>
   !> - The input is left as given; the constructor validates a copy
   !> - A charge mismatch or a wrong charge count leaves the model not updated
   !> - Inputs without restored defaults are refused
   subroutine check_construction(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_1d_input_type) :: input_1d
      type(model_moz_3d_input_type) :: input_3d, raw
      type(model_moz_1d_type) :: model_1d
      type(model_moz_3d_type) :: model_3d
      type(moist_context_type), target :: ctx
      type(solvent_system_type) :: system
      type(structure_type) :: mol

      call new_context(ctx, verbosity=0, nthreads=1)
      call new_water_system(system, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call new(mol, [17], reshape([0.0_wp, 0.0_wp, 0.0_wp], [3, 1]), charge=-1.0_wp)

      call input_1d%init_defaults()
      input_1d%potential%q = [-1.0_wp]
      input_1d%solvent_potential%mixing = "Geometric"
      call small_grid(input_1d)
      call new_moz_1d_model(model_1d, ctx, input_1d, system, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error,.not. model_1d%is_updated() .and. model_1d%has_solvent() .and. .not. model_1d%solvent_solved() &
         & .and. model_1d%rgrid%npts == 32 .and. model_1d%potential%mixing() == lj_mixing_geometric &
         & .and. input_1d%solvent_potential%mixing == "Geometric")
      if (allocated(error)) return
      call model_1d%update(mol, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, model_1d%is_updated() .and. model_1d%atom_count() == 1)
      if (allocated(error)) return
      mol%charge = 0.0_wp
      call model_1d%update(mol, err)
      call check(error, allocated(err), more="an inconsistent molecular charge was accepted in 1D")
      if (allocated(error)) return
      call check(error, index(err%message, "Charges sum to -1.000000 e") > 0, more=err%message)
      if (allocated(error)) return
      call check(error,.not. model_1d%is_updated() .and. .not. model_1d%potential%is_updated() &
         & .and. model_1d%atom_count() == 0, more="a rejected charge sum left the 1D model updated")
      if (allocated(error)) return
      mol%charge = -1.0_wp

      ! One charge too many for the structure
      input_1d%potential%q = [-1.0_wp, 0.0_wp]
      call new_moz_1d_model(model_1d, ctx, input_1d, system, err)
      if (.not. allocated(err)) call model_1d%update(mol, err)
      call check(error, allocated(err), more="two charges for one atom were accepted")
      if (allocated(error)) return
      call check(error, index(err%message, "2 values") > 0 .and. .not. model_1d%is_updated(), more=err%message)
      if (allocated(error)) return

      call input_3d%init_defaults()
      input_3d%potential%q = [-1.0_wp]
      input_3d%solvent_potential%mixing = "geometric"
      call small_grid(input_3d)
      call new_moz_3d_model(model_3d, ctx, input_3d, system, err)
      if (.not. allocated(err)) call model_3d%update(mol, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, model_3d%is_updated() .and. model_3d%atom_count() == 1 .and. model_3d%has_solvent() &
         & .and. .not. model_3d%solvent_solved() .and. model_3d%grid%ngrid == 4096 &
         & .and. model_3d%potential%mixing() == lj_mixing_geometric)
      if (allocated(error)) return

      ! Charges summing to -1 for a neutral structure
      mol%charge = 0.0_wp
      call model_3d%update(mol, err)
      call check(error, allocated(err), more="an inconsistent molecular charge was accepted")
      if (allocated(error)) return
      call check(error, index(err%message, "Charges sum to -1.000000 e") > 0, more=err%message)
      if (allocated(error)) return

      call new_moz_3d_model(model_3d, ctx, raw, system, err)
      call check(error, allocated(err), more="an input without defaults was accepted")
      if (allocated(error)) return
      call check(error, index(err%message, "init_defaults") > 0, more=err%message)
   end subroutine check_construction

   !> `[solvent]` name and state point build the solvent system; a host solvent system takes precedence
   !>
   !> - Without a name the host supplies the solvent
   !> - A failed polymorphic construction leaves the model unallocated
   subroutine check_solvent_settings(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_1d_input_type) :: input_1d
      type(model_moz_3d_input_type) :: input_3d
      type(model_moz_1d_type) :: model_1d
      class(solvation_model_type), allocatable :: model
      type(moist_context_type), target :: ctx
      type(solvent_system_type) :: system, water
      integer :: unit, stat
      character(len=*), parameter :: path = "moist-test-moz-input-solvent.toml"

      call new_context(ctx, verbosity=0, nthreads=1)
      call new_water_system(water, err)
      call check_moist_error(error, err)
      if (allocated(error)) return

      call input_1d%init_defaults()
      call input_1d%new_system(system, err)
      call check(error, allocated(err), more="a solvent system without a name was built")
      if (allocated(error)) return
      call check(error, index(err%message, "solvent.name") > 0, more=err%message)
      if (allocated(error)) return

      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)") "[potential]", "q = [-1.0]", "[solvent]", 'name = "methanol"', "temperature = 310.0", &
         & "pressure = 2.0e5", 'closure = "KH"', "[solvent.potential]", 'lj = "uff"', 'charges = "resp-solvent"'
      close (unit)
      call input_1d%read_file(path, err)
      call remove_input(path)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, allocated(input_1d%solvent_state%name) .and. allocated(input_1d%solvent_state%temperature) &
         & .and. allocated(input_1d%solvent_state%pressure), more="solvent name and state point not read")
      if (allocated(error)) return
      call check(error, input_1d%solvent_state%name == "methanol" .and. input_1d%solvent_state%temperature == 310.0_wp &
         & .and. input_1d%solvent_state%pressure == 2.0e5_wp .and. input_1d%uv%solvent%closure == "KH")
      if (allocated(error)) return
      call input_1d%new_system(system, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, system%temperature == 310.0_wp .and. system%pressure_si == 2.0e5_wp)
      if (allocated(error)) return

      ! Methanol of the file has six sites; the water of the host has three
      call small_grid(input_1d)
      call new_moz_1d_model(model_1d, ctx, input_1d, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, model_1d%solvent_nsite(), 6)
      if (allocated(error)) return
      ! The default solvent lists fall back to GAFF2 and RESP charges for methanol
      call input_1d%solvent_potential%init_defaults()
      call new_moz_1d_model(model_1d, ctx, input_1d, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, model_1d%solvent_nsite(), 6)
      if (allocated(error)) return
      call new_moz_1d_model(model_1d, ctx, input_1d, water, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, model_1d%solvent_nsite(), 3)
      if (allocated(error)) return

      ! Invalid state points
      input_1d%solvent_state%temperature = -1.0_wp
      call input_1d%validate(err)
      call check(error, allocated(err), more="a negative temperature was accepted")
      if (allocated(error)) return
      deallocate (input_1d%solvent_state%temperature)
      input_1d%solvent_state%name = " "
      call input_1d%new_system(system, err)
      call check(error, allocated(err), more="a blank solvent name was accepted")
      if (allocated(error)) return

      ! Polymorphic construction from the file's solvent
      call input_3d%init_defaults()
      input_3d%solvent_state%name = "water"
      input_3d%potential%q = [-1.0_wp]
      call small_grid(input_3d)
      call input_3d%new_model(ctx, model, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, allocated(model), more="no model was built")
      if (allocated(error)) return
      deallocate (model)
      input_3d%solvent_state%name = "no-such-solvent"
      call input_3d%new_model(ctx, model, err)
      call check(error, allocated(err) .and. .not. allocated(model), more="an unknown solvent built a model")
   end subroutine check_solvent_settings

   !> LJ tables in order of precedence; a bare name is a one-entry list
   !>
   !> - Each atom takes the first table covering it: GAFF2 types methane, UFF fills argon
   !> - Empty lists, unknown or repeated tables and custom LJ beside another table are refused
   subroutine check_lj_tables(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_1d_input_type) :: input
      type(model_moz_1d_type) :: model
      type(moist_context_type), target :: ctx
      type(solvent_system_type) :: system
      type(structure_type) :: mol
      type(potential_sites_type) :: sites
      integer :: unit, stat, i
      character(len=*), parameter :: path = "moist-test-moz-input-lj.toml"
      character(len=16), parameter :: refused(2, 4) = reshape([character(len=16) :: &
         & "uff", "uff", "custom", "uff", "gaff", "", "uff", "lj"], [2, 4])

      call new_context(ctx, verbosity=0, nthreads=1)
      call new_water_system(system, err)
      call check_moist_error(error, err)
      if (allocated(error)) return

      call input%init_defaults()
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)") "[potential]", 'lj = ["GAFF2", " uff"]', 'charges = "none"', &
         & "[solvent.potential]", 'lj = "cspce"'
      close (unit)
      call input%read_file(path, err)
      if (.not. allocated(err)) call input%write_file(path, err)
      if (.not. allocated(err)) call input%read_file(path, err)
      call remove_input(path)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, size(input%potential%lj) == 2 .and. size(input%solvent_potential%lj) == 1, &
         & more="LJ lists not kept")
      if (allocated(error)) return
      call check(error, input%potential%lj(1) == "gaff2" .and. input%potential%lj(2) == "uff" &
         & .and. input%solvent_potential%lj(1) == "cspce")
      if (allocated(error)) return

      ! Methane with a distant argon atom, in bohr
      call new(mol, [6, 1, 1, 1, 1, 18], reshape([0.0_wp, 0.0_wp, 0.0_wp, 1.19_wp, 1.19_wp, 1.19_wp, &
         & -1.19_wp, -1.19_wp, 1.19_wp, -1.19_wp, 1.19_wp, -1.19_wp, 1.19_wp, -1.19_wp, -1.19_wp, &
         & 12.0_wp, 0.0_wp, 0.0_wp], [3, 6]))
      call small_grid(input)
      call new_moz_1d_model(model, ctx, input, system, err)
      if (.not. allocated(err)) call model%update(mol, err)
      if (.not. allocated(err)) call model%potential%sites(sites, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, all(index(sites%pair%label(:5), "/GAFF") > 0) .and. index(sites%pair%label(6), "/UFF") > 0, &
         & more="GAFF2 then UFF: "//sites%pair%label(1)//" "//sites%pair%label(6))
      if (allocated(error)) return
      input%potential%lj = [character(len=16) :: "uff", "gaff2"]
      call new_moz_1d_model(model, ctx, input, system, err)
      if (.not. allocated(err)) call model%update(mol, err)
      if (.not. allocated(err)) call model%potential%sites(sites, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, all(index(sites%pair%label, "/UFF") > 0), more="UFF first: "//sites%pair%label(1))
      if (allocated(error)) return

      do i = 1, size(refused, 2)
         call input%init_defaults()
         input%potential%charges = [character(len=24) :: "none"]
         input%potential%lj = pack(refused(:, i), refused(:, i) /= "")
         if (refused(2, i) == "lj") input%potential%lj = [character(len=16) ::]
         call input%validate(err)
         call check(error, allocated(err), more="LJ tables accepted: "//refused(1, i)//refused(2, i))
         if (allocated(error)) return
      end do
   end subroutine check_lj_tables

   !> Charge choices: custom, none, spce, ec and the full table names; solute and solvent sides
   subroutine check_charge_choices(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      type(model_moz_1d_input_type) :: input_1d
      integer :: i, unit, stat
      character(len=*), parameter :: path = "moist-test-moz-input-charges.toml"
      character(len=24), parameter :: solute_refused(4) = [character(len=24) :: &
         & "fixed", "cspce", "resp-solvent", "resp"]
      character(len=24), parameter :: solvent_refused(4) = [character(len=24) :: &
         & "ec", "cspce", "hirshfeld", "mbis-vacuum"]
      character(len=24), parameter :: lists_refused(2, 3) = reshape([character(len=24) :: &
         & "spce", "spce", "spce", "ec", "spce", "custom"], [2, 3])

      call input%init_defaults()
      input%potential%charges = [character(len=24) :: "none"]
      input%solvent_potential%charges = [character(len=24) :: "Hirshfeld-Conductor"]
      call input%validate(err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, input%solvent_potential%charges(1) == "hirshfeld-conductor", &
         & more="table charge name: "//trim(input%solvent_potential%charges(1)))
      if (allocated(error)) return

      do i = 1, size(solute_refused)
         call input%init_defaults()
         input%potential%charges = [character(len=24) :: solute_refused(i)]
         call input%validate(err)
         call check(error, allocated(err), more="solute charges accepted: "//trim(solute_refused(i)))
         if (allocated(error)) return
      end do
      do i = 1, size(solvent_refused)
         call input%init_defaults()
         input%potential%charges = [character(len=24) :: "none"]
         input%solvent_potential%charges = [character(len=24) :: solvent_refused(i)]
         call input%validate(err)
         call check(error, allocated(err), more="solvent charges accepted: "//trim(solvent_refused(i)))
         if (allocated(error)) return
      end do

      ! Charge lists keep their order; whole-side choices stand alone
      call input%init_defaults()
      input%potential%charges = [character(len=24) :: "none"]
      input%solvent_potential%charges = [character(len=24) :: " SPCE", "Hirshfeld-Solvent"]
      call input%validate(err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, input%solvent_potential%charges(1) == "spce" &
         & .and. input%solvent_potential%charges(2) == "hirshfeld-solvent")
      if (allocated(error)) return
      do i = 1, size(lists_refused, 2)
         call input%init_defaults()
         input%potential%charges = [character(len=24) :: "none"]
         input%solvent_potential%charges = lists_refused(:, i)
         call input%validate(err)
         call check(error, allocated(err), more="solvent charges accepted: "//lists_refused(1, i)//lists_refused(2, i))
         if (allocated(error)) return
      end do
      call input%init_defaults()
      input%potential%charges = [character(len=24) :: "none", "spce"]
      call input%validate(err)
      call check(error, allocated(err), more="neutral solute charges beside SPC/E were accepted")
      if (allocated(error)) return
      call check(error, index(err%message, "only charge choice") > 0, more=err%message)
      if (allocated(error)) return
      call input%init_defaults()
      input%potential%charges = [character(len=24) ::]
      call input%validate(err)
      call check(error, allocated(err), more="an empty charge list was accepted")
      if (allocated(error)) return

      ! Custom charges need q, and q needs custom charges
      call input%init_defaults()
      call input%validate(err)
      call check(error, allocated(err), more="custom charges without q were accepted")
      if (allocated(error)) return
      input%potential%q = [0.0_wp]
      input%potential%charges = [character(len=24) :: "spce"]
      call input%validate(err)
      call check(error, allocated(err), more="q without custom charges was accepted")
      if (allocated(error)) return

      ! EC fits on a volume grid only
      call input_1d%init_defaults()
      input_1d%potential%charges = [character(len=24) :: "ec"]
      call input_1d%validate(err)
      call check(error, allocated(err), more="EC charges were accepted in 1D")
      if (allocated(error)) return
      call check(error, index(err%message, "volume grid") > 0, more=err%message)
      if (allocated(error)) return

      ! EC fit settings on the solvent side reach validation, which names the solute side
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)") "[potential]", 'charges = "none"', "[solvent.potential]", 'charges = "ec"', &
         & "[solvent.potential.ec]", "outer_distance = 2.0"
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      call check(error, allocated(err), more="EC charges were accepted on the solvent side")
      if (allocated(error)) return
      call check(error, index(err%message, "solute potential") > 0, more=err%message)
   end subroutine check_charge_choices

   !> EC fit settings are read with `charges = "ec"` and reach the EC term of the model
   subroutine check_ec_settings(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      type(model_moz_3d_type) :: model
      type(moist_context_type), target :: ctx
      type(solvent_system_type) :: system
      type(structure_type) :: mol
      integer :: unit, stat
      character(len=*), parameter :: path = "moist-test-moz-input-ec.toml"

      call new_context(ctx, verbosity=0, nthreads=1)
      call new_water_system(system, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call new(mol, [17], reshape([0.0_wp, 0.0_wp, 0.0_wp], [3, 1]), charge=-1.0_wp)
      call input%init_defaults()
      call check(error, input%potential%ec%inner_scale == 1.0_wp &
         & .and. input%potential%ec%outer_distance == 5.0_wp .and. input%potential%ec%switch_width == 1.0_wp &
         & .and. input%potential%ec%restraint_strength == 1.0e-4_wp &
         & .and. input%potential%ec%multipole_order == 1 .and. input%potential%ec%multipole_restraint == 1.0e-7_wp, &
         & more="EC defaults differ from the EC term")
      if (allocated(error)) return
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)") "[potential]", 'charges = "ec"', "[potential.ec]", "inner_scale = 1.5", &
         & "outer_distance = 3.5", "switch_width = 0.5", "restraint_strength = -1.0", "charge_penalty = 0.2", &
         & "multipole_order = 2", "multipole_restraint = 2.5e-6"
      close (unit)
      call input%read_file(path, err)
      if (.not. allocated(err)) call input%write_file(path, err)
      if (.not. allocated(err)) call input%read_file(path, err)
      call remove_input(path)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error, input%potential%ec%inner_scale == 1.5_wp &
         & .and. input%potential%ec%outer_distance == 3.5_wp .and. input%potential%ec%switch_width == 0.5_wp &
         & .and. input%potential%ec%restraint_strength == -1.0_wp &
         & .and. input%potential%ec%charge_penalty == 0.2_wp &
         & .and. input%potential%ec%multipole_order == 2 .and. input%potential%ec%multipole_restraint == 2.5e-6_wp, &
         & more="EC fit settings not read")
      if (allocated(error)) return

      ! The negative restraint reaches the EC term, which refuses it at update
      call small_grid(input)
      call new_moz_3d_model(model, ctx, input, system, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call model%update(mol, err)
      call check(error, allocated(err), more="a negative EC restraint reached no EC term")
      if (allocated(error)) return
      call check(error, index(err%message, "EC fit requires positive") > 0, more=err%message)
      if (allocated(error)) return

      input%potential%ec%restraint_strength = 0.02_wp
      call new_moz_3d_model(model, ctx, input, system, err)
      if (.not. allocated(err)) call model%update(mol, err)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call input%init_defaults()
      call check(error, input%potential%ec%inner_scale == 1.0_wp &
         & .and. input%potential%ec%outer_distance == 5.0_wp, more="EC shell defaults not restored")
      if (allocated(error)) return
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)") "[potential]", 'charges = "ec"', "[potential.ec]", "exclusion_start = 9.0"
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      call check(error, allocated(err), more="obsolete EC exclusion_start accepted")
      if (allocated(error)) return
      call check(error, index(err%message, "Unknown") > 0, more=err%message)
   end subroutine check_ec_settings

   !> Read the checkpoint group and reject invalid names and intervals
   subroutine check_checkpoint_settings(error)
      type(error_type), allocatable, intent(out) :: error
      type(moist_error), allocatable :: err
      type(model_moz_3d_input_type) :: input
      integer :: unit, stat
      character(len=*), parameter :: path = "moist-test-moz-input-checkpoint.toml"

      call input%init_defaults()
      call check(error, input%checkpoint%enabled .and. input%checkpoint%vv%interval == 0 &
         & .and. input%checkpoint%uv%interval == 0 .and. .not. allocated(input%checkpoint%vv%file) &
         & .and. .not. allocated(input%checkpoint%uv%guess) .and. .not. allocated(input%checkpoint%vv%directory), &
         & more="unexpected checkpoint defaults")
      if (allocated(error)) return
      open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
      call check(error, stat, 0)
      if (allocated(error)) return
      write (unit, "(a)") "[potential]", "q = [-1.0]", "[checkpoint]", "enabled = false", "[checkpoint.vv]", &
         & 'file = "water.mbin"', "interval = 3", 'directory = "cache"', &
         & "[checkpoint.uv]", 'guess = "start.mbin"', "interval = 2"
      close (unit)
      call input%read_file(path, err)
      call remove_input(path)
      call check_moist_error(error, err)
      if (allocated(error)) return
      call check(error,.not. input%checkpoint%enabled .and. input%checkpoint%vv%interval == 3 &
         & .and. input%checkpoint%uv%interval == 2, more="checkpoint switch or intervals not read")
      if (allocated(error)) return
      call check(error, allocated(input%checkpoint%vv%file) .and. allocated(input%checkpoint%uv%guess) &
         & .and. allocated(input%checkpoint%vv%directory) .and. .not. allocated(input%checkpoint%uv%file), &
         & more="checkpoint files not read")
      if (allocated(error)) return
      call check(error, input%checkpoint%vv%file == "water.mbin" .and. input%checkpoint%uv%guess == "start.mbin" &
         & .and. input%checkpoint%vv%directory == "cache")
      if (allocated(error)) return

      input%checkpoint%uv%interval = -1
      call input%validate(err)
      call check(error, allocated(err), more="a negative checkpoint interval was accepted")
      if (allocated(error)) return
      input%checkpoint%uv%interval = 1
      input%checkpoint%uv%file = " "
      call input%validate(err)
      call check(error, allocated(err), more="a blank checkpoint file was accepted")
      if (allocated(error)) return
      deallocate (input%checkpoint%uv%file)
      input%checkpoint%uv%directory = ""
      call input%validate(err)
      call check(error, allocated(err), more="a blank checkpoint directory was accepted")
   end subroutine check_checkpoint_settings

   !> Automatic names in the checkpoint directory; explicit files and guesses as given
   subroutine check_checkpoint_names(error)
      type(error_type), allocatable, intent(out) :: error
      type(moz_checkpoint_files_type) :: files
      type(solvent_vv_parameters_type) :: params
      type(moz_file_checkpoint_type) :: store
      character(len=*), parameter :: stem = "vv_rism_solvent_175_drism_"

      call check(error, vv_checkpoint_name(water_id, "DRISM", " PSE3") == stem//"pse3.mbin", &
         & more=vv_checkpoint_name(water_id, "DRISM", " PSE3"))
      if (allocated(error)) return

      ! Automatic VV name in a directory, then the other closures' files in the same directory
      call files%init_defaults()
      files%directory = "cache"
      call params%init_defaults()
      params%theory = "DRISM"
      params%closure = "KH"
      call new_vv_checkpoint(files, water_id, params, store)
      call check(error, store%file == "cache/"//stem//"kh.mbin", more=store%file)
      if (allocated(error)) return
      call check(error, size(store%guesses) == 5, more="expected the own file and four other closures")
      if (allocated(error)) return
      call check(error, trim(store%guesses(1)) == store%file &
         & .and. trim(store%guesses(2)) == "cache/"//stem//"hnc.mbin", more=trim(store%guesses(2)))
      if (allocated(error)) return

      ! Explicit file: no directory, no other closures
      files%file = "water.mbin"
      call new_vv_checkpoint(files, water_id, params, store)
      call check(error, store%file == "water.mbin" .and. size(store%guesses) == 1, more=store%file)
      if (allocated(error)) return

      ! Automatic UV name in a directory with a trailing separator
      call files%init_defaults()
      files%directory = "out/"
      call new_uv_checkpoint(files, "uv_rism_3d.mbin", store)
      call check(error, store%file == "out/uv_rism_3d.mbin" .and. size(store%guesses) == 1, more=store%file)
   end subroutine check_checkpoint_names

   !> Allocate and default one input; 1 selects 1D, 2 selects 3D
   !>
   !> @param[out] input  input with restored defaults
   !> @param[in]  dim    1 for 1D, 2 for 3D
   subroutine new_input(input, dim)
      !> Input with restored defaults
      class(model_moz_input_type), allocatable, intent(out) :: input
      !> 1 for 1D, 2 for 3D
      integer, intent(in) :: dim
      if (dim == 1) then
         allocate (model_moz_1d_input_type :: input)
      else
         allocate (model_moz_3d_input_type :: input)
      end if
      call input%init_defaults()
   end subroutine new_input

   !> Small radial and Cartesian grids for construction tests
   !>
   !> @param[inout] input  input settings
   subroutine small_grid(input)
      !> Input settings
      class(model_moz_input_type), intent(inout) :: input
      input%grid%radial%npts = 32
      input%grid%radial%dr = 1.0_wp
      input%grid%cartesian%nx = 16
      input%grid%cartesian%ny = 16
      input%grid%cartesian%nz = 16
      input%grid%cartesian%dr = 1.0_wp
      input%grid%cartesian%margin = 2.0_wp
   end subroutine small_grid

   !> Remove a fixture owned by this test
   !> @param[in] path Fixture path
   subroutine remove_input(path)
      character(len=*), intent(in) :: path
      integer :: unit, stat
      open (newunit=unit, file=path, status="old", iostat=stat)
      if (stat == 0) close (unit, status="delete")
   end subroutine remove_input
end module test_moz_input
