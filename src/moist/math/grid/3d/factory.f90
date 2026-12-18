!> RISM UV grid settings and construction of Cartesian or molecular point grids
module moist_math_grid_3d_factory
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mctc_env, only: wp, error_type, fatal_error
   use mctc_io_utils, only: to_lower
   use moist_model_parameters, only: moist_model_parameters_type, print_hidden, reading_input
   use moist_math_grid_3d_base, only: moist_math_grid_3d_type
   use moist_math_grid_3d_cartesian, only: moist_math_grid_3d_cartesian_type, new_cartesian_point_grid
   use moist_math_grid_3d_molecular, only: moist_math_grid_3d_molecular_type, new_molecular_point_grid, &
      & partition_becke, partition_ssf, partition_pvoronoi
   use moist_math_grid_3d_kernel_becke, only: default_stiffness
   use moist_math_grid_3d_kernel_ssf, only: default_ssf_a
   use moist_math_grid_3d_kernel_pvoronoi, only: default_power_width
   use moist_math_grid_atomic_recipe, only: moist_math_grid_atomic_recipe_type, default_molecular_recipe, &
      & moist_math_grid_atomic_shell_type, &
      & moist_math_grid_atomic_shell_constant_type, new_constant_shell_policy, &
      & moist_math_grid_atomic_shell_sector_type, new_sector_shell_policy, &
      & moist_math_grid_atomic_shell_arc_type, new_arc_shell_policy
   use moist_math_grid_radial_rule, only: moist_math_grid_radial_rule_type, &
      & moist_math_grid_radial_rule_midpoint_type, new_midpoint_rule, &
      & moist_math_grid_radial_rule_chebyshev2_type, new_chebyshev2_rule, &
      & moist_math_grid_radial_rule_gauss_legendre_type, new_gauss_legendre_rule
   use moist_math_grid_radial_mapping, only: moist_math_grid_radial_mapping_type, &
      & moist_math_grid_radial_mapping_handymod_type, new_handymod_mapping, &
      & moist_math_grid_radial_mapping_linear_type, new_linear_mapping, &
      & moist_math_grid_radial_mapping_becke_type, new_becke_mapping, &
      & moist_math_grid_radial_mapping_knowles_type, new_knowles_mapping, &
      & moist_math_grid_radial_mapping_stretched_type, new_stretched_mapping
   implicit none(type, external)
   private
   public :: rism_grid_parameters_type, new_spatial_grid
   public :: rism_radial_grid_parameters_type, rism_cartesian_grid_parameters_type
   public :: rism_molecular_grid_parameters_type
   public :: rism_molecular_radial_parameters_type, rism_molecular_angular_parameters_type

   !> Grid kinds, resolved from the case-insensitive name by grid_kind_id
   integer, parameter :: grid_kind_unknown = 0, grid_kind_radial = 1, grid_kind_cartesian = 2, &
      & grid_kind_molecular = 3

   !> Molecular radial quadrature rules, resolved by radial_rule_id
   integer, parameter :: radial_rule_unknown = 0, radial_rule_midpoint = 1, &
      & radial_rule_chebyshev2 = 2, radial_rule_gauss_legendre = 3

   !> Molecular radial mappings, resolved from the case-insensitive name by radial_mapping_id
   integer, parameter :: radial_mapping_unknown = 0, radial_mapping_handymod = 1, &
      & radial_mapping_linear = 2, radial_mapping_becke = 3, radial_mapping_knowles = 4, &
      & radial_mapping_stretched = 5

   !> Molecular angular shell policies, resolved by angular_policy_id
   integer, parameter :: angular_policy_unknown = 0, angular_policy_constant = 1, &
      & angular_policy_arc = 2, angular_policy_sector = 3

   !> Default four-zone radial band edges for the arc angular shell policy (bohr)
   real(wp), parameter :: default_arc_edges(3) = [1.2_wp, 6.0_wp, 12.0_wp]
   !> Default target arc spacings across the four radial bands (bohr)
   real(wp), parameter :: default_arc_spacing(4) = [0.50_wp, 0.36_wp, 0.70_wp, 1.45_wp]

   !> Uniform radial UV grid settings
   type, extends(moist_model_parameters_type) :: rism_radial_grid_parameters_type
      !> Radial point count, at least two
      integer :: npts = 8192
      !> Radial spacing, bohr, positive
      real(wp) :: dr = 0.015_wp
   contains
      procedure :: init_defaults => radial_defaults
      procedure :: register_entries => radial_entries
      procedure :: validate => radial_validate
   end type rism_radial_grid_parameters_type

   !> Cartesian UV grid settings
   type, extends(moist_model_parameters_type) :: rism_cartesian_grid_parameters_type
      !> Points per axis, at least two
      integer :: nx = 128, ny = 128, nz = 128
      !> Grid spacing, bohr, positive
      real(wp) :: dr = 0.6_wp
      !> Box margin around the nuclei, bohr, nonnegative
      real(wp) :: margin = 10.0_wp
   contains
      procedure :: init_defaults => cartesian_defaults
      procedure :: register_entries => cartesian_entries
      procedure :: validate => cartesian_validate
   end type rism_cartesian_grid_parameters_type

   !> Bounded radial shells of an atom-centered molecular grid
   type, extends(moist_model_parameters_type) :: rism_molecular_radial_parameters_type
      !> Radial shell count, at least one
      integer :: npts = 50
      !> Base quadrature rule on [-1, 1]: midpoint, chebyshev2 or gauss_legendre
      character(len=16) :: rule = "midpoint"
      !> Radial mapping: stretched, handymod, linear, becke or knowles
      character(len=16) :: mapping = "handymod"
      !> Outer radius (bohr): upper bound for finite maps, rcut_upper for unbounded maps
      real(wp) :: rmax = 10.0_wp
      !> Positive HandyMod exponent
      real(wp) :: handymod_exponent = 2.0_wp
      !> Optional fixed Becke radial scale (bohr); overrides becke_radius_factor when set
      real(wp), allocatable :: becke_scale
      !> Element-scaled Becke covalent-radius multiplier (used when becke_scale is absent)
      real(wp) :: becke_radius_factor = 0.5_wp
      !> Knowles exponent k > 0 (k = 3 gives Mura-Knowles)
      real(wp) :: knowles_k = 1.5_wp
      !> Knowles radial scale (bohr)
      real(wp) :: knowles_scale = 12.0_wp
      !> Smooth two-zone stretched map: outer-to-inner spacing ratio (> 0)
      real(wp) :: stretched_ratio = 2.5_wp
      !> Smooth two-zone stretched map: normalized transition point in (0, 1)
      real(wp) :: stretched_transition = 0.55_wp
      !> Smooth two-zone stretched map: dimensionless transition width (> 0)
      real(wp) :: stretched_width = 0.12_wp
   contains
      procedure :: init_defaults => molecular_radial_defaults
      procedure :: register_entries => molecular_radial_entries
      procedure :: validate => molecular_radial_validate
   end type rism_molecular_radial_parameters_type

   !> Angular quadrature on each molecular radial shell
   type, extends(moist_model_parameters_type) :: rism_molecular_angular_parameters_type
      !> Shell policy: arc, constant or sector
      character(len=16) :: policy = "constant"
      !> Minimum angular exactness degree for constant policy, nonnegative
      integer :: degree = 35
      !> Ascending radial band edges (bohr) for arc or sector policies; optional/empty for one band
      real(wp), allocatable :: edges(:)
      !> Target arc spacing per band (bohr) for arc policy, length size(edges) + 1
      real(wp), allocatable :: spacing(:)
      !> Exactness degree per sector for sector policy, length size(edges) + 1
      integer, allocatable :: degrees(:)
      !> Hard per-shell point floor; 0 keeps the policy default (110 for arc, 0 otherwise)
      integer :: min_points = 0
      !> Hard per-shell point cap; 0 keeps the policy default (5810 for arc, unlimited otherwise)
      integer :: max_points = 0
   contains
      procedure :: init_defaults => molecular_angular_defaults
      procedure :: set_policy => molecular_angular_set_policy
      procedure :: register_entries => molecular_angular_entries
      procedure :: validate => molecular_angular_validate
   end type rism_molecular_angular_parameters_type

   !> Bounded molecular UV grid and partition settings
   type, extends(moist_model_parameters_type) :: rism_molecular_grid_parameters_type
      !> Radial shell count and placement
      type(rism_molecular_radial_parameters_type) :: radial
      !> Angular resolution of each radial shell
      type(rism_molecular_angular_parameters_type) :: angular
      !> Molecular partition: becke, ssf or pvoronoi
      character(len=16) :: partition = "pvoronoi"
      !> Becke polynomial iteration count, at least one
      integer :: becke_k = default_stiffness
      !> SSF switch half-width in (0, 1]
      real(wp) :: ssf_a = default_ssf_a
      !> Power-coordinate switch half-width, bohr**2, positive
      real(wp) :: power_width = default_power_width
      !> Absolute integration-weight cutoff, bohr**3, nonnegative
      real(wp) :: weight_pruning_cutoff = 1.0e-14_wp
      !> Bare owner-partition weight cutoff in [0, 1)
      real(wp) :: partition_pruning_cutoff = 0.0_wp
      !> Reciprocal-grid real-space spacing and period margin, bohr
      real(wp) :: dr = 0.6_wp, kbuffer = 2.0_wp
      !> Requested FINUFFT relative tolerance, positive
      real(wp) :: nufft_tolerance = 1.0e-6_wp
      !> FINUFFT internal upsampling factor, zero for automatic or greater than one
      real(wp) :: nufft_upsampfac = 0.0_wp
   contains
      procedure :: init_defaults => molecular_defaults
      procedure :: register_entries => molecular_entries
      procedure :: validate => molecular_validate
   end type rism_molecular_grid_parameters_type

   !> UV grid kind and independent settings for each kind
   !>
   !> Files keep every group; printed tables show only the selected grid
   type, extends(moist_model_parameters_type) :: rism_grid_parameters_type
      !> UV dimension: 1 (rism1d) or 3 (rism3d), default 3
      integer, private :: dimension = 3
      !> Grid kind: radial (1D only), cartesian or molecular, default cartesian
      character(len=16) :: kind = "cartesian"
      !> Uniform radial grid settings
      type(rism_radial_grid_parameters_type) :: radial
      !> Cartesian point-grid settings
      type(rism_cartesian_grid_parameters_type) :: cartesian
      !> Atom-centered point-grid settings
      type(rism_molecular_grid_parameters_type) :: molecular
   contains
      procedure :: init_defaults => grid_defaults
      procedure :: register_entries => grid_entries
      procedure :: validate => grid_validate
      procedure :: set_dimension => grid_set_dimension
   end type rism_grid_parameters_type

contains

   !> Construct a Cartesian or bounded molecular point-grid template
   !>
   !> @param[in] params Spatial grid settings
   !> @param[out] grid Geometry-free grid, updated by the model
   !> @param[out] error Native grid or atomic-recipe construction failure
   subroutine new_spatial_grid(params, grid, error)
      !> Spatial grid settings
      type(rism_grid_parameters_type), intent(in) :: params
      !> Geometry-free grid template
      class(moist_math_grid_3d_type), allocatable, intent(out) :: grid
      !> Construction failure, allocated on error
      type(error_type), allocatable, intent(out) :: error
      type(moist_math_grid_3d_cartesian_type), allocatable :: cartesian
      type(moist_math_grid_3d_molecular_type), allocatable :: molecular
      type(moist_math_grid_atomic_recipe_type) :: recipe
      class(moist_math_grid_radial_rule_type), allocatable :: rule
      type(moist_math_grid_radial_rule_midpoint_type) :: midpoint
      type(moist_math_grid_radial_rule_chebyshev2_type) :: chebyshev2
      type(moist_math_grid_radial_rule_gauss_legendre_type) :: gauss_legendre
      class(moist_math_grid_radial_mapping_type), allocatable :: mapping
      type(moist_math_grid_radial_mapping_handymod_type) :: handymod
      type(moist_math_grid_radial_mapping_linear_type) :: linear
      type(moist_math_grid_radial_mapping_becke_type) :: becke
      type(moist_math_grid_radial_mapping_knowles_type) :: knowles
      type(moist_math_grid_radial_mapping_stretched_type) :: stretched
      class(moist_math_grid_atomic_shell_type), allocatable :: shells
      type(moist_math_grid_atomic_shell_constant_type) :: const_shells
      type(moist_math_grid_atomic_shell_arc_type) :: arc_shells
      type(moist_math_grid_atomic_shell_sector_type) :: sector_shells
      real(wp), allocatable :: band_edges(:)
      integer, allocatable :: becke_k, min_pts, max_pts
      real(wp), allocatable :: ssf_a, power_width
      integer :: scheme

      select case (grid_kind_id(params%kind))
      case (grid_kind_cartesian)
         allocate (cartesian)
         call new_cartesian_point_grid(cartesian, error, nx=params%cartesian%nx, ny=params%cartesian%ny, &
            & nz=params%cartesian%nz, dr=params%cartesian%dr, margin=params%cartesian%margin)
         if (.not. allocated(error)) call move_alloc(cartesian, grid)
      case (grid_kind_molecular)
         call default_molecular_recipe(recipe, error)
         if (allocated(error)) return
         select case (radial_rule_id(params%molecular%radial%rule))
         case (radial_rule_midpoint)
            call new_midpoint_rule(midpoint)
            allocate (rule, source=midpoint)
         case (radial_rule_chebyshev2)
            call new_chebyshev2_rule(chebyshev2)
            allocate (rule, source=chebyshev2)
         case (radial_rule_gauss_legendre)
            call new_gauss_legendre_rule(gauss_legendre)
            allocate (rule, source=gauss_legendre)
         case default
            call fatal_error(error, "Unknown grid.molecular.radial.rule: "//trim(params%molecular%radial%rule))
         end select
         if (allocated(error)) return
         select case (radial_mapping_id(params%molecular%radial%mapping))
         case (radial_mapping_handymod)
            call new_handymod_mapping(handymod, 0.0_wp, params%molecular%radial%rmax, &
               & params%molecular%radial%handymod_exponent, error)
            if (.not. allocated(error)) allocate (mapping, source=handymod)
         case (radial_mapping_linear)
            call new_linear_mapping(linear, 0.0_wp, params%molecular%radial%rmax, error)
            if (.not. allocated(error)) allocate (mapping, source=linear)
         case (radial_mapping_becke)
            if (allocated(params%molecular%radial%becke_scale)) then
               call new_becke_mapping(becke, error, scale=params%molecular%radial%becke_scale)
            else
               call new_becke_mapping(becke, error, radius_factor=params%molecular%radial%becke_radius_factor)
            end if
            if (.not. allocated(error)) then
               allocate (mapping, source=becke)
               recipe%radial%rcut_upper = params%molecular%radial%rmax
            end if
         case (radial_mapping_knowles)
            call new_knowles_mapping(knowles, params%molecular%radial%knowles_k, error, &
               & scale=params%molecular%radial%knowles_scale)
            if (.not. allocated(error)) then
               allocate (mapping, source=knowles)
               recipe%radial%rcut_upper = params%molecular%radial%rmax
            end if
         case (radial_mapping_stretched)
            call new_stretched_mapping(stretched, 0.0_wp, params%molecular%radial%rmax, &
               & params%molecular%radial%stretched_ratio, params%molecular%radial%stretched_transition, &
               & params%molecular%radial%stretched_width, error)
            if (.not. allocated(error)) allocate (mapping, source=stretched)
         case default
            call fatal_error(error, "Unknown grid.molecular.radial.mapping: "//trim(params%molecular%radial%mapping))
         end select
         if (allocated(error)) return
         if (params%molecular%angular%min_points > 0) min_pts = params%molecular%angular%min_points
         if (params%molecular%angular%max_points > 0) max_pts = params%molecular%angular%max_points
         select case (angular_policy_id(params%molecular%angular%policy))
         case (angular_policy_constant)
            call new_constant_shell_policy(const_shells, params%molecular%angular%degree, error, &
               & min_points=min_pts, max_points=max_pts)
            if (.not. allocated(error)) allocate (shells, source=const_shells)
         case (angular_policy_arc)
            if (.not. allocated(params%molecular%angular%spacing)) then
               call fatal_error(error, "grid.molecular.angular policy 'arc' requires spacing")
            else
               if (allocated(params%molecular%angular%edges)) then
                  band_edges = params%molecular%angular%edges
               else
                  allocate (band_edges(0))
               end if
               call new_arc_shell_policy(arc_shells, band_edges, params%molecular%angular%spacing, error, &
                  & min_points=min_pts, max_points=max_pts)
               if (.not. allocated(error)) allocate (shells, source=arc_shells)
            end if
         case (angular_policy_sector)
            if (.not. allocated(params%molecular%angular%degrees)) then
               call fatal_error(error, "grid.molecular.angular policy 'sector' requires degrees")
            else
               if (allocated(params%molecular%angular%edges)) then
                  band_edges = params%molecular%angular%edges
               else
                  allocate (band_edges(0))
               end if
               call new_sector_shell_policy(sector_shells, band_edges, params%molecular%angular%degrees, error, &
                  & min_points=min_pts, max_points=max_pts)
               if (.not. allocated(error)) allocate (shells, source=sector_shells)
            end if
         case default
            call fatal_error(error, "Unknown grid.molecular.angular.policy: "//trim(params%molecular%angular%policy))
         end select
         if (allocated(error)) return
         recipe%radial%npts = params%molecular%radial%npts
         deallocate (recipe%radial%rule, recipe%radial%mapping, recipe%shells)
         allocate (recipe%radial%rule, source=rule)
         allocate (recipe%radial%mapping, source=mapping)
         allocate (recipe%shells, source=shells)
         scheme = partition_id(params%molecular%partition)
         select case (scheme)
         case (partition_becke)
            becke_k = params%molecular%becke_k
         case (partition_ssf)
            ssf_a = params%molecular%ssf_a
         case (partition_pvoronoi)
            power_width = params%molecular%power_width
         case default
            call fatal_error(error, "Unknown grid.molecular.partition: "//trim(params%molecular%partition))
            return
         end select
         allocate (molecular)
         call new_molecular_point_grid(molecular, error, recipe=recipe, dr=params%molecular%dr, &
            & kbuffer=params%molecular%kbuffer, nufft_tol=params%molecular%nufft_tolerance, partition=scheme, &
            & nufft_upsampfac=params%molecular%nufft_upsampfac, &
            & becke_k=becke_k, ssf_a=ssf_a, power_width=power_width, &
            & weight_threshold=params%molecular%weight_pruning_cutoff, pruning_threshold=params%molecular%partition_pruning_cutoff)
         if (.not. allocated(error)) call move_alloc(molecular, grid)
      case default
         call fatal_error(error, "Unknown spatial RISM grid: "//trim(params%kind))
      end select
   end subroutine new_spatial_grid

   !> Select the UV dimension before defaults are restored: 1 for rism1d, 3 for rism3d
   !>
   !> @param[in,out] self Grid settings
   !> @param[in] dimension UV dimension
   subroutine grid_set_dimension(self, dimension)
      !> Grid settings
      class(rism_grid_parameters_type), intent(inout) :: self
      !> UV dimension: 1 or 3
      integer, intent(in) :: dimension
      self%dimension = dimension
   end subroutine grid_set_dimension

   !> Restore UV grid defaults for the selected dimension
   !>
   !> @param[in,out] self Grid settings
   subroutine grid_defaults(self)
      !> Grid settings
      class(rism_grid_parameters_type), intent(inout) :: self
      self%kind = "cartesian"
      if (self%dimension == 1) self%kind = "radial"
      call self%radial%init_defaults()
      call self%cartesian%init_defaults()
      call self%molecular%init_defaults()
   end subroutine grid_defaults

   !> Register every grid group and print only the selected kind
   !>
   !> @param[in,out] self Grid settings
   subroutine grid_entries(self)
      !> Grid settings
      class(rism_grid_parameters_type), intent(inout), target :: self
      call self%register_string("kind", self%kind, level=2)
      call self%register_group("radial", self%radial, &
         & level=merge(2, print_hidden, grid_kind_id(self%kind) == grid_kind_radial))
      call self%register_group("cartesian", self%cartesian, &
         & level=merge(2, print_hidden, grid_kind_id(self%kind) == grid_kind_cartesian))
      call self%register_group("molecular", self%molecular, &
         & level=merge(2, print_hidden, grid_kind_id(self%kind) == grid_kind_molecular))
   end subroutine grid_entries

   !> Check grid names and dimensions without realizing geometry
   !>
   !> @param[in,out] self Grid settings
   !> @param[out] error Unsupported grid or invalid size
   subroutine grid_validate(self, error)
      !> Grid settings, kind normalized to lower case
      class(rism_grid_parameters_type), intent(inout) :: self
      !> Validation failure, allocated on error
      type(error_type), allocatable, intent(out) :: error
      self%kind = to_lower(trim(adjustl(self%kind)))
      if (self%dimension == 1 .and. grid_kind_id(self%kind) /= grid_kind_radial) then
         call fatal_error(error, "rism1d needs grid.kind = 'radial'")
         return
      end if
      select case (grid_kind_id(self%kind))
      case (grid_kind_radial)
         if (self%dimension /= 1) call fatal_error(error, "Radial UV grids need rism1d")
      case (grid_kind_cartesian, grid_kind_molecular)
         continue
      case default
         call fatal_error(error, "Unknown UV grid.kind: "//trim(self%kind))
      end select
      if (allocated(error)) return
      call self%radial%validate(error)
      if (.not. allocated(error)) call self%cartesian%validate(error)
      if (.not. allocated(error)) call self%molecular%validate(error)
   end subroutine grid_validate

   !> Restore radial grid defaults
   !>
   !> @param[in,out] self Radial settings
   subroutine radial_defaults(self)
      !> Radial settings
      class(rism_radial_grid_parameters_type), intent(inout) :: self
      type(rism_radial_grid_parameters_type) :: defaults
      self%npts = defaults%npts
      self%dr = defaults%dr
   end subroutine radial_defaults

   !> Register radial grid settings
   !>
   !> @param[in,out] self Radial settings
   subroutine radial_entries(self)
      !> Radial settings
      class(rism_radial_grid_parameters_type), intent(inout), target :: self
      call self%register_int_scalar("npts", self%npts, level=2)
      call self%register_real_scalar("dr", self%dr, level=2)
   end subroutine radial_entries

   !> Check radial grid dimensions
   !>
   !> @param[in,out] self Radial settings
   !> @param[out] error Invalid point count or spacing
   subroutine radial_validate(self, error)
      !> Radial settings
      class(rism_radial_grid_parameters_type), intent(inout) :: self
      !> Invalid point count or spacing
      type(error_type), allocatable, intent(out) :: error
      if (self%npts < 2 .or. .not. positive(self%dr)) then
         call fatal_error(error, "grid.radial needs at least two points and positive dr (bohr)")
      end if
   end subroutine radial_validate

   !> Restore Cartesian grid defaults
   !>
   !> @param[in,out] self Cartesian settings
   subroutine cartesian_defaults(self)
      !> Cartesian settings
      class(rism_cartesian_grid_parameters_type), intent(inout) :: self
      type(rism_cartesian_grid_parameters_type) :: defaults
      self%nx = defaults%nx
      self%ny = defaults%ny
      self%nz = defaults%nz
      self%dr = defaults%dr
      self%margin = defaults%margin
   end subroutine cartesian_defaults

   !> Register Cartesian grid settings
   !>
   !> @param[in,out] self Cartesian settings
   subroutine cartesian_entries(self)
      !> Cartesian settings
      class(rism_cartesian_grid_parameters_type), intent(inout), target :: self
      call self%register_int_scalar("nx", self%nx, level=2)
      call self%register_int_scalar("ny", self%ny, level=2)
      call self%register_int_scalar("nz", self%nz, level=2)
      call self%register_real_scalar("dr", self%dr, level=2)
      call self%register_real_scalar("margin", self%margin, level=2)
   end subroutine cartesian_entries

   !> Check Cartesian grid dimensions
   !>
   !> @param[in,out] self Cartesian settings
   !> @param[out] error Invalid point count, spacing or margin
   subroutine cartesian_validate(self, error)
      !> Cartesian settings
      class(rism_cartesian_grid_parameters_type), intent(inout) :: self
      !> Invalid point count, spacing or margin
      type(error_type), allocatable, intent(out) :: error
      if (min(self%nx, self%ny, self%nz) < 2 .or. .not. positive(self%dr) .or. .not. nonnegative(self%margin)) then
         call fatal_error(error, "grid.cartesian needs at least two points per axis, positive dr and nonnegative margin (bohr)")
      end if
   end subroutine cartesian_validate

   !> Restore molecular grid defaults
   !>
   !> @param[in,out] self Molecular settings
   subroutine molecular_defaults(self)
      !> Molecular settings
      class(rism_molecular_grid_parameters_type), intent(inout) :: self
      type(rism_molecular_grid_parameters_type) :: defaults
      call self%radial%init_defaults()
      call self%angular%init_defaults()
      self%partition = defaults%partition
      self%becke_k = defaults%becke_k
      self%ssf_a = defaults%ssf_a
      self%power_width = defaults%power_width
      self%weight_pruning_cutoff = defaults%weight_pruning_cutoff
      self%partition_pruning_cutoff = defaults%partition_pruning_cutoff
      self%dr = defaults%dr
      self%kbuffer = defaults%kbuffer
      self%nufft_tolerance = defaults%nufft_tolerance
      self%nufft_upsampfac = defaults%nufft_upsampfac
   end subroutine molecular_defaults

   !> Register molecular grid settings and print the selected partition controls
   !>
   !> @param[in,out] self Molecular settings
   subroutine molecular_entries(self)
      !> Molecular settings
      class(rism_molecular_grid_parameters_type), intent(inout), target :: self
      call self%register_group("radial", self%radial)
      call self%register_group("angular", self%angular)
      call self%register_string("partition", self%partition, level=2)
      call self%register_int_scalar("becke_k", self%becke_k, &
         & level=merge(3, print_hidden, partition_id(self%partition) == partition_becke))
      call self%register_real_scalar("ssf_a", self%ssf_a, &
         & level=merge(3, print_hidden, partition_id(self%partition) == partition_ssf))
      call self%register_real_scalar("power_width", self%power_width, &
         & level=merge(3, print_hidden, partition_id(self%partition) == partition_pvoronoi))
      call self%register_real_scalar("weight_pruning_cutoff", self%weight_pruning_cutoff)
      call self%register_real_scalar("partition_pruning_cutoff", self%partition_pruning_cutoff)
      call self%register_real_scalar("dr", self%dr, level=2)
      call self%register_real_scalar("kbuffer", self%kbuffer)
      call self%register_real_scalar("nufft_tolerance", self%nufft_tolerance)
      call self%register_real_scalar("nufft_upsampfac", self%nufft_upsampfac)
   end subroutine molecular_entries

   !> Check molecular resolution, partition and pruning settings
   !>
   !> @param[in,out] self Molecular settings, partition name normalized to lower case
   !> @param[out] error Unknown partition or invalid numerical setting
   subroutine molecular_validate(self, error)
      !> Molecular settings
      class(rism_molecular_grid_parameters_type), intent(inout) :: self
      !> Unknown partition or invalid numerical setting
      type(error_type), allocatable, intent(out) :: error
      self%partition = to_lower(trim(adjustl(self%partition)))
      if (partition_id(self%partition) == 0) then
         call fatal_error(error, "Unknown grid.molecular.partition: "//trim(self%partition)//" (choose becke, ssf or pvoronoi)")
      else if (.not. positive(self%dr) .or. &
         & .not. nonnegative(self%kbuffer) .or. .not. positive(self%nufft_tolerance)) then
         call fatal_error(error, "Invalid grid.molecular reciprocal-grid settings")
      else if (.not. ieee_is_finite(self%nufft_upsampfac) .or. self%nufft_upsampfac < 0.0_wp .or. &
         & (self%nufft_upsampfac > 0.0_wp .and. self%nufft_upsampfac <= 1.0_wp)) then
         call fatal_error(error, "grid.molecular.nufft_upsampfac must be 0 (automatic) or greater than 1")
      else if (self%becke_k < 1 .or. .not. positive(self%ssf_a) .or. self%ssf_a > 1.0_wp .or. &
         & .not. positive(self%power_width)) then
         call fatal_error(error, "grid.molecular needs becke_k >= 1, ssf_a in (0, 1] and positive power_width (bohr**2)")
      else if (.not. nonnegative(self%weight_pruning_cutoff) .or. .not. nonnegative(self%partition_pruning_cutoff) &
         & .or. self%partition_pruning_cutoff >= 1.0_wp) then
         call fatal_error(error, "grid.molecular needs weight_pruning_cutoff >= 0 (bohr**3) "// &
            & "and partition_pruning_cutoff in [0, 1)")
      end if
      if (allocated(error)) return
      call self%radial%validate(error)
      if (.not. allocated(error)) call self%angular%validate(error)
   end subroutine molecular_validate

   !> Restore molecular radial defaults
   !>
   !> @param[in,out] self Molecular radial settings
   subroutine molecular_radial_defaults(self)
      !> Molecular radial settings
      class(rism_molecular_radial_parameters_type), intent(inout) :: self
      type(rism_molecular_radial_parameters_type) :: defaults
      self%npts = defaults%npts
      self%rule = defaults%rule
      self%mapping = defaults%mapping
      self%rmax = defaults%rmax
      self%handymod_exponent = defaults%handymod_exponent
      if (allocated(self%becke_scale)) deallocate (self%becke_scale)
      self%becke_radius_factor = defaults%becke_radius_factor
      self%knowles_k = defaults%knowles_k
      self%knowles_scale = defaults%knowles_scale
      self%stretched_ratio = defaults%stretched_ratio
      self%stretched_transition = defaults%stretched_transition
      self%stretched_width = defaults%stretched_width
   end subroutine molecular_radial_defaults

   !> Register molecular radial settings
   !>
   !> @param[in,out] self Molecular radial settings
   subroutine molecular_radial_entries(self)
      !> Molecular radial settings
      class(rism_molecular_radial_parameters_type), intent(inout), target :: self
      integer :: map_id
      call self%register_int_scalar("npts", self%npts, level=2)
      call self%register_string("rule", self%rule, level=3)
      ! Older files selected HandyMod through its exponent. An explicit mapping takes precedence.
      if (reading_input(self, "handymod_exponent")) self%mapping = "handymod"
      call self%register_string("mapping", self%mapping, level=2)
      map_id = radial_mapping_id(self%mapping)
      call self%register_real_scalar("rmax", self%rmax, level=2)
      call self%register_real_scalar("handymod_exponent", self%handymod_exponent, &
         & level=merge(3, print_hidden, map_id == radial_mapping_handymod))
      call self%register_alloc_real_scalar("becke_scale", self%becke_scale, &
         & level=merge(3, print_hidden, map_id == radial_mapping_becke))
      call self%register_real_scalar("becke_radius_factor", self%becke_radius_factor, &
         & level=merge(3, print_hidden, map_id == radial_mapping_becke .and. .not. allocated(self%becke_scale)))
      call self%register_real_scalar("knowles_k", self%knowles_k, &
         & level=merge(3, print_hidden, map_id == radial_mapping_knowles))
      call self%register_real_scalar("knowles_scale", self%knowles_scale, &
         & level=merge(3, print_hidden, map_id == radial_mapping_knowles))
      call self%register_real_scalar("stretched_ratio", self%stretched_ratio, &
         & level=merge(3, print_hidden, map_id == radial_mapping_stretched))
      call self%register_real_scalar("stretched_transition", self%stretched_transition, &
         & level=merge(3, print_hidden, map_id == radial_mapping_stretched))
      call self%register_real_scalar("stretched_width", self%stretched_width, &
         & level=merge(3, print_hidden, map_id == radial_mapping_stretched))
   end subroutine molecular_radial_entries

   !> Check molecular radial count, rule and mapping settings
   !>
   !> @param[in,out] self Molecular radial settings, names normalized to lower case
   !> @param[out] error Unknown rule/mapping, invalid count, radius or parameter
   subroutine molecular_radial_validate(self, error)
      !> Molecular radial settings
      class(rism_molecular_radial_parameters_type), intent(inout) :: self
      !> Unknown rule/mapping, invalid count, radius or parameter
      type(error_type), allocatable, intent(out) :: error
      integer :: map_id
      self%rule = to_lower(trim(adjustl(self%rule)))
      self%mapping = to_lower(trim(adjustl(self%mapping)))
      map_id = radial_mapping_id(self%mapping)
      if (radial_rule_id(self%rule) == radial_rule_unknown) then
         call fatal_error(error, "Unknown grid.molecular.radial.rule: "//trim(self%rule)// &
            & " (choose midpoint, chebyshev2 or gauss_legendre)")
      else if (map_id == radial_mapping_unknown) then
         call fatal_error(error, "Unknown grid.molecular.radial.mapping: "//trim(self%mapping)// &
            & " (choose handymod, linear, becke, knowles or stretched)")
      else if (self%npts < 1 .or. .not. positive(self%rmax)) then
         call fatal_error(error, "grid.molecular.radial needs npts >= 1 and positive rmax (bohr)")
      else if (map_id == radial_mapping_handymod .and. .not. positive(self%handymod_exponent)) then
         call fatal_error(error, "grid.molecular.radial needs a positive handymod_exponent")
      else if (map_id == radial_mapping_becke .and. .not. allocated(self%becke_scale) .and. &
         & .not. positive(self%becke_radius_factor)) then
         call fatal_error(error, "grid.molecular.radial needs a positive becke_radius_factor")
      else if (map_id == radial_mapping_knowles .and. &
         & (.not. positive(self%knowles_k) .or. .not. positive(self%knowles_scale))) then
         call fatal_error(error, "grid.molecular.radial needs positive knowles_k and knowles_scale (bohr)")
      else if (map_id == radial_mapping_stretched .and. &
         & (.not. positive(self%stretched_ratio) .or. .not. positive(self%stretched_width) .or. &
         & .not. ieee_is_finite(self%stretched_transition) .or. &
         & self%stretched_transition <= 0.0_wp .or. self%stretched_transition >= 1.0_wp)) then
         call fatal_error(error, "grid.molecular.radial stretched mapping needs positive ratio and width "// &
            & "and transition in (0, 1)")
      else if (map_id == radial_mapping_becke .and. allocated(self%becke_scale)) then
         if (.not. positive(self%becke_scale)) then
            call fatal_error(error, "grid.molecular.radial needs a positive becke_scale (bohr)")
         end if
      end if
   end subroutine molecular_radial_validate

   !> Restore molecular angular defaults
   !>
   !> @param[in,out] self Molecular angular settings
   subroutine molecular_angular_defaults(self)
      !> Molecular angular settings
      class(rism_molecular_angular_parameters_type), intent(inout) :: self
      type(rism_molecular_angular_parameters_type) :: defaults
      self%policy = defaults%policy
      self%degree = defaults%degree
      self%edges = default_arc_edges
      self%spacing = default_arc_spacing
      if (allocated(self%degrees)) deallocate (self%degrees)
      self%min_points = defaults%min_points
      self%max_points = defaults%max_points
   end subroutine molecular_angular_defaults

   !> Switch shell policies before setting explicit bands and bounds.
   !> Selecting the active policy preserves its settings.
   !>
   !> @param[inout] self   Molecular angular settings
   !> @param[in]    policy New shell policy
   !> @param[out]   error  Unknown policy
   subroutine molecular_angular_set_policy(self, policy, error)
      !> Molecular angular settings
      class(rism_molecular_angular_parameters_type), intent(inout) :: self
      !> Shell policy name
      character(len=*), intent(in) :: policy
      !> Invalid policy name
      type(error_type), allocatable, intent(out) :: error
      integer :: pol_id

      pol_id = angular_policy_id(policy)
      if (pol_id == angular_policy_unknown) then
         call fatal_error(error, "Unknown grid.molecular.angular.policy: "//trim(policy)// &
            & " (choose constant, arc or sector)")
         return
      end if
      if (pol_id == angular_policy_id(self%policy)) return
      call self%init_defaults()
      self%policy = to_lower(trim(adjustl(policy)))
      if (pol_id /= angular_policy_arc) deallocate (self%edges)
   end subroutine molecular_angular_set_policy

   !> Register molecular angular settings
   !>
   !> @param[in,out] self Molecular angular settings
   subroutine molecular_angular_entries(self)
      !> Molecular angular settings
      class(rism_molecular_angular_parameters_type), intent(inout), target :: self
      integer :: pol_id
      logical :: explicit_edges

      explicit_edges = reading_input(self, "edges")
      ! A single degree selected a fixed Lebedev rule before shell policies were exposed.
      if (reading_input(self, "degree")) self%policy = "constant"
      call self%register_string("policy", self%policy, level=2)
      pol_id = angular_policy_id(self%policy)
      ! Only arc grids inherit the tuned bounds. Read any explicit bounds below.
      if (reading_input(self) .and. pol_id /= angular_policy_arc) then
         self%min_points = 0
         self%max_points = 0
         if (allocated(self%edges)) deallocate (self%edges)
      end if
      call self%register_int_scalar("degree", self%degree, &
         & level=merge(2, print_hidden, pol_id == angular_policy_constant))
      call self%register_alloc_real_vector("edges", self%edges, &
         & level=merge(3, print_hidden, pol_id == angular_policy_arc .or. pol_id == angular_policy_sector))
      call self%register_alloc_real_vector("spacing", self%spacing, &
         & level=merge(2, print_hidden, pol_id == angular_policy_arc))
      ! A lone arc spacing denotes one band. Explicit edges must always agree.
      if (reading_input(self) .and. pol_id == angular_policy_arc .and. .not. explicit_edges) then
         if (allocated(self%spacing)) then
            if (size(self%spacing) == 1 .and. allocated(self%edges)) deallocate (self%edges)
         end if
      end if
      call self%register_alloc_int_vector("degrees", self%degrees, &
         & level=merge(2, print_hidden, pol_id == angular_policy_sector))
      call self%register_int_scalar("min_points", self%min_points)
      call self%register_int_scalar("max_points", self%max_points)
   end subroutine molecular_angular_entries

   !> Check molecular angular shell policy and bounds
   !>
   !> @param[in,out] self Molecular angular settings
   !> @param[out] error Unknown policy or invalid bounds/bands
   subroutine molecular_angular_validate(self, error)
      !> Molecular angular settings
      class(rism_molecular_angular_parameters_type), intent(inout) :: self
      !> Unknown policy or invalid bounds/bands
      type(error_type), allocatable, intent(out) :: error
      integer :: pol_id, nedge, i

      self%policy = to_lower(trim(adjustl(self%policy)))
      pol_id = angular_policy_id(self%policy)
      if (pol_id == angular_policy_unknown) then
         call fatal_error(error, "Unknown grid.molecular.angular.policy: "//trim(self%policy)// &
            & " (choose constant, arc or sector)")
         return
      end if
      if (self%degree < 0) then
         call fatal_error(error, "grid.molecular.angular.degree must be nonnegative")
         return
      end if
      if (self%min_points < 0 .or. self%max_points < 0) then
         call fatal_error(error, "grid.molecular.angular min_points and max_points must be nonnegative")
         return
      end if
      if (self%min_points > 0 .and. self%max_points > 0 .and. self%min_points > self%max_points) then
         call fatal_error(error, "grid.molecular.angular min_points must not exceed max_points")
         return
      end if

      nedge = 0
      if (allocated(self%edges)) then
         nedge = size(self%edges)
         do i = 1, nedge
            if (.not. positive(self%edges(i))) then
               call fatal_error(error, "grid.molecular.angular edges must be positive (bohr)")
               return
            end if
            if (i > 1) then
               if (self%edges(i) <= self%edges(i - 1)) then
                  call fatal_error(error, "grid.molecular.angular edges must be strictly ascending")
                  return
               end if
            end if
         end do
      end if

      select case (pol_id)
      case (angular_policy_constant)
         if (self%degree < 0) call fatal_error(error, "grid.molecular.angular.degree must be nonnegative")
      case (angular_policy_arc)
         if (.not. allocated(self%spacing)) then
            call fatal_error(error, "grid.molecular.angular policy 'arc' requires spacing (bohr)")
         else if (size(self%spacing) /= nedge + 1) then
            call fatal_error(error, "grid.molecular.angular spacing length must equal size(edges) + 1")
         else if (.not. all(ieee_is_finite(self%spacing)) .or. any(self%spacing <= 0.0_wp)) then
            call fatal_error(error, "grid.molecular.angular spacing entries must be positive (bohr)")
         end if
      case (angular_policy_sector)
         if (.not. allocated(self%degrees)) then
            call fatal_error(error, "grid.molecular.angular policy 'sector' requires degrees")
         else if (size(self%degrees) /= nedge + 1) then
            call fatal_error(error, "grid.molecular.angular degrees length must equal size(edges) + 1")
         else if (any(self%degrees < 0)) then
            call fatal_error(error, "grid.molecular.angular degrees entries must be nonnegative")
         end if
      case default
         call fatal_error(error, "Unknown grid.molecular.angular.policy: "//trim(self%policy))
      end select
   end subroutine molecular_angular_validate

   !> Partition constant of a case-insensitive name; zero for anything else
   !>
   !> @param[in] name Partition name
   pure function partition_id(name) result(id)
      !> Partition name
      character(len=*), intent(in) :: name
      !> Partition constant or zero
      integer :: id
      select case (to_lower(trim(adjustl(name))))
      case ("becke")
         id = partition_becke
      case ("ssf")
         id = partition_ssf
      case ("pvoronoi")
         id = partition_pvoronoi
      case default
         id = 0
      end select
   end function partition_id

   !> Radial quadrature rule of a case-insensitive name; radial_rule_unknown otherwise
   !>
   !> @param[in] name Rule name
   pure function radial_rule_id(name) result(id)
      !> Rule name
      character(len=*), intent(in) :: name
      !> Rule constant or radial_rule_unknown
      integer :: id
      select case (to_lower(trim(adjustl(name))))
      case ("midpoint")
         id = radial_rule_midpoint
      case ("chebyshev2")
         id = radial_rule_chebyshev2
      case ("gauss_legendre")
         id = radial_rule_gauss_legendre
      case default
         id = radial_rule_unknown
      end select
   end function radial_rule_id

   !> Radial mapping of a case-insensitive name; radial_mapping_unknown for anything else
   !>
   !> @param[in] name Mapping name
   pure function radial_mapping_id(name) result(id)
      !> Mapping name
      character(len=*), intent(in) :: name
      !> Mapping constant or radial_mapping_unknown
      integer :: id
      select case (to_lower(trim(adjustl(name))))
      case ("handymod")
         id = radial_mapping_handymod
      case ("linear")
         id = radial_mapping_linear
      case ("becke")
         id = radial_mapping_becke
      case ("knowles")
         id = radial_mapping_knowles
      case ("stretched")
         id = radial_mapping_stretched
      case default
         id = radial_mapping_unknown
      end select
   end function radial_mapping_id

   !> Angular shell policy of a case-insensitive name; angular_policy_unknown otherwise
   !>
   !> @param[in] name Policy name
   pure function angular_policy_id(name) result(id)
      !> Policy name
      character(len=*), intent(in) :: name
      !> Policy constant or angular_policy_unknown
      integer :: id
      select case (to_lower(trim(adjustl(name))))
      case ("constant")
         id = angular_policy_constant
      case ("arc")
         id = angular_policy_arc
      case ("sector")
         id = angular_policy_sector
      case default
         id = angular_policy_unknown
      end select
   end function angular_policy_id

   !> Grid kind of a case-insensitive name; grid_kind_unknown for anything else
   !>
   !> @param[in] name Grid kind name
   pure function grid_kind_id(name) result(id)
      !> Grid kind name
      character(len=*), intent(in) :: name
      !> Grid kind constant or grid_kind_unknown
      integer :: id
      select case (to_lower(trim(adjustl(name))))
      case ("radial")
         id = grid_kind_radial
      case ("cartesian")
         id = grid_kind_cartesian
      case ("molecular")
         id = grid_kind_molecular
      case default
         id = grid_kind_unknown
      end select
   end function grid_kind_id

   !> Finite positive scalar
   !>
   !> @param[in] value Scalar to check
   pure function positive(value) result(r)
      !> Scalar to check
      real(wp), intent(in) :: value
      !> Whether the value is finite and positive
      logical :: r
      r = ieee_is_finite(value) .and. value > 0.0_wp
   end function positive

   !> Finite nonnegative scalar
   !>
   !> @param[in] value Scalar to check
   pure function nonnegative(value) result(r)
      !> Scalar to check
      real(wp), intent(in) :: value
      !> Whether the value is finite and nonnegative
      logical :: r
      r = ieee_is_finite(value) .and. value >= 0.0_wp
   end function nonnegative
end module moist_math_grid_3d_factory
