module bio_params
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_types,  only: rk
  use read_config_yaml, only: ConfigParams
  use str_utils,        only: to_lower

  implicit none
  private

    public :: BioParams, read_bio_parameters
    public :: SedParams, read_sed_parameters
    public :: mol_diff

    type, public :: BioParams
        character(:), allocatable :: config_file          ! FABM configuration file
        character(:), allocatable :: input_cfg_file       ! Configuration file to fulfill FABM dependencies or load flux sources       
        character(:), allocatable :: event_cfg_file       ! Configuration file to apply events (e.g. tracer pulse or trawling) 
        character(:), allocatable :: input_profiles_file  ! Initial profiles for selected interior variables

        logical  :: sediments_enabled = .false.
        logical  :: repair = .false.
        logical  :: output_conserved  = .false.            ! Retrieve conserved quantities from FABM and output the column-integrated totals
        integer  :: max_substeps
        real(rk) :: min_dt
        real(rk) :: cnpar 
    end type BioParams

    type, public :: SedParams
        ! IMPORTANT (units):
        !   This data structure is used in two unit conventions, depending on where it is stored:
        !     - SedimentEnv%params_user : "literature/user units"
        !         * depths:       cm
        !         * burial rate:  cm yr-1
        !         * bioturbation: cm2 yr-1
        !         * irrigation:   yr-1
        !         * faunal recovery: yr-1
        !
        !     - SedimentEnv%params_SI   : "internal SI units"
        !         * depths:       m
        !         * burial rate:  m s-1
        !         * bioturbation: m2 s-1
        !         * irrigation:   s-1
        !         * faunal recovery: s-1
        !
        !   Conversion is performed once during init_sediment() via convert_units_to_SI().
        !   Internal sediment computations must use params_SI only.
        !-----------------------------------------------------------------------------------
        !--- Burial rate
        real(rk) :: sed_rate                ! Solid burial velocity at infinite depth (user: cm/yr; SI: m/s)
        !--- Porosity
        real(rk) :: poro_sfc                ! Porosity at SWI [-]
        real(rk) :: poro_deep               ! Asymptotic porosity at depth [-]
        real(rk) :: poro_decay              ! Decay depth for porosity exponential decay (user: cm; SI: m)     
        ! Hydrodynamic mixing of dissolved tracers in porewater
        logical  :: dispersion_enabled = .false.
        real(rk) :: permeability = 0.0_rk   ! Intrinsic permeability [m2]
        real(rk) :: dispersion_ez = 0.5_rk  ! E-folding depth [user: cm, SI: m]
        logical  :: output_dispersion = .false.
        logical  :: output_rek = .false.

        !--- Natural resuspension (all coefficients already in SI units)
        logical  :: resuspension_enabled = .false.  ! Bottom-stress-driven particulate erosion
        real(rk) :: tau_crit = 0.3_rk              ! Critical erosion stress [Pa]
        real(rk) :: erosion_coefficient = 1.0e-5_rk ! Partheniades coefficient [kg m-2 s-1]
        real(rk) :: sediment_density = 2650._rk   ! Density of sediment solid grains [kg m-3]
        !--- Bioturbation
        character(:), allocatable :: biot_mode ! off | static | dynamic
        real(rk) :: biot_db_sfc             ! Bioturbation diffusivity at the sediment surface (user: cm2/yr; SI: m2/s)
        real(rk) :: biot_mld                ! Thickness of Sediment mixed layer depth below which bioturbation decreases exponentially (user: cm; SI: m)
        real(rk) :: biot_ez                 ! Coefficient (decay depth) for exponential bioturbation decrease (user: cm; SI: m)
        !--- Bioirrigation
        character(:), allocatable :: irr_mode ! off | static | dynamic
        real(rk) :: irr_sfc                ! Exchange rate at the sediment-water interface (user: 1/yr; SI: 1/s) (alpha0 in Aller's model)
        real(rk) :: irr_ez                 ! Decay depth for exponential attenuation of irrigation (user: cm; SI: m)
        !--- Faunal activity
        real(rk) :: faunal_recovery_rate    ! Logistic recovery rate of faunal activity following disturbance (user: yr-1; SI: s-1)
        real(rk) :: faunal_activity_min    ! Minimum residual faunal activity fraction [-]; same in user and SI parameters
        ! --- Bottom boundary
        logical :: bottom_outflow                   ! If true, allow porewater/solids to leave through deepest sediment boundary
        ! --- Output
        logical :: output_swi_fluxes = .false.         ! Include total sediment-water fluxes of solutes in the output
        logical :: output_swi_diff_fluxes = .false.    ! Include diffusive component of sediment-water solute fluxes in the output
        logical :: output_swi_bio_fluxes = .false.     ! Include bioirrigation component of sediment-water solute fluxes in the output
        logical :: output_deposition_fluxes = .false.  ! Include deposition fluxes of solids in the output
        logical :: output_resuspension_fluxes = .false. ! Include gross resuspension fluxes of solids in output
        ! --- Numerics
        real(rk) :: cnpar_sed              ! Crank-Nicolson parameter to solve diffusive mixing [default=0.9, min=0, max=1]
        
    end type SedParams

    real(rk), parameter :: mol_diff   = 1.0e-6_rk             ! Molecular diffusivity in the water column [m2 s-1]

    ! ----------------- Default values for parameters ----------------------------------------------------------
    integer,  parameter :: def_max_substeps = 10000   
    real(rk), parameter :: def_min_dt       = 0.1_rk             ! Minimum time-step in the inner loop
    real(rk), parameter :: def_cnpar        = 0.5_rk             ! Degree of Implicitness when solving diffusive mixing [0-1]
    logical,  parameter :: def_repair      = .false.             ! Indicates FABM whether to repair the state of the variables
    logical,  parameter :: def_conserv     = .false.             ! Retrieve conserved quantities from FABM and output the column-integrated totals
    logical,  parameter :: def_sed_enabled = .false.             ! Sediments enabled
    !-------------------------------------------------------------------------------------------------------------------

    ! ----------------- Default values for sediment parameters ----------------------------------------------------------
    ! --- Values are later converted to SI units (meters and seconds) where needed
    real(rk), parameter :: def_sed_rate   = 0.1_rk        ! Deep solid burial velocity [cm yr-1]
    real(rk), parameter :: def_poro_sfc   = 0.95_rk       ! Porosity at the sediment–water interface. (Soetaert et al., 1996)
    real(rk), parameter :: def_poro_deep  = 0.80_rk       ! Asymptotic porosity at depth [-] (Soetaert et al., 1996)
    real(rk), parameter :: def_poro_decay = 4.0_rk        ! E-folding depth scale for exponential porosity decrease [cm] (Soetaert et al., 1996)
    logical,  parameter :: def_resuspension_enabled = .false.
    real(rk), parameter :: def_tau_crit = 0.3_rk                 ! Critical bed stress for erosion [Pa]
    real(rk), parameter :: def_erosion_coefficient = 1.0e-5_rk   ! Partheniades erosion coefficient [kg m-2 s-1]
    real(rk), parameter :: def_sediment_density = 2650.0_rk     ! Sediment solid grain density [kg m-3]
    real(rk), parameter :: def_db_sfc     = 5.0_rk        ! Bioturbation at the sediment surface [cm2 yr-1]
    real(rk), parameter :: def_biot_mld   = 5.0_rk        ! Sediment mixed layer depth below which bioturbation decreases exponentially [cm]
    real(rk), parameter :: def_biot_ez    = 1.0_rk        ! Coefficient (decay depth) for exponential bioturbation decrease [cm]
    real(rk), parameter :: def_irr_sfc    = 200_rk        ! Irrigation rate at the sediment-water interface [yr-1]
    real(rk), parameter :: def_irr_ez     = 2.0_rk        ! Decay depth for exponential attenuation of irrigation [cm]    
    real(rk), parameter :: def_faunal_recovery_rate = 1.0_rk  ! Logistic faunal recovery rate [yr-1]
    real(rk), parameter :: def_faunal_activity_min = 0.1_rk   ! Minimum residual faunal activity fraction [-]
    real(rk), parameter :: def_cnpar_sed  = 0.9_rk        ! Crank-Nicolson parameter to solve diffusive mixing [-]
    logical,  parameter :: def_bottom_outflow = .true.    ! Allow bottom outflow/burial/export by default
    character(len=*), parameter :: def_biot_mode = 'static'
    character(len=*), parameter :: def_irr_mode  = 'static'
    !-------------------------------------------------------------------------------------------------------------


contains
    ! Read YAML values (with validation) into a BioParams object.
    ! Any missing entries fall back to the module defaults.
    subroutine read_bio_parameters(cfg_params, bio)
        type(ConfigParams),  intent(in)   :: cfg_params
        type(BioParams), intent(out)      :: bio
        bio = default_bio_params()
        bio%config_file = cfg_params%get_optional_str('biogeochemistry.config_file', default='fabm.yaml', trim_value=.true.)
        bio%input_cfg_file = remove_null_name(cfg_params%get_optional_str('biogeochemistry.input_config', default='off', trim_value=.true.))
        bio%event_cfg_file = remove_null_name(cfg_params%get_optional_str('biogeochemistry.events_config', default='off', trim_value=.true.))
        ! ---------------- Initial profiles ----------------
        bio%input_profiles_file = remove_null_name(cfg_params%get_optional_str('biogeochemistry.input_profiles', default='off', trim_value=.true.))
        ! ---------------- Flags ----------------
        bio%sediments_enabled = cfg_params%get_param_logical('biogeochemistry.sediments.enabled', default=def_sed_enabled)
        bio%repair  = cfg_params%get_param_logical('biogeochemistry.repair_state', default=def_repair)
        bio%output_conserved  = cfg_params%get_param_logical('biogeochemistry.output_conserved_qt', default=def_conserv)
        ! ---------------- Mixing ----------------
        bio%cnpar = cfg_params%get_param_num('biogeochemistry.vertical_mixing.cnpar', default=def_cnpar, finite=.true., min=0._rk, max=1._rk)
        ! ---------------- Numerics ----------------
        bio%max_substeps = cfg_params%get_param_int('biogeochemistry.numerics.max_substeps', default=def_max_substeps, min=1)
        bio%min_dt   = cfg_params%get_param_num('biogeochemistry.numerics.min_timestep', default=def_min_dt, finite=.true., positive=.true.)
    end subroutine read_bio_parameters


    ! Reading parameters relevant for sediments in units commonly reported in the literature
    subroutine read_sed_parameters(cfg_params, SedP)
        type(ConfigParams), intent(in)  :: cfg_params
        type(SedParams),    intent(out) :: SedP

        character(len=7), parameter :: mode_choices(3) = [ character(len=7) :: 'off', 'static', 'dynamic' ]

        character(*), parameter :: disp = 'biogeochemistry.sediments.dispersion.'

        SedP = default_sed_params()

        ! --------- Sedimentation rate -----------
        SedP%sed_rate      = cfg_params%get_param_num('biogeochemistry.sediments.sedimentation_rate', default=def_sed_rate, finite=.true., min=0.0_rk)
        ! ---------------- Porosity profile ----------------
        SedP%poro_sfc   = cfg_params%get_param_num('biogeochemistry.sediments.porosity_surface', default=def_poro_sfc, finite=.true., min=0.0_rk, max=1._rk)
        SedP%poro_deep  = cfg_params%get_param_num('biogeochemistry.sediments.porosity_depth', default=def_poro_deep, finite=.true., min=0.0_rk, max=SedP%poro_sfc)
        SedP%poro_decay = cfg_params%get_param_num('biogeochemistry.sediments.porosity_decay_depth', default=def_poro_decay, finite=.true., positive=.true.)
        ! A missing block preserves molecular diffusion alone. Ignore inactive settings.
        SedP%dispersion_enabled = cfg_params%get_param_logical(disp//'enabled', default=.false.)
        if (SedP%dispersion_enabled) then
            SedP%permeability = cfg_params%get_param_num(disp//'permeability', required=.true., &
                                                            finite=.true., positive=.true.)
            SedP%dispersion_ez = cfg_params%get_param_num(disp//'decay_depth', default=SedP%dispersion_ez, &
                                                          finite=.true., positive=.true.)
            if (.not. ieee_is_finite(SedP%permeability) .or. .not. ieee_is_finite(SedP%dispersion_ez)) &
                error stop 'Porewater dispersion requires finite permeability and decay depth.'
            SedP%output_dispersion = cfg_params%get_param_logical(disp//'output.porewater_dispersion', default=.false.)
            SedP%output_rek = cfg_params%get_param_logical(disp//'output.permeability_reynolds', default=.false.)
        end if

        ! -------- Natural sediment resuspension (SI units) ------------
        SedP%resuspension_enabled = cfg_params%get_param_logical( &
            'biogeochemistry.sediments.resuspension.enabled', default=def_resuspension_enabled)
        SedP%tau_crit = cfg_params%get_param_num( &
            'biogeochemistry.sediments.resuspension.critical_stress', &
            default=def_tau_crit, finite=.true., positive=.true.)
        SedP%erosion_coefficient = cfg_params%get_param_num( &
            'biogeochemistry.sediments.resuspension.erosion_coefficient', &
            default=def_erosion_coefficient, finite=.true., min=0.0_rk)
        SedP%sediment_density = cfg_params%get_param_num( &
            'biogeochemistry.sediments.resuspension.sediment_density', &
            default=def_sediment_density, finite=.true., positive=.true.)
        ! -------- Bioturbation profile ------------
        SedP%biot_mode   = cfg_params%get_param_str('biogeochemistry.sediments.bioturbation_mode', default=def_biot_mode, choices=mode_choices, trim_value=.true., match_case=.false.)
        SedP%biot_db_sfc = cfg_params%get_param_num('biogeochemistry.sediments.db_surface', default=def_db_sfc, finite=.true., min=0.0_rk)
        SedP%biot_mld    = cfg_params%get_param_num('biogeochemistry.sediments.bioturbation_depth', default=def_biot_mld, finite=.true., min=0.0_rk)
        SedP%biot_ez     = cfg_params%get_param_num('biogeochemistry.sediments.bioturbation_decay_depth', default=def_biot_ez, finite=.true., positive=.true.)
        !--------- Bioirrigation profile -------
        SedP%irr_mode  = cfg_params%get_param_str('biogeochemistry.sediments.bioirrigation_mode', default=def_irr_mode, choices=mode_choices, trim_value=.true., match_case=.false.)
        SedP%irr_sfc = cfg_params%get_param_num('biogeochemistry.sediments.irrigation_surface', default=def_irr_sfc, finite=.true., min=0.0_rk)
        SedP%irr_ez  = cfg_params%get_param_num('biogeochemistry.sediments.irrigation_decay_depth', default=def_irr_ez, finite=.true., positive=.true.)
        !--------- Faunal activity -------
        SedP%faunal_recovery_rate = cfg_params%get_param_num('biogeochemistry.sediments.faunal_recovery_rate', default=def_faunal_recovery_rate, finite=.true., min=0.0_rk)
        SedP%faunal_activity_min = cfg_params%get_param_num('biogeochemistry.sediments.faunal_activity_min', &
                                                           default=def_faunal_activity_min, finite=.true., min=0.0_rk, max=1.0_rk)

        ! --------- Bottom boundary -----------
        SedP%bottom_outflow = cfg_params%get_param_logical('biogeochemistry.sediments.bottom_outflow', default=def_bottom_outflow)
        !-------- Output sediment-water fluxes of solutes ----
        SedP%output_swi_fluxes      = cfg_params%get_param_logical('biogeochemistry.sediments.output_swi_fluxes', default=.false.)
        SedP%output_swi_diff_fluxes = cfg_params%get_param_logical('biogeochemistry.sediments.output_swi_diff_fluxes', default=.false.)
        SedP%output_swi_bio_fluxes  = cfg_params%get_param_logical('biogeochemistry.sediments.output_swi_bio_fluxes', default=.false.)   
        SedP%output_deposition_fluxes  = cfg_params%get_param_logical('biogeochemistry.sediments.output_deposition_fluxes', default=.false.)
        SedP%output_resuspension_fluxes = cfg_params%get_param_logical( &
            'biogeochemistry.sediments.output_resuspension_fluxes', default=.false.)         

        ! Disable resuspension diagnostics when natural resuspension is disabled.
        if (SedP%output_resuspension_fluxes .and. .not. SedP%resuspension_enabled) then
            write(*,'(A)') '  WARNING: Resuspension flux output requested, but natural resuspension is disabled.'
            write(*,'(A)') '           Resuspension flux output will be disabled.'
            SedP%output_resuspension_fluxes = .false.
        end if
        !--------- Numerics---------------------
        SedP%cnpar_sed  = cfg_params%get_param_num('biogeochemistry.sediments.cnpar_sed', default=def_cnpar_sed, finite=.true., min=0.0_rk, max=1._rk)
    end subroutine read_sed_parameters


    ! Return the data structure pre-filled with defaults
    pure function default_bio_params() result(p)
        type(BioParams) :: p
        p%sediments_enabled  = def_sed_enabled
        p%repair             = def_repair
        p%output_conserved   = def_conserv
        p%cnpar              = def_cnpar
        p%max_substeps       = def_max_substeps
        p%min_dt             = def_min_dt
    end function default_bio_params

    pure function default_sed_params() result(p)
        type(SedParams) :: p

        p%sed_rate    = def_sed_rate
        p%poro_sfc    = def_poro_sfc
        p%poro_deep   = def_poro_deep
        p%poro_decay  = def_poro_decay

        p%resuspension_enabled = def_resuspension_enabled
        p%tau_crit = def_tau_crit
        p%erosion_coefficient = def_erosion_coefficient
        p%sediment_density = def_sediment_density

        p%biot_mode   = def_biot_mode
        p%biot_db_sfc = def_db_sfc
        p%biot_mld    = def_biot_mld
        p%biot_ez     = def_biot_ez

        p%irr_mode    = def_irr_mode
        p%irr_sfc     = def_irr_sfc
        p%irr_ez      = def_irr_ez

        p%faunal_recovery_rate = def_faunal_recovery_rate
        p%faunal_activity_min = def_faunal_activity_min

        p%bottom_outflow = def_bottom_outflow

        p%cnpar_sed   = def_cnpar_sed

        p%output_swi_fluxes        = .false.
        p%output_swi_diff_fluxes   = .false.
        p%output_swi_bio_fluxes    = .false.
        p%output_deposition_fluxes = .false.
        p%output_resuspension_fluxes = .false.
    end function default_sed_params


    pure function remove_null_name(raw) result(out)
        character(*), intent(in) :: raw
        character(:), allocatable :: out
        character(:), allocatable :: low

        low = to_lower(trim(raw))

        if (low == 'off' .or. low == 'false' .or. low == 'null' .or. &
            low == 'none' .or. low == '~' .or. low == '') then
            out = ''
        else
            out = trim(raw)
        end if
    end function remove_null_name

end module bio_params