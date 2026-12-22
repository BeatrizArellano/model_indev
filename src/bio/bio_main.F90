module bio_main    
    use bio_params,          only: read_bio_parameters, mol_diff
    use bio_types,           only: BioEnv, DIFF_NONE, DIFF_O2CO2_AB, DIFF_ION_LINEAR, &
                                   DIFF_ARRHENIUS, DIFF_WILKE_CHANG, DIFF_STOKES_EINSTEIN
    use event_manager,       only: EventManager   
    use fabm
    use physics_forcing,     only: ForcingSnapshot
    use geo_utils,           only: LocationInfo    
    use grids,               only: VerticalGrid
    use initial_profiles,    only: set_initial_profiles, set_initial_sediment_values
    use molecular_diffusion, only: molecular_diffusivity, viscosity
    use numerical_stability, only: compute_transport_safe_dt, compute_reaction_safe_dt
    use output_static,       only: StaticProfile
    use physics_types,       only: PhysicsState
    use pressure,            only: compute_pressure 
    use precision_types,     only: rk, lk
    use precision_utils,     only: get_nan_rk
    use read_config_yaml,    only: ConfigParams
    use sediment,            only: init_sediment, output_sed_profiles, clear_sediment_env, write_tracer_properties, &
                                   phase_to_bulk, bulk_to_phase, phase_to_bulk_all, bulk_to_phase_all, recover_faunal_activity
    use sediment,            only: update_hydrodynamic_dispersion
    use sediment_diffusion,  only: scalar_diffusion_sed
    use sediment_exchange,   only: compute_solute_flux_swi, apply_particulate_deposition, apply_bioirrigation, &
                                   compute_natural_erosion, apply_particulate_exchange
    use state_loader,        only: StateData, set_initial_state
    use time_types,          only: DateTime, CFCalendar
    use time_utils,          only: sec_per_day
    use tridiagonal,         only: init_tridiag, clear_tridiag
    use variable_registry,   only: register_variable, output_all_variables
    use vertical_mixing,     only: scalar_diffusion, BC_NEUMANN 
    use vertical_transport,  only: apply_vertical_transport, velocity_at_interfaces
    

  implicit none
  private

  public :: init_bio_fabm, integrate_bio_fabm, end_bio_fabm


contains

    subroutine init_bio_fabm(cfg, location, wat_grid, sed_grid, full_grid, sim_startdate, sim_enddate, cal, &
                             load_yearly, timestep, PS, FS, h0b, BE, EVT, load_init_state, init_state, static_prof)
        type(ConfigParams),       intent(in) :: cfg
        type(LocationInfo),       intent(in) :: location
        type(VerticalGrid),       intent(in) :: wat_grid
        type(VerticalGrid),       intent(in) :: sed_grid
        type(VerticalGrid),       intent(in) :: full_grid
        type(DateTime),           intent(in) :: sim_startdate, sim_enddate
        type(CFCalendar),         intent(in) :: cal
        logical,                  intent(in) :: load_yearly
        integer(lk), intent(in)              :: timestep
        type(PhysicsState),       intent(in) :: PS
        type(ForcingSnapshot),    intent(in) :: FS
        real(rk),                 intent(in) :: h0b
        type(BioEnv),          intent(inout) :: BE
        type(EventManager),    intent(inout) :: EVT
        logical,                  intent(in) :: load_init_state
        type(StateData),          intent(in) :: init_state
        type(StaticProfile),   allocatable, intent(inout) :: static_prof(:)


        integer  :: ivar, nz, nint, nsfc, nbtm
        integer  :: n_total_int_diag, n_save_int, j
        integer  :: n_total_hz_diag, n_save_hz
        integer  :: irelax, n_save_relax
        real(rk) :: dt_main

        logical :: ok, applied
        character(len=512) :: msg

        write(*,'(A)') 'Initialising biogeochemistry via FABM...'

        call read_bio_parameters(cfg,BE%params)
        ! Check whether there is a configuration file for input data set
        BE%has_input = allocated(BE%params%input_cfg_file)
        if (BE%has_input) BE%has_input = len_trim(BE%params%input_cfg_file) > 0
        ! Check whether there is a configuration file for input data set
        BE%has_events = allocated(BE%params%event_cfg_file)
        if (BE%has_events) BE%has_events = len_trim(BE%params%event_cfg_file) > 0
        ! Check whether there are profiles for interior variables to be initialised
        BE%has_init_profiles = allocated(BE%params%input_profiles_file)
        if (BE%has_init_profiles) BE%has_init_profiles = len_trim(BE%params%input_profiles_file) > 0

        dt_main     = real(timestep, rk)
        BE%wat_grid = wat_grid               ! Water grid
        BE%nwat     = BE%wat_grid%nz
        BE%grid     = full_grid
        BE%sed_grid = sed_grid
        nz          = BE%grid%nz             ! Number of vertical layers in the full grid (water-only or water+sediments if it's the case)    

        BE%BS%h0b   = h0b                    ! Roughness height (for sediment-water exchange)

        if (BE%params%sediments_enabled) then
            if (full_grid%nz /= sed_grid%nz + wat_grid%nz) stop 'init_bio_fabm: full_grid size mismatch'
            write(*,'(A)') '  Computing profiles for sediment properties...'
            call init_sediment(cfg,BE%sed_grid, BE%SED)
            ! Number of sediment/water layers and useful indices
            BE%nsed = BE%sed_grid%nz
            BE%k_sed_btm = 1
            BE%k_sed_sfc = BE%nsed             ! Layer of sediments at Sediment-water interface
            BE%k_wat_btm = BE%nsed + 1         ! Index for deepest water layer
            BE%k_wat_sfc = BE%nsed + BE%nwat   

            ! Set full-column porosity values
            if (.not. allocated(BE%BS%porosity)) allocate(BE%BS%porosity(nz))
            BE%BS%porosity = 1.0_rk
            BE%BS%porosity(1:BE%nsed) = BE%SED%poro(1:BE%nsed)

            ! Build static profiles for output file (porosity and sedimetn mask)
            call output_sed_profiles(BE%grid, BE%nsed, BE%BS%porosity, BE%SED, static_prof)
            
            if (BE%SED%is_init) then
                write(*,'("  ✓ Sediments initialised successfully with ",I0," layers.")') BE%nsed
            end if
        else 
            BE%nsed = 0
            BE%k_sed_btm = 0
            BE%k_sed_sfc = 0
            BE%k_wat_btm = 1
            BE%k_wat_sfc = BE%nwat
        end if
         
        ! Initialize (reads FABM configuration from fabm.yaml)
        ! After this the number of biogeochemical variables is fixed.
        BE%model => fabm_create_model(BE%params%config_file)

        ! Provide extents of the spatial domain (number of layers nz for a 1D column)
        call BE%model%set_domain(nz, seconds_per_time_unit=dt_main)

        !--------------------------------------------------------
        !  Scan Input configuration file and validate input data
        !--------------------------------------------------------
        if (BE%has_input) then
            call BE%inputs%init(BE%params%input_cfg_file, BE%model, BE%has_input, k_wat_sfc=BE%k_wat_sfc, k_wat_btm=BE%k_wat_btm, &
                                calendar_cfg=cal, location=location, start_datetime=sim_startdate, end_datetime=sim_enddate, &
                                load_yearly=load_yearly, target_depth=BE%wat_grid%z, ok=ok, errmsg=msg)

            if (.not. ok) stop 'BioInputs init failed: '//trim(msg)
        end if

        !--------------------------------------------------------
        !  Prepare external input data
        !--------------------------------------------------------
        if (BE%has_input) then
            if (BE%inputs%has_active_dependencies .or. BE%inputs%has_active_sources .or. &
                BE%inputs%has_active_relaxations) then
                call BE%inputs%prepare(timestep, ok=ok, errmsg=msg)
                if (.not. ok) stop 'BioInputs init failed: '//trim(msg)
            end if
        end if

        ! ---- Interior state variables ---------------
        nint = size(BE%model%interior_state_variables)
        BE%BS%n_interior = nint
        if (nint > 0) then
            ! Allocate the array for interior tracers concentrations
            if(allocated(BE%BS%interior_state)) deallocate(BE%BS%interior_state)
            allocate(BE%BS%interior_state(nz, nint))  
            allocate(BE%tracer_info(nint))     ! Allocate array to store tracer properties (diffusivity, adsorption)    
            if (BE%params%sediments_enabled) then
                ! Array to store concentrations per bulk-sediment volume
                if(allocated(BE%SED%bulk_conc)) deallocate(BE%SED%bulk_conc)
                allocate(BE%SED%bulk_conc(BE%nsed, nint)) 
                BE%SED%bulk_conc = 0._rk

                ! Array to store free-solution molecular diffusivities in the sediment (unique per tracer)
                if (allocated(BE%SED%diff_sed0)) deallocate(BE%SED%diff_sed0)
                allocate(BE%SED%diff_sed0(nint)) 
                BE%SED%diff_sed0 = 0.0_rk

                ! Arrays to store sediment-water fluxes of solutes
                if(allocated(BE%SED%swi_flux))        deallocate(BE%SED%swi_flux)
                if(allocated(BE%SED%swi_flux_out))    deallocate(BE%SED%swi_flux_out)
                if(allocated(BE%SED%bioirr_flux))     deallocate(BE%SED%bioirr_flux)
                if(allocated(BE%SED%bioirr_flux_out)) deallocate(BE%SED%bioirr_flux_out)
                if(allocated(BE%SED%total_swi_flux))  deallocate(BE%SED%total_swi_flux)
                if (allocated(BE%SED%deposition_flux))     deallocate(BE%SED%deposition_flux)
                if (allocated(BE%SED%deposition_flux_out)) deallocate(BE%SED%deposition_flux_out)
                if (allocated(BE%SED%resuspension_flux)) deallocate(BE%SED%resuspension_flux)
                if (allocated(BE%SED%resuspension_flux_out)) deallocate(BE%SED%resuspension_flux_out)

                allocate(BE%SED%swi_flux(nint))                 
                allocate(BE%SED%swi_flux_out(nint)) 
                allocate(BE%SED%bioirr_flux(nint)) 
                allocate(BE%SED%bioirr_flux_out(nint)) 
                allocate(BE%SED%total_swi_flux(nint)) 
                allocate(BE%SED%deposition_flux(nint))
                allocate(BE%SED%deposition_flux_out(nint))
                allocate(BE%SED%resuspension_flux(nint))
                allocate(BE%SED%resuspension_flux_out(nint))

                BE%SED%swi_flux            = 0._rk
                BE%SED%swi_flux_out        = 0._rk
                BE%SED%bioirr_flux         = 0._rk
                BE%SED%bioirr_flux_out     = 0._rk
                BE%SED%total_swi_flux      = 0._rk
                BE%SED%deposition_flux     = 0._rk
                BE%SED%deposition_flux_out = 0._rk
                BE%SED%resuspension_flux     = 0._rk
                BE%SED%resuspension_flux_out = 0._rk
                BE%SED%natural_erosion_flux_out = 0._rk
                
            end if   
            do ivar = 1, nint
                ! Point FABM to the current concentration state for biogeochemical tracers
                call BE%model%link_interior_state_data(ivar, BE%BS%interior_state(:,ivar))
                ! Register metadata for variables
                call register_variable(BE%int_vars, name=trim(BE%model%interior_state_variables(ivar)%name),      &
                                       long_name=trim(BE%model%interior_state_variables(ivar)%long_name),         &
                                       units=trim(BE%model%interior_state_variables(ivar)%units),                 &
                                       minimum=BE%model%interior_state_variables(ivar)%minimum,                   &
                                       maximum=BE%model%interior_state_variables(ivar)%maximum,                   &
                                       missing_value=BE%model%interior_state_variables(ivar)%missing_value,       &
                                       vert_coord='centre', n_space_dims=1, data_1d=BE%BS%interior_state(:,ivar), &
                                       state_var=.true.)   

                ! Retrieve useful properties 
                BE%tracer_info(ivar)%fabm_index = ivar 
                ! Is transport disabled?
                BE%tracer_info(ivar)%disable_transport = BE%model%interior_state_variables(ivar)%properties%get_logical('disable_transport', default=.false.)          
                ! Phase classification - Important when sediments are enabled
                if (BE%params%sediments_enabled) then
                    ! FABM provides is_solute (true/false).
                    BE%tracer_info(ivar)%is_solute = BE%model%interior_state_variables(ivar)%properties%get_logical('is_solute', default=.false.)
                    BE%tracer_info(ivar)%is_particulate = .not. BE%tracer_info(ivar)%is_solute     
                                                                                                
                    ! Retrieve diffusivity properties for the solute
                    if (BE%tracer_info(ivar)%is_solute) then

                        if (BE%SED%params_user%output_swi_fluxes) then
                            call register_variable(BE%tot_swiflux_vars, &
                                name='swi_total_flux_'//trim(BE%model%interior_state_variables(ivar)%name), &
                                long_name='Total sediment-water interface flux of '//trim(BE%model%interior_state_variables(ivar)%long_name)//' (positive upward into water column)', &
                                units=trim(BE%model%interior_state_variables(ivar)%units)//' m d-1', &
                                vert_coord='bottom', n_space_dims=0, &
                                data_0d=BE%SED%total_swi_flux(ivar), &
                                state_var=.false.)
                        end if

                        if (BE%SED%params_user%output_swi_diff_fluxes) then
                            call register_variable(BE%dif_swiflux_vars, &
                                name='swi_diff_flux_'//trim(BE%model%interior_state_variables(ivar)%name), &
                                long_name='Diffusive SWI flux (including physical dispersion if enabled) of '//trim(BE%model%interior_state_variables(ivar)%long_name)//' (positive upward into water column)', &
                                units=trim(BE%model%interior_state_variables(ivar)%units)//' m d-1', &
                                vert_coord='bottom', n_space_dims=0, &
                                data_0d=BE%SED%swi_flux_out(ivar), &
                                state_var=.false.)
                        end if

                        if (BE%SED%params_user%output_swi_bio_fluxes) then
                            call register_variable(BE%bio_swiflux_vars, &
                                name='swi_bio_flux_'//trim(BE%model%interior_state_variables(ivar)%name), &
                                long_name='Bioirrigation sediment-water interface flux of '//trim(BE%model%interior_state_variables(ivar)%long_name)//' (positive upward into water column)', &
                                units=trim(BE%model%interior_state_variables(ivar)%units)//' m d-1', &
                                vert_coord='bottom', n_space_dims=0, &
                                data_0d=BE%SED%bioirr_flux_out(ivar), &
                                state_var=.false.)
                        end if

                        ! Adsorption coefficient
                        BE%tracer_info(ivar)%adsorption = BE%model%interior_state_variables(ivar)%properties%get_real('adsorption', default = 0._rk)   

                        ! -Method to compute diffusivity vs T (solutes only) 
                        ! Default to none; only solutes should define diffusivity methods.
                        BE%tracer_info(ivar)%diff_method = BE%model%interior_state_variables(ivar)%properties%get_integer('diff_method', default=DIFF_NONE)

                        select case (BE%tracer_info(ivar)%diff_method)

                        case (DIFF_NONE) 
                            write(*,*) 'ERROR: Solute tracer "', trim(BE%model%interior_state_variables(ivar)%name), &
                                        '" is defined as solute (is_solute=true) but not a specified method to compute diffusivity (diff_method).'
                            stop 1
                        case (DIFF_O2CO2_AB)
                            BE%tracer_info(ivar)%A = BE%model%interior_state_variables(ivar)%properties%get_real('A', default=0._rk)
                            BE%tracer_info(ivar)%B = BE%model%interior_state_variables(ivar)%properties%get_real('B', default=0._rk)
                            if (BE%tracer_info(ivar)%A <= 0._rk .or. BE%tracer_info(ivar)%B <= 0._rk) then
                                write(*,*) 'ERROR: O2/CO2 diffusivity requires A>0 and B>0 for tracer "', &
                                            trim(BE%model%interior_state_variables(ivar)%name), '".'
                                stop 1
                            end if

                        case (DIFF_ION_LINEAR)
                            BE%tracer_info(ivar)%m0 = BE%model%interior_state_variables(ivar)%properties%get_real('m0', default=0._rk)
                            BE%tracer_info(ivar)%m1 = BE%model%interior_state_variables(ivar)%properties%get_real('m1', default=0._rk)
                            if (BE%tracer_info(ivar)%m0 == 0._rk .and. BE%tracer_info(ivar)%m1 == 0._rk) then
                                write(*,*) 'ERROR: Ion linear diffusivity requires positive m0 and m1 for tracer "', &
                                            trim(BE%model%interior_state_variables(ivar)%name), '".'
                                stop 1
                            end if

                        case (DIFF_ARRHENIUS)
                            BE%tracer_info(ivar)%A0 = BE%model%interior_state_variables(ivar)%properties%get_real('A0', default=0._rk)
                            BE%tracer_info(ivar)%Ea = BE%model%interior_state_variables(ivar)%properties%get_real('Ea', default=0._rk)
                            if (BE%tracer_info(ivar)%A0 <= 0._rk .or. BE%tracer_info(ivar)%Ea <= 0._rk) then
                                write(*,*) 'ERROR: Arrhenius diffusivity requires A0>0 and Ea>0 for tracer "', &
                                            trim(BE%model%interior_state_variables(ivar)%name), '".'
                                stop 1
                            end if

                        case (DIFF_WILKE_CHANG)
                            BE%tracer_info(ivar)%Vb = BE%model%interior_state_variables(ivar)%properties%get_real('Vb', default=0._rk)
                            if (BE%tracer_info(ivar)%Vb <= 0._rk) then
                                write(*,*) 'ERROR: Wilke–Chang diffusivity requires Vb>0 for tracer "', &
                                            trim(BE%model%interior_state_variables(ivar)%name), '".'
                                stop 1
                            end if

                        case (DIFF_STOKES_EINSTEIN)
                            BE%tracer_info(ivar)%Dref = BE%model%interior_state_variables(ivar)%properties%get_real('Dref', default=0._rk)
                            BE%tracer_info(ivar)%Tref = BE%model%interior_state_variables(ivar)%properties%get_real('Tref', default=0._rk)
                            BE%tracer_info(ivar)%Sref = BE%model%interior_state_variables(ivar)%properties%get_real('Sref', default=0._rk)
                            if (BE%tracer_info(ivar)%Dref <= 0._rk .or. BE%tracer_info(ivar)%Tref <= 0._rk .or. BE%tracer_info(ivar)%Sref < 0._rk) then !Pure water becomes ice at 0°C
                                write(*,*) 'ERROR: Stokes–Einstein diffusivity requires Dref>0 and Tref>0, Sref>=0 for tracer "', &
                                            trim(BE%model%interior_state_variables(ivar)%name), '".'
                                stop 1
                            end if
                        case default
                            write(*,*) 'ERROR: Unknown diff_method for tracer "', trim(BE%model%interior_state_variables(ivar)%name), &
                                        '": ', BE%tracer_info(ivar)%diff_method
                            stop 1
                        end select
                    end if

                    !-----------------------
                    ! Register solids
                    !----------------------
                    if (BE%tracer_info(ivar)%is_particulate) then
                        if (BE%SED%params_user%output_deposition_fluxes) then

                            call register_variable(BE%deposition_flux_vars, name='dep_flux_'// &
                                                   trim(BE%model%interior_state_variables(ivar)%name), &
                                                   long_name='Deposition flux of '// &
                                                   trim(BE%model%interior_state_variables(ivar)%long_name)// &
                                                   ' into sediments (positive downward)', &
                                                   units=trim(BE%model%interior_state_variables(ivar)%units)//' m d-1', &
                                                   vert_coord='bottom', n_space_dims=0, &
                                                   data_0d=BE%SED%deposition_flux_out(ivar), &
                                                   state_var=.false.)

                        end if

                        if (BE%SED%params_user%output_resuspension_fluxes) then
                            call register_variable(BE%resuspension_flux_vars, name='resusp_flux_'// &
                                                   trim(BE%model%interior_state_variables(ivar)%name), &
                                                   long_name='Gross resuspension flux of '// &
                                                   trim(BE%model%interior_state_variables(ivar)%long_name)// &
                                                   ' from surface sediments (positive upward)', &
                                                   units=trim(BE%model%interior_state_variables(ivar)%units)//' m d-1', &
                                                   vert_coord='bottom', n_space_dims=0, &
                                                   data_0d=BE%SED%resuspension_flux_out(ivar), &
                                                   state_var=.false.)
                        end if
                    end if
                end if
            end do
            if (BE%params%sediments_enabled) then
                if (BE%SED%params_user%output_resuspension_fluxes) then
                    call register_variable(BE%resuspension_flux_vars, name='natural_erosion_flux', &
                                           long_name='Potential dry-sediment erosion driven by bottom shear stress', &
                                           units='kg m-2 d-1', vert_coord='bottom', n_space_dims=0, &
                                           data_0d=BE%SED%natural_erosion_flux_out, state_var=.false.)
                end if
            end if
            ! Register only relaxation entries with output: true.
            ! The full active-relaxation index is preserved for the solver.
            n_save_relax = 0
            if (BE%has_input .and. BE%inputs%has_active_relaxations) then
                do irelax = 1, size(BE%inputs%relaxations)
                    if (BE%inputs%relaxations(irelax)%output) n_save_relax = n_save_relax + 1
                end do
                if (n_save_relax > 0) then
                    allocate(BE%relax_tendency(BE%nwat, size(BE%inputs%relaxations)))
                    BE%relax_tendency = 0.0_rk
                    do irelax = 1, size(BE%inputs%relaxations)
                        if (.not. BE%inputs%relaxations(irelax)%output) cycle
                        ivar = BE%inputs%relaxations(irelax)%state_index
                        call register_variable(BE%relax_vars, &
                            name='relax_'//trim(BE%inputs%relaxations(irelax)%tracer), &
                            long_name='Water-column relaxation tendency of '// &
                                      trim(BE%model%interior_state_variables(ivar)%long_name), &
                            units=trim(BE%model%interior_state_variables(ivar)%units)//' s-1', &
                            vert_coord='centre', n_space_dims=1, &
                            data_1d=BE%relax_tendency(:,irelax), state_var=.false.)
                    end do
                    call output_all_variables(BE%relax_vars)
                end if
            end if
            if (allocated(BE%int_vars))             call output_all_variables(BE%int_vars)
            if (allocated(BE%tot_swiflux_vars))     call output_all_variables(BE%tot_swiflux_vars)
            if (allocated(BE%dif_swiflux_vars))     call output_all_variables(BE%dif_swiflux_vars)
            if (allocated(BE%bio_swiflux_vars))     call output_all_variables(BE%bio_swiflux_vars)
            if (allocated(BE%deposition_flux_vars)) call output_all_variables(BE%deposition_flux_vars)
            if (allocated(BE%resuspension_flux_vars)) call output_all_variables(BE%resuspension_flux_vars)
            ! Write dat file with information of the tracer properties
            if(BE%params%sediments_enabled) call write_tracer_properties(BE, 'tracer_properties.dat')
        end if

        ! Allocating working arrays        
        allocate(BE%tendency_int(nz,nint))                        ! FABM Sources (dC/dt) 
        allocate(BE%tendency_int_evt(nz,nint))                    ! Sources from external events (dC/dt) 
        allocate(BE%tendency_int_total(nz,nint))                  ! Total sources FABM + external (dC/dt) 
        allocate(BE%velocity(nz,nint))                            ! Velocities
        allocate(BE%vel_faces(0:nz,nint))                         ! Velocities at interfaces
        allocate(BE%flux_sf(nint));    allocate(BE%flux_bt(nint)) ! Fluxes at the surface and bottom of interior variables 

        ! --- Bottom-only state variables ---
        nbtm = size(BE%model%bottom_state_variables)
        BE%BS%n_bottom = nbtm
        if (nbtm > 0) then
            if (allocated(BE%BS%bottom_state)) deallocate(BE%BS%bottom_state)
            allocate(BE%BS%bottom_state(nbtm))            
            ! Link FABM to the bottom state vector
            call BE%model%link_all_bottom_state_data(BE%BS%bottom_state)
            do ivar=1, nbtm
                call register_variable(BE%btm_vars, name=trim(BE%model%bottom_state_variables(ivar)%name),    &
                                       long_name=trim(BE%model%bottom_state_variables(ivar)%long_name),       &
                                       units=trim(BE%model%bottom_state_variables(ivar)%units),               &
                                       minimum=BE%model%bottom_state_variables(ivar)%minimum,                 &
                                       maximum=BE%model%bottom_state_variables(ivar)%maximum,                 &
                                       missing_value=BE%model%bottom_state_variables(ivar)%missing_value,     &
                                       vert_coord='bottom', n_space_dims=0, data_0d=BE%BS%bottom_state(ivar), &
                                       state_var=.true.) 
            end do
            if (allocated(BE%btm_vars)) call output_all_variables(BE%btm_vars)
        end if
        ! Allocate working array for sources (dC/dt) at the bottom
        allocate(BE%tendency_bt(nbtm))

        ! --- Surface-only state variables ---
        nsfc = size(BE%model%surface_state_variables)
        BE%BS%n_surface = nsfc
        if (nsfc > 0) then
            if (allocated(BE%BS%surface_state)) deallocate(BE%BS%surface_state)
            allocate(BE%BS%surface_state(nsfc))         
            ! Link FABM to the surface state vector
            call BE%model%link_all_surface_state_data(BE%BS%surface_state)
            do ivar=1, nsfc
                call register_variable(BE%sfc_vars, name=trim(BE%model%surface_state_variables(ivar)%name),     &
                                       long_name=trim(BE%model%surface_state_variables(ivar)%long_name),        &
                                       units=trim(BE%model%surface_state_variables(ivar)%units),                &
                                       minimum=BE%model%surface_state_variables(ivar)%minimum,                  &
                                       maximum=BE%model%surface_state_variables(ivar)%maximum,                  &
                                       missing_value=BE%model%surface_state_variables(ivar)%missing_value,      &
                                       vert_coord='surface', n_space_dims=0, data_0d=BE%BS%surface_state(ivar), &
                                       state_var=.true.) 
            end do
            if (allocated(BE%sfc_vars)) call output_all_variables(BE%sfc_vars)
        end if
        ! Allocate working array for sources (dC/dt) at the surface
        allocate(BE%tendency_sf(nsfc));                

        
        BE%BS%n_total = nint + nsfc + nbtm  ! Total number of state variables

        !---- Interior diagnostic variables -----------
        n_total_int_diag = size(BE%model%interior_diagnostic_variables)
        n_save_int       = 0
        ! Count diagnostics that bio models marked as save=true
        do ivar = 1, n_total_int_diag
            if (BE%model%interior_diagnostic_variables(ivar)%save) n_save_int = n_save_int + 1
        end do
        BE%n_diag_int = n_save_int

        if (n_save_int > 0) then
            if (allocated(BE%diag_int))       deallocate(BE%diag_int)
            if (allocated(BE%diag_int_index)) deallocate(BE%diag_int_index)
            if (allocated(BE%diag_int_vars))  deallocate(BE%diag_int_vars)

            allocate(BE%diag_int(nz, n_save_int))
            allocate(BE%diag_int_index(n_save_int))

            j = 0
            do ivar = 1, n_total_int_diag
                if (.not. BE%model%interior_diagnostic_variables(ivar)%save) cycle
                j = j + 1
                BE%diag_int_index(j) = ivar   ! map our j-th diagnostic to FABM index i

                call register_variable( BE%diag_int_vars,                                                           &
                                        name        = trim(BE%model%interior_diagnostic_variables(ivar)%name),      &
                                        long_name   = trim(BE%model%interior_diagnostic_variables(ivar)%long_name), &
                                        units       = trim(BE%model%interior_diagnostic_variables(ivar)%units),     &
                                        minimum     = BE%model%interior_diagnostic_variables(ivar)%minimum,         &
                                        maximum     = BE%model%interior_diagnostic_variables(ivar)%maximum,         &
                                        missing_value = BE%model%interior_diagnostic_variables(ivar)%missing_value, &
                                        vert_coord  = 'centre',                                                 &
                                        n_space_dims= 1,                                                        &
                                        data_1d     = BE%diag_int(:, j))
            end do
            if (allocated(BE%diag_int_vars)) call output_all_variables(BE%diag_int_vars)
        end if

        ! Horizontal diagnostics with save=true
        n_total_hz_diag = size(BE%model%horizontal_diagnostic_variables)
        n_save_hz       = 0

        do ivar = 1, n_total_hz_diag
            if (BE%model%horizontal_diagnostic_variables(ivar)%save) n_save_hz = n_save_hz + 1
        end do
        BE%n_diag_hz = n_save_hz

        if (n_save_hz > 0) then
            if (allocated(BE%diag_hz))       deallocate(BE%diag_hz)
            if (allocated(BE%diag_hz_index)) deallocate(BE%diag_hz_index)
            if (allocated(BE%diag_hz_vars))  deallocate(BE%diag_hz_vars)

            allocate(BE%diag_hz(n_save_hz))
            allocate(BE%diag_hz_index(n_save_hz))

            j = 0
            do ivar = 1, n_total_hz_diag
                if (.not. BE%model%horizontal_diagnostic_variables(ivar)%save) cycle
                j = j + 1
                BE%diag_hz_index(j) = ivar   ! map our j-th diagnostic to FABM index

                call register_variable( BE%diag_hz_vars,                                         &
                                        name        = trim(BE%model%horizontal_diagnostic_variables(ivar)%name),        &
                                        long_name   = trim(BE%model%horizontal_diagnostic_variables(ivar)%long_name),   &
                                        units       = trim(BE%model%horizontal_diagnostic_variables(ivar)%units),       &
                                        minimum=BE%model%horizontal_diagnostic_variables(ivar)%minimum,                 &
                                        maximum=BE%model%horizontal_diagnostic_variables(ivar)%maximum,                 &
                                        missing_value=BE%model%horizontal_diagnostic_variables(ivar)%missing_value,     &
                                        vert_coord  = 'none',                                                        &
                                        n_space_dims= 0,                                                             &
                                        data_0d     = BE%diag_hz(j))
            end do
            if (allocated(BE%diag_hz_vars)) call output_all_variables(BE%diag_hz_vars)
        end if

        ! For conserved Quantities
        if (BE%params%output_conserved) then
            BE%n_conserved = size(BE%model%conserved_quantities)
            if (BE%n_conserved > 0) then
                allocate(BE%conserved_interior(nz, BE%n_conserved))
                allocate(BE%conserved_boundary(BE%n_conserved))
                allocate(BE%conserved_total(BE%n_conserved))

                BE%conserved_interior = 0.0_rk
                BE%conserved_boundary = 0.0_rk
                BE%conserved_total    = 0.0_rk
                ! register variables for output      
                do ivar=1, BE%n_conserved
                    call register_variable(BE%conserved_vars,                                                       &
                                            name='conserved_'//trim(BE%model%conserved_quantities(ivar)%name),      &
                                            long_name='Column-integrated total of '//trim(BE%model%conserved_quantities(ivar)%long_name),        &
                                            units=trim(BE%model%conserved_quantities(ivar)%units)//'*m',            &
                                            minimum=BE%model%conserved_quantities(ivar)%minimum,                    &
                                            maximum=BE%model%conserved_quantities(ivar)%maximum,                    &
                                            missing_value=BE%model%conserved_quantities(ivar)%missing_value,        &
                                            vert_coord='surface', n_space_dims=0, data_0d=BE%conserved_total(ivar)) 
                end do
                if (allocated(BE%conserved_vars)) call output_all_variables(BE%conserved_vars)
            end if
        end if

        ! Provide location info to FABM
        call BE%model%link_interior_data(fabm_standard_variables%depth,BE%grid%z)                ! layer depths at centres
        call BE%model%link_interior_data(fabm_standard_variables%cell_thickness,BE%grid%dz)      ! layer thicknesses
        call BE%model%link_horizontal_data(fabm_standard_variables%latitude, location%lat)       ! Latitude
        call BE%model%link_horizontal_data(fabm_standard_variables%longitude, location%lon)      ! Longitude
        call BE%model%link_horizontal_data(fabm_standard_variables%bottom_depth, location%depth) ! Bottom depth
        ! call model%set_bottom_index(bottom_indices)

        ! Getting runtime variable ids to link environmental data to FABM.
        BE%id_temp    = BE%model%get_interior_variable_id(fabm_standard_variables%temperature)
        BE%id_salt    = BE%model%get_interior_variable_id(fabm_standard_variables%practical_salinity)
        BE%id_rho     = BE%model%get_interior_variable_id(fabm_standard_variables%density)
        BE%id_par     = BE%model%get_interior_variable_id(fabm_standard_variables%downwelling_photosynthetic_radiative_flux)
        BE%id_swr     = BE%model%get_interior_variable_id(fabm_standard_variables%downwelling_shortwave_flux)
        BE%id_pres    = BE%model%get_interior_variable_id(fabm_standard_variables%pressure)
       
        ! Horizontal variables
        BE%id_windspd = BE%model%get_horizontal_variable_id(fabm_standard_variables%wind_speed)
        BE%id_slp     = BE%model%get_horizontal_variable_id(fabm_standard_variables%surface_air_pressure)
        BE%id_par_sfc = BE%model%get_horizontal_variable_id(fabm_standard_variables%surface_downwelling_photosynthetic_radiative_flux)
        BE%id_swr_sfc = BE%model%get_horizontal_variable_id(fabm_standard_variables%surface_downwelling_shortwave_flux)
        BE%id_stressb = BE%model%get_horizontal_variable_id(fabm_standard_variables%bottom_stress)

        ! Scalar
        BE%id_yearday = BE%model%get_scalar_variable_id(fabm_standard_variables%number_of_days_since_start_of_the_year)
        call BE%model%link_scalar(BE%id_yearday, BE%BS%doy)
        
        ! Finding out which interior variables are actually used in FABM
        BE%need_temp    = BE%model%is_variable_used(BE%id_temp) 
        BE%need_salt    = BE%model%is_variable_used(BE%id_salt)
        BE%need_rho     = BE%model%is_variable_used(BE%id_rho)
        BE%need_par     = BE%model%is_variable_used(BE%id_par)
        BE%need_swr     = BE%model%is_variable_used(BE%id_swr)
        BE%need_pres    = BE%model%is_variable_used(BE%id_pres) .or. BE%model%variable_needs_values(BE%id_pres)
        BE%need_windspd = BE%model%is_variable_used(BE%id_windspd)
        BE%need_slp     = BE%model%is_variable_used(BE%id_slp) 
        BE%need_par_sfc = BE%model%is_variable_used(BE%id_par_sfc)
        BE%need_swr_sfc = BE%model%is_variable_used(BE%id_swr_sfc)
        BE%need_stressb = BE%model%is_variable_used(BE%id_stressb)

        if (BE%need_pres) BE%need_rho = .true.    ! if pressure is needed, then we need density too

        if (BE%params%sediments_enabled) then
            BE%need_temp = .true.
            BE%need_salt = .true.
            BE%need_pres = .true.   ! because you use P for viscosity/Deff
            BE%need_rho  = .true.   ! pressure needs rho anyway
        end if
        
        ! Allocating environmental arrays for the full vertical column
        if (BE%need_temp) allocate(BE%BS%temp(nz))
        if (BE%need_salt) allocate(BE%BS%sal(nz))
        if (BE%need_rho)  allocate(BE%BS%rho(nz))

        allocate(BE%BS%vert_diff(0:nz))
        allocate(BE%BS%atten_coeff(nz)) ! Allocate array for attenuation coefficients
        BE%BS%atten_coeff = 0.0_rk 
        call register_variable(BE%env_int_vars,                                                &
                                name='env_atten_bio',                                          &
                                long_name='Attenuation coefficient of PAR by biogeochemistry', &
                                units='m-1',                                                   &
                                vert_coord='centre', n_space_dims=1,                           &
                                data_1d=BE%BS%atten_coeff)

        if (BE%need_pres .or. BE%params%sediments_enabled) then
            if (.not. allocated(BE%BS%pres)) allocate(BE%BS%pres(nz))
            call register_variable(BE%env_int_vars, name='env_pressure',                      &
                                   long_name='Pressure', units='dbar',                        &
                                   vert_coord='centre', n_space_dims=1, data_1d=BE%BS%pres)
        end if
        if (BE%need_par .and. .not. allocated(BE%BS%par)) then
            allocate(BE%BS%par(nz))
            call register_variable(BE%env_int_vars,                                                 &
                                    name='env_par',                                                 &
                                    long_name='Downwelling Photosynthetic Active Radiation',        &
                                    units='W m-2',                                                  &
                                    vert_coord='centre', n_space_dims=1,                            &
                                    data_1d=BE%BS%par)
        end if
        if (BE%need_swr .and. .not. allocated(BE%BS%swr)) then
            allocate(BE%BS%swr(nz))
            call register_variable(BE%env_int_vars,                                         &
                                    name='env_swr',                                         &
                                    long_name='Downwelling shortwave flux',                 &
                                    units='W m-2',                                          &
                                    vert_coord='centre', n_space_dims=1,                    &
                                    data_1d=BE%BS%swr)
        end if    

        !----- Dynamic sediment properties to output
        if (BE%params%sediments_enabled) then
            if (BE%SED%params_user%output_rek) then
                call register_variable(BE%env_int_vars, name='permeability_reynolds', &
                    long_name='Permeability Reynolds number at the sediment-water interface', &
                    units='1', vert_coord='bottom', n_space_dims=0, data_0d=BE%SED%Re_K, state_var=.false.)
            end if
            if (BE%SED%params_user%output_dispersion) then
                if (allocated(BE%BS%full_dispersion)) deallocate(BE%BS%full_dispersion)
                allocate(BE%BS%full_dispersion(0:nz))
                BE%BS%full_dispersion = get_nan_rk()
                call register_variable(BE%env_int_vars, name='porewater_dispersion', &
                    long_name='Hydrodynamic porewater diffusivity excluding molecular diffusion', &
                    units='cm2 d-1', vert_coord='interface', n_space_dims=1, data_1d=BE%BS%full_dispersion, &
                    minimum=0.0_rk, missing_value=get_nan_rk(), state_var=.false.)
            end if
            if(BE%SED%output_bioirr_dynamic) then
                if(allocated(BE%BS%full_bioirr)) deallocate(BE%BS%full_bioirr)
                allocate(BE%BS%full_bioirr(nz)) 
                BE%BS%full_bioirr = get_nan_rk()
                call register_variable(BE%env_int_vars, name='bioirrigation',            &
                                       long_name='Bioirrigation coefficient',            &
                                       units='yr-1', vert_coord='centre', n_space_dims=1, &
                                       data_1d=BE%BS%full_bioirr,                        &
                                       minimum=0.0_rk, missing_value=get_nan_rk(),       &
                                       state_var=.false.)                                 ! Mark as state variables so dynamic sediment properties can be written to restart files.
            end if
            if(BE%SED%output_bioturb_dynamic) then
                if(allocated(BE%BS%full_biotur)) deallocate(BE%BS%full_biotur)
                allocate(BE%BS%full_biotur(0:nz)) 
                BE%BS%full_biotur = get_nan_rk()
                
                call register_variable(BE%env_int_vars, name='bioturbation',                   &
                                       long_name='Bioturbation coefficient (Db)',              &
                                       units='cm2 yr-1', vert_coord='interface', n_space_dims=1, &
                                       data_1d=BE%BS%full_biotur,                              &
                                       minimum=0.0_rk, missing_value=get_nan_rk(),             &
                                       state_var=.false.)
            end if
        end if

        if (allocated(BE%env_int_vars)) call output_all_variables(BE%env_int_vars)

        if (allocated(BE%BS%temp)) BE%BS%temp = 0._rk
        if (allocated(BE%BS%sal)) BE%BS%sal   = 0._rk
        if (allocated(BE%BS%rho)) BE%BS%rho   = 0._rk
        if (allocated(BE%BS%pres)) BE%BS%pres = 0._rk

        ! Point FABM to environmental data  
        if (BE%need_temp) call BE%model%link_interior_data(BE%id_temp, BE%BS%temp)
        if (BE%need_salt) call BE%model%link_interior_data(BE%id_salt, BE%BS%sal)
        if (BE%need_rho)  call BE%model%link_interior_data(BE%id_rho,  BE%BS%rho)
        if (BE%need_pres) call BE%model%link_interior_data(BE%id_pres, BE%BS%pres)
        if (BE%need_swr ) call BE%model%link_interior_data(BE%id_swr,  BE%BS%swr)
        if (BE%need_par ) call BE%model%link_interior_data(BE%id_par,  BE%BS%par)
        if (BE%params%sediments_enabled) call BE%model%link_interior_data(BE%porosity, BE%BS%porosity)

        call BE%model%link_horizontal_data(BE%id_windspd, BE%BS%wind_spd)
        call BE%model%link_horizontal_data(BE%id_slp,     BE%BS%slp)
        call BE%model%link_horizontal_data(BE%id_swr_sfc, BE%BS%short_rad)

        if (BE%need_stressb) call BE%model%link_horizontal_data(BE%id_stressb, BE%BS%stressb)

        ! Linking external dependencies provided by input data
        if (BE%has_input .and. BE%inputs%has_active_dependencies) then
            call BE%inputs%link_to_fabm(BE%model)            
        end if

        ! Require FABM to obtain attenuation coefficients from bio/particles
        call BE%model%require_data(fabm_standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux)
        BE%id_atten   = BE%model%get_interior_variable_id(fabm_standard_variables%attenuation_coefficient_of_photosynthetic_radiative_flux)

        call update_environment_data(PS, FS, BE)

        ! Allocate arrays for variable metadata (if not allocated)
        ! This is only for output purposes (arrays need to be allocated)
        call allocate_metadata_arrays(BE)

        ! Complete initialization and check whether FABM has all dependencies fulfilled
        ! (i.e., whether all required calls to model%link_*_data have been made)
        call BE%model%start()

        ! Pointer for attenuation coefficient array
        BE%atten_ptr => BE%model%get_interior_data(BE%id_atten)
        if (.not. associated(BE%atten_ptr)) then
            error stop 'FABM: atten_ptr not associated (attenuation data from FABM unavailable?).'
        end if

        !---------------------------------
        ! Initialise the tracers
        !---------------------------------
        ! This sets the values defined by the models in FABM
        if (nint > 0) call BE%model%initialize_interior_state(1,nz)
        if (nsfc > 0) call BE%model%initialize_surface_state()
        if (nbtm > 0) call BE%model%initialize_bottom_state()

        ! Load an initial state for all state variables from a file.
        ! This is only for cases where all state variables are provided for physics and biogeochemistry
        if (load_init_state) then
            write(*,'(A)') 'Setting Biogeochemistry initial state from file...'
            if (allocated(BE%int_vars)) then
                if (size(BE%int_vars) > 0) call set_initial_state(init_state, BE%int_vars, grid=BE%grid)
            end if

            if (allocated(BE%sfc_vars)) then
                if (size(BE%sfc_vars) > 0) call set_initial_state(init_state, BE%sfc_vars)
            end if

            if (allocated(BE%btm_vars)) then
                if (size(BE%btm_vars) > 0) call set_initial_state(init_state, BE%btm_vars)
            end if

            if (allocated(BE%env_int_vars)) then
                if (size(BE%env_int_vars) > 0) call set_initial_state(init_state, BE%env_int_vars, grid=BE%grid)
            end if
            write(*,'(A)') '  ✓ Biogeochemistry state variables initialised successfully.'
        end if


        !----------------------------------------
        ! Initialise values in the sediments (if applicable)
        !----------------------------------------
        if (BE%params%sediments_enabled .and. BE%has_input) then
            call set_initial_sediment_values(BE%params%input_cfg_file, BE%model, &
                                             BE%BS%interior_state, BE%nsed, ok, msg, applied)
            if (.not. ok) error stop 'Setting initial sediment values failed: '//trim(msg)
            if (applied) then
                if (load_init_state) then
                    write(*,'(A)') 'WARNING: Prescribed sediment initial values override restart concentrations.'
                end if
                write(*,'(A)') '  ✓ Sediment initial values set successfully.'
            end if
        end if 

        !------------------------------------------
        ! Set initial profiles from file
        !-----------------------------------------
        ! If a file with initial profiles for interior variables is provided
        ! Set initial profiles for specific tracers. 
        ! NOTE: This will override any initial state set earlier
        if (BE%has_init_profiles) then
            write(*,'(A)') 'Setting initial profiles for interior variables from file...'
            write(*,'(A)') 'Note: These profiles will override any initial values from FABM or simulation restart state.'

            call set_initial_profiles(BE%params%input_profiles_file, BE%int_vars, BE%grid, ok, msg)

            if (.not. ok) error stop 'Setting initial profiles failed: '//trim(msg)

            write(*,'(A)') '  ✓ Profiles for interior variables initialised successfully.'
        end if

        if (nbtm > 0 .and. BE%params%sediments_enabled) then
            write(*,'(A)') 'WARNING: Bottom variables reported by FABM are placed at the bottom of the sediment,'
            write(*,'(A)') '         not at the bottom of the water column. Review these variables carefully.'
            write(*,'(A)') '         Fluxes for bottom variables will be ignored when sediments are enabled.'
        end if

        if (BE%BS%n_total <= 0) then
            write(*,*) "No variables found in biogeochemistry, disable biogeochemistry or provide a valid configuration of modules."
            stop 1
        end if

        ! Tridiagonal workspace for water column
        call init_tridiag(BE%wat_trid, BE%nwat)

        ! Initialising counters
        BE%nrepair_int = 0; BE%nrepair_btm=0; BE%nrepair_sfc=0;
        BE%valid_int = .true.; BE%valid_btm=.true.; BE%valid_sfc=.true.
        
        BE%is_init = .true.
        write(*,'("✓ Biogeochemistry initialised successfully with ",I0," state variables:")') BE%BS%n_total
        write(*,'("  ",I0," interior, ",I0," surface and ",I0," bottom variables")') BE%BS%n_interior, BE%BS%n_surface, BE%BS%n_bottom
        write(*,'("  ",I0," interior and ",I0," horizontal diagnostic variable(s).")') &
        BE%n_diag_int, BE%n_diag_hz
        if (BE%params%output_conserved) then
            if (BE%n_conserved > 0) then
                write(*,'("  ",I0," conserved quantity(ies) will be tracked as column-integrated totals.")') &
                    BE%n_conserved
            else
                write(*,'("  FABM reports no conserved quantities for this configuration.")')
            end if
        else
            if (size(BE%model%conserved_quantities) > 0) then
                write(*,'("  Conserved quantities are available (",I0,") but output is disabled (output_conserved_qt: no).")') &
                    size(BE%model%conserved_quantities)
            end if
        end if

        if (BE%has_events) then
            call EVT%init(BE%params%event_cfg_file, BE, sim_startdate, sim_enddate, cal)
        else
            call EVT%init('', BE, sim_startdate, sim_enddate, cal)
        end if

    end subroutine init_bio_fabm

    !=====================================================================================
    ! Update biogeochemistry for one timestep.
    !   - Communicates to FABM current environmental state.
    !   - Gets from FABM source terms and boundary fluxes.
    !   - Applies vertical mixing and moves tracers according to reported velocities.
    !   - Integrates tracer tendencies (sources: dC/dt) subcycling if needed for stability.
    !=====================================================================================
    subroutine integrate_bio_fabm(BE, PS, FS, EVT, timestep, istep_main, model_time_int, date, sec_of_day, doy_fraction)
        type(BioEnv),          intent(inout) :: BE
        type(PhysicsState),    intent(in)    :: PS
        type(ForcingSnapshot), intent(in)    :: FS
        type(EventManager),    intent(inout) :: EVT
        integer(lk),           intent(in)    :: timestep
        integer(lk),           intent(in)    :: istep_main
        integer(lk),           intent(in)    :: model_time_int
        type(DateTime),        intent(in)    :: date
        real(rk),              intent(in)    :: sec_of_day
        real(rk),              intent(in)    :: doy_fraction   ! 0-based day of year + fraction


        integer  :: nz, i, ivar, k, nint, nsfc, nbtm, irelax
        real(rk) :: istep_rk, dt_main, dt_sub, model_time, current_time
        real(rk) :: dt_boundary, dt_numerical, dt_tol
        integer  :: isub
        real(rk) :: dt_done, dt_left
        real(rk) :: dt_transport_safe, dt_reaction_safe, dt_to_next_event
        character(len=128) :: reaction_limiter_name
        integer  :: kwb, kws, ksb, kss, kswi, nwat, nsed, nfaces_wat
        real(rk) :: vel_swi, erosion_flux
        real(rk) :: c_w, c_s, M_old, M_new
        real(rk) :: D0, D0_max, Deff, phi_swi
        real(rk) :: swi_flux, swi_flux_max, swi_flux_applied, flux_into_water, flux_into_sed
        real(rk) :: tol
        real(rk) :: Tbot, Sbot, Pbot
        real(rk) :: nu_kin
        logical  :: enforce_nonneg
        integer  :: ierr   
        real(rk) :: relax_step(BE%nwat) ! Temporary result from the implicit solver


        if (.not. BE%is_init) then
            write(*,*) 'integrate_bio_fabm: Biogeochemistry is not initialised.'
            return
        end if

        nz         = BE%grid%nz              ! Total number of vertical layers       
        istep_rk   = real(istep_main, rk)    ! Current time-step number in the main loop
        dt_main    = real(timestep, rk)
        model_time = real(model_time_int, rk)
        nint       = BE%BS%n_interior        ! Number of interior tracers
        nsfc       = BE%BS%n_surface
        nbtm       = BE%BS%n_bottom;

        ! Local aliases for location indices
        kwb = BE%k_wat_btm                ! Index for water bottom layer
        kws = BE%k_wat_sfc                ! Index for water surface layer
        ksb = BE%k_sed_btm                ! Index for sediment bottom layer
        kss = BE%k_sed_sfc                ! Index for sediment surface layer
        nwat = BE%nwat                    ! number of layers in water column
        nsed = BE%nsed                    ! number of layers in sediments
        kswi = nsed                       ! Index for the sediment-water interface
        nfaces_wat = nwat + 1             ! Number of layer interfaces in water        


        BE%BS%doy = doy_fraction   

        !---------------------------------------------
        ! Update FABM with environment data
        !--------------------------------------------
        call update_environment_data(PS, FS, BE)

        ! Compute potential dry-sediment erosion from bottom shear stress.
        ! This physical erosion rate is shared by all particulate tracers;
        ! actual tracer resuspension is calculated during adaptive substeps.
        ! Stress is fixed over the main biological timestep.
        erosion_flux = 0._rk
        if (BE%params%sediments_enabled) then
            BE%SED%deposition_flux     = 0._rk
            BE%SED%deposition_flux_out = 0._rk
            BE%SED%resuspension_flux     = 0._rk
            BE%SED%resuspension_flux_out = 0._rk
            BE%SED%natural_erosion_flux_out = 0._rk

            if (BE%SED%params_SI%resuspension_enabled) then
                call compute_natural_erosion( &
                    tau_b=BE%BS%stressb, &
                    tau_crit=BE%SED%params_SI%tau_crit, &
                    erosion_coefficient=BE%SED%params_SI%erosion_coefficient, &
                    erosion_flux=erosion_flux)
                BE%SED%natural_erosion_flux_out = erosion_flux * sec_per_day
            end if
        end if

        !-------------------------------------------
        ! Update external input data
        !-------------------------------------------
        if (BE%has_input) then
            if (BE%inputs%has_active_dependencies .or. BE%inputs%has_active_sources .or. &
                BE%inputs%has_active_relaxations) then
                call BE%inputs%tick(model_time_int)
                call BE%inputs%update(model_time_int)
            end if
        end if

        ! Repair state, if needed, to let FABM restore all state variables within their registered bounds.
        call check_and_repair_state(BE)    
        
        !----------------------------------------------------
        ! Recover benthic-faunal activity
        !----------------------------------------------------
        if (BE%params%sediments_enabled) then
            if (BE%SED%faunal_activity < 1.0_rk) then
                call recover_faunal_activity(BE%SED, dt_main)
            end if
        end if

        !----------------------------------------------------
        ! Compute molecular diffusivities per tracer (sediments only)
        !--------------------------------------------------
        if (BE%params%sediments_enabled) then
            ! Bottom environmental scalars  
            Tbot = BE%BS%temp(kwb)             ! bottom-water temperature [C]
            Sbot = BE%BS%sal(kwb)              ! bottom-water salinity [psu]
            Pbot = BE%BS%pres(kwb) * 0.1_rk    ! bottom-water pressure [bar] for viscosity calculation: dbar -> bar
            nu_kin = BE%SED%bottom_kin_visc

            D0_max = 0._rk
            do ivar=1, nint
                if (BE%tracer_info(ivar)%is_solute .and. .not. BE%tracer_info(ivar)%disable_transport) then
                    ! Free-solution molecular diffusivity at in-situ conditions
                    D0 = molecular_diffusivity(BE%tracer_info(ivar), Tbot, Sbot, Pbot)   ! [m2/s]
                    BE%SED%diff_sed0(ivar) = D0
                    ! Maximum diffusivity from tracers (to compute substeps for stability)
                    D0_max = max(D0_max, D0)
                end if
            end do
            if (D0_max <= 0._rk) D0_max = 1.0e-9_rk   ! typical molecular D in seawater

            ! Maximum bulk solute diffusivity at sediment interfaces.
            ! Use the largest molecular diffusivity among active solutes
            ! together with hydrodynamic dispersion to determine a safe timestep.
            do k = 0, BE%nsed
                BE%SED%diff_sed_max(k) = BE%SED%poro_w(k) * D0_max / max(BE%SED%theta2(k), 1.0e-12_rk) &
                                       + BE%SED%poro_w(k) * BE%SED%dispersion(k)
            end do

            ! Compute effective biodiffusivities for particulates
            if (BE%SED%use_bioturbation) then
                BE%SED%Db_eff_solids(0:nsed) = max(0.0_rk, (1.0_rk - BE%SED%poro_w(0:nsed)) * BE%SED%bioturb(0:nsed) * BE%SED%faunal_activity)
            else
                BE%SED%Db_eff_solids(0:nsed) = 0.0_rk
            end if
        end if


        !--------------------------------------------------------------------
        ! Transport/diffusion fields are assumed fixed over this main biological step
        !--------------------------------------------------------------------
        BE%velocity = 0.0_rk
        BE%vel_faces = 0._rk   
        call BE%model%get_vertical_movement(1,nz, BE%velocity)   ! Obtain vertical velocities from FABM

        ! Caluclate velocities at layer interfaces only for the water column
        call velocity_at_interfaces( BE%velocity(kwb:kws, :), BE%wat_grid, BE%vel_faces(kwb-1:kws, :))

        !------------------------------------------------------
        ! Compute safe time-step for subcycling transport processes
        !------------------------------------------------------
        call compute_transport_safe_dt(BE, dt_main, dt_transport_safe)
        if (BE%params%sediments_enabled) then
            if (BE%SED%params_SI%dispersion_enabled) &
                call limit_dispersion_timestep(BE, D0_max, dt_transport_safe)
        end if
        
        if (allocated(BE%relax_tendency)) BE%relax_tendency = 0.0_rk
        dt_done = 0.0_rk  ! How long of the main time step has been completed
        isub    = 0       ! Number of substep

        ! Inner loop to maintain numerical stabilty
        do while (dt_done < dt_main - 1.0e-10_rk * dt_main)

            current_time = model_time + dt_done
            dt_left = dt_main - dt_done
            isub = isub + 1

            if (isub > BE%params%max_substeps) then
                write(*,*) 'integrate_bio_fabm: exceeded max_substeps.'
                error stop
            end if

            !--------------------------------------------------------------------
            ! Prepare all fields FABM needs to compute source terms (e.g., light)
            !---------------------------------------------------------------------
            call BE%model%prepare_inputs(istep_rk + dt_done / dt_main, date%year, date%month, date%day, sec_of_day)

            !-------------------------------------------------------------
            ! Obtaining tendencies (dC/dt) and surface and bottom fluxes from FABM
            !-------------------------------------------------------------
            BE%flux_sf = 0.0_rk; BE%tendency_sf  = 0.0_rk                 ! Zeroing before receiving surface fluxes and sources
            call BE%model%get_surface_sources(BE%flux_sf, BE%tendency_sf) ! Retrieve surface fluxes and sources from FABM

            BE%flux_bt = 0.0_rk; BE%tendency_bt  = 0.0_rk                 ! Zero before receiving bottom fluxes and sources
            call BE%model%get_bottom_sources(BE%flux_bt, BE%tendency_bt)  ! Retrieve bottom fluxes and sources from FABM

            BE%tendency_int       = 0.0_rk   ! Sources from FABM (tracer units s-1).
            call BE%model%get_interior_sources(1, nz, BE%tendency_int)

            ! Include contribution of bottom and surface fluxes to tendencies at bottom and surface
            if (nint > 0) then
                do ivar = 1, nint
                    if (.not. BE%params%sediments_enabled) then
                        ! Bottom flux: positive is flux into the column, negative out of the column
                        ! Flux = mass/(Area*dt)
                        ! Concentration change due to flux = mass flux/volume = (Flux Area)/(Area dz) = Flux/dz
                        BE%tendency_int(1,ivar)  = BE%tendency_int(1,ivar)  + BE%flux_bt(ivar) / BE%grid%dz(1)
                    end if

                    ! Surface flux: positive is flux into the water, negative out of the water
                    ! Concentration change due to flux = mass flux/volume = (Flux Area)/(Area dz) = Flux/dz
                    BE%tendency_int(nz,ivar) = BE%tendency_int(nz,ivar) + BE%flux_sf(ivar) / BE%grid%dz(nz)
                end do
            end if    

            !------------------------------------------------------
            ! Include contribution of external source fluxes to interior tendencies
            !------------------------------------------------------
            ! Source values are interpreted as area fluxes: mass/(Area*time).
            if (BE%has_input .and. BE%inputs%has_active_sources) then
                do i = 1, size(BE%inputs%sources)
                    ivar = BE%inputs%sources(i)%state_index
                    k    = BE%inputs%sources(i)%k_target
                    BE%tendency_int(k,ivar) = BE%tendency_int(k,ivar) + (BE%inputs%source_values(i) / BE%grid%dz(k))
                end do
            end if

            !------------------------------------------------------
            ! Apply external events that contribute to tendencies (e.g. a tracer pulse)
            ! Obtain tendencies from external events (if any)
            !------------------------------------------------------
            BE%tendency_int_evt   = 0.0_rk       ! Zero before adding tendencies
            BE%tendency_int_total = 0.0_rk
            dt_to_next_event = dt_left
            ! Compute the time-step needed by the events so we land exactly on the time an event needs to start or end. 
            if (BE%has_events .and. EVT%any_events) then
                call EVT%compute_next_dt(current_time, dt_left, dt_to_next_event)
                call EVT%apply_tendencies(BE, current_time)
            end if

            ! Add tendencies, if any from the events
            BE%tendency_int_total = BE%tendency_int + BE%tendency_int_evt  

            !----------------------------------------------------------------
            ! Compute adaptive time-step for integrating tendencies safely
            !----------------------------------------------------------------
            call compute_reaction_safe_dt(BE, BE%tendency_int_total, BE%tendency_sf, BE%tendency_bt, dt_left, dt_reaction_safe,reaction_limiter_name)

            ! Time constraints due to reaching a known temporal boundary
            dt_boundary = min(dt_left, dt_to_next_event)

            ! Time constraints imposed by numerical stability / positivity
            dt_numerical = min(dt_transport_safe, dt_reaction_safe)

            ! Actual step
            dt_sub = min(dt_boundary, dt_numerical)
            dt_tol = 1.0e-10_rk * max(1.0_rk, dt_main)
            
            if (dt_sub < BE%params%min_dt) then
                ! Only stop if it is a numerical constraint
                if (dt_numerical < dt_boundary - dt_tol) then
                    write(*,*) 'integrate_bio_fabm: adaptive dt below min_dt.'
                    write(*,*) 'dt_sub=', dt_sub, ' min_dt=', BE%params%min_dt
                    write(*,*) 'Variable = ', trim(reaction_limiter_name)
                    write(*,*) 'dt_transport_safe=', dt_transport_safe
                    write(*,*) 'dt_reaction_safe=', dt_reaction_safe
                    write(*,*) 'dt_left=', dt_left
                    write(*,*) 'dt_to_next_event=', dt_to_next_event
                    error stop
                end if
            end if

            !-----------------------------------------------------------------------------
            ! Integrate tracers using exflicit Forward Euler
            !-----------------------------------------------------------------------------    
            ! Interior
            if (nint>0) then
                do ivar = 1, nint
                    do k = 1, nz
                        BE%BS%interior_state(k,ivar) = BE%BS%interior_state(k,ivar) + dt_sub * BE%tendency_int_total(k,ivar)
                    end do
                end do
            end if

            ! Surface
            if (nsfc>0) then
                do ivar = 1, nsfc
                    BE%BS%surface_state(ivar) = BE%BS%surface_state(ivar) + dt_sub * BE%tendency_sf(ivar)
                end do
            end if 

            ! Bottom
            if (nbtm>0) then
                do ivar = 1, nbtm
                    BE%BS%bottom_state(ivar)  = BE%BS%bottom_state(ivar)  + dt_sub * BE%tendency_bt(ivar)
                end do
            end if
            ! Repair state, if needed, to let FABM restore all state variables within their registered bounds.
            call check_and_repair_state(BE) 

            !--------------------------------------------------------------
            ! Vertical diffusivity and burial in the sediment (if enabled)
            !--------------------------------------------------------------
            if (BE%params%sediments_enabled) then
                BE%SED%swi_flux(:)        = 0.0_rk
                BE%SED%swi_flux_out(:)    = 0.0_rk
                BE%SED%bioirr_flux(:)     = 0.0_rk
                BE%SED%bioirr_flux_out(:) = 0.0_rk
                BE%SED%total_swi_flux(:)  = 0.0_rk

                !==============================================================================                       
                ! Vertical diffusivity and exchange of solutes with the water column
                !==============================================================================
                do ivar=1, nint

                    enforce_nonneg = .false.
                    swi_flux        = 0.0_rk
                    irelax          = 0
                    if (BE%has_input .and. BE%inputs%has_active_relaxations) then
                        irelax = BE%inputs%relaxation_index(ivar)
                    end if
                    if (BE%tracer_info(ivar)%disable_transport) cycle
                    ! NOTE: diffusion of solutes in sediments is done on porewater concentrations 
                    if (BE%tracer_info(ivar)%is_solute) then

                        ! Water and sediment concentrations in PHASE-specific units for the SWI exchange
                        c_w = BE%BS%interior_state(kwb, ivar)         ! bottom water [per water volume]
                        c_s = BE%BS%interior_state(kss, ivar)         ! concentration per porewater at top sed layer
                        phi_swi = BE%SED%poro_w(kswi)                 ! Porosity at the sediment-water interface

                        ! Effective porewater diffusivity at the sediment-water interface.
                        ! Molecular diffusion is corrected for tortuosity, while hydrodynamic
                        ! dispersion is added independently on the sediment side.
                        ! Porosity is accounted for separately in compute_solute_flux_swi.
                        D0 = BE%SED%diff_sed0(ivar)
                        Deff = D0 / max(BE%SED%theta2(kswi), 1.0e-12_rk) &
                             + BE%SED%dispersion(kswi)

                        ! Build sediment interface diffusivity for BULK diffusion.
                        ! Solute transport combines molecular diffusion corrected for
                        ! tortuosity and hydrodynamic porewater dispersion.
                        !
                        !    D_eff = D0/theta^2 + D_disp
                        !    F = - phi_w * D_eff * dC_pw/dz
                        !
                        ! The bulk diffusion solver requires diff_sed = phi_w * D_eff.
                        do k = 0, nsed
                            BE%SED%diff_sed(k) = BE%SED%poro_w(k) * D0 / max(BE%SED%theta2(k), 1.0e-12_rk) &
                                               + BE%SED%poro_w(k) * BE%SED%dispersion(k)
                        end do

                        ! Exchange flux between sediment and water (positive upward into water)
                        ! NOTE: swi_flux is per total horizontal area, NOT phase area.
                        call compute_solute_flux_swi(c_w=c_w, c_s=c_s, phi_swi=phi_swi, u_taub=BE%BS%u_taub, z0b=BE%BS%z0b,   &
                                                     h0b=BE%BS%h0b, Nz=BE%BS%Nz_btm, Kz=BE%BS%Kz_btm, D_sol=D0, D_eff=Deff,   &
                                                     dz_w=BE%wat_grid%dz(1), dz_sed=BE%sed_grid%dz(kss),                      &
                                                     kin_visc=nu_kin, swi_flux=swi_flux)              
                                          

                        if (swi_flux > 0._rk) then
                            !---------------------------------------------------------
                            ! Sediment is donor: applying Patankar on sediment only
                            !---------------------------------------------------------
                            swi_flux_max = (BE%SED%porewat_thickness(kss) * max(BE%BS%interior_state(kss,ivar), 0._rk)) / dt_sub ! Maximum physically possible export flux
                            swi_flux = min(swi_flux, swi_flux_max)
                            flux_into_water = swi_flux
                            flux_into_sed = -swi_flux  ! Flux out of the sediments (negative in this case)
  
                            ! Total mass of solute in the sediment column
                            M_old = sum(BE%BS%interior_state(1:nsed, ivar) * BE%SED%porewat_thickness(1:nsed))
            
                            enforce_nonneg = .true.   ! To apply a Patankar limitation 

                            ! Applying diffusion to porewater solute concentration with Neumann BC at top = -swi_flux
                            ! sediment top boundary flux INTO sediment is negative of upward flux into water
                            ! Flux at the bottom is 0 consistent with the assumption of a zero gradient with deeper sediment. 
                            call scalar_diffusion_sed(Var=BE%BS%interior_state(1:nsed, ivar), N=nsed, dt=dt_sub, &
                                                      h=BE%sed_grid%dz, phase_thickness=BE%SED%porewat_thickness, &
                                                      diff=BE%SED%diff_sed, cnpar=BE%SED%params_SI%cnpar_sed, tricoef=BE%SED%sed_trid, ierr=ierr, &
                                                      enforce_nonneg=enforce_nonneg, bc_top_type=BC_NEUMANN, bc_top_value=flux_into_sed, &
                                                      bc_bot_type=BC_NEUMANN, bc_bot_value=0.0_rk)

                            ! New mass of solute in the sediment column after mixing
                            M_new = sum(BE%BS%interior_state(1:nsed, ivar) * BE%SED%porewat_thickness(1:nsed))

                            ! Correction of the flux because it was limited by Patankar
                            swi_flux = max(0._rk, (M_old - M_new) / dt_sub)
                            tol = 1.0e-12_rk * max(1.0_rk, abs(swi_flux_max))
                            if (abs(swi_flux) < tol) swi_flux = 0._rk

                            flux_into_water = swi_flux

                            !---------------------------------------------------------
                            ! Water is receiver: no Patankar (using corrected flux)
                            !---------------------------------------------------------
                            if (irelax > 0) then
                                if (BE%inputs%relaxations(irelax)%output) then
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          enforce_nonneg=.false., bc_bot_type=BC_NEUMANN, bc_bot_value=flux_into_water, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s, &
                                                      relax_tendency=relax_step)
                                    BE%relax_tendency(:,irelax) = BE%relax_tendency(:,irelax) + relax_step*dt_sub
                                else
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          enforce_nonneg=.false., bc_bot_type=BC_NEUMANN, bc_bot_value=flux_into_water, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s)
                                end if
                            else
                                call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                      diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                      enforce_nonneg=.false., bc_bot_type=BC_NEUMANN, bc_bot_value=flux_into_water)
                            end if

                        else if (swi_flux < 0._rk) then
                            !---------------------------------------------------------
                            ! Water is donor: applying Patankar on water only
                            !---------------------------------------------------------
                            swi_flux_max = (BE%wat_grid%dz(1) * max(BE%BS%interior_state(kwb,ivar), 0._rk)) / dt_sub  ! Maximum physically possible export flux
                            swi_flux = max(swi_flux, -swi_flux_max)   ! since swi_flux is negative
                            flux_into_water = swi_flux   ! Flux out of the water (negative)
                            flux_into_sed = -swi_flux    ! Flux into sediments (positive)

                            enforce_nonneg = .true.   ! To apply a Patankar limitation 
                            swi_flux_applied = 0.0_rk

                            ! Diffusion in the water column. The realised Patankar boundary flux is returned
                            ! explicitly because relaxation can also change the water-column inventory.
                            if (irelax > 0) then
                                if (BE%inputs%relaxations(irelax)%output) then
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          enforce_nonneg=enforce_nonneg, bc_bot_type=BC_NEUMANN, bc_bot_value=flux_into_water, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s, &
                                                          bc_bot_flux_applied=swi_flux_applied, &
                                                      relax_tendency=relax_step)
                                    BE%relax_tendency(:,irelax) = BE%relax_tendency(:,irelax) + relax_step*dt_sub
                                else
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          enforce_nonneg=enforce_nonneg, bc_bot_type=BC_NEUMANN, bc_bot_value=flux_into_water, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s, &
                                                          bc_bot_flux_applied=swi_flux_applied)
                                end if
                            else
                                call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                      diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                      enforce_nonneg=enforce_nonneg, bc_bot_type=BC_NEUMANN, bc_bot_value=flux_into_water, &
                                                      bc_bot_flux_applied=swi_flux_applied)
                            end if

                            swi_flux = swi_flux_applied
                            tol = 1.0e-12_rk * max(1.0_rk, abs(swi_flux_max))
                            if (abs(swi_flux) < tol) swi_flux = 0._rk

                            flux_into_sed = -swi_flux    ! Flux into sediments (positive)

                            !---------------------------------------------------------
                            ! Sediment is receiver: no Patankar (using corrected flux)
                            !---------------------------------------------------------
                            call scalar_diffusion_sed(Var=BE%BS%interior_state(1:nsed, ivar), N=nsed, dt=dt_sub,  &
                                                      h=BE%sed_grid%dz, phase_thickness=BE%SED%porewat_thickness, &
                                                      diff=BE%SED%diff_sed, cnpar=BE%SED%params_SI%cnpar_sed, tricoef=BE%SED%sed_trid, ierr=ierr, &
                                                      enforce_nonneg=.false., bc_top_type=BC_NEUMANN, bc_top_value=flux_into_sed, &
                                                      bc_bot_type=BC_NEUMANN, bc_bot_value=0.0_rk)

                        else 
                            ! No exchange flux: just diffusing separately with zero Neumann flux
                            ! Diffusion within the sediments
                            call scalar_diffusion_sed(Var=BE%BS%interior_state(1:nsed, ivar), N=nsed, dt=dt_sub,   &
                                                      h=BE%sed_grid%dz, phase_thickness=BE%SED%porewat_thickness, &
                                                      diff=BE%SED%diff_sed, cnpar=BE%SED%params_SI%cnpar_sed, tricoef=BE%SED%sed_trid, ierr=ierr)
                            ! Diffusion within the water column
                            if (irelax > 0) then
                                if (BE%inputs%relaxations(irelax)%output) then
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s, &
                                                      relax_tendency=relax_step)
                                    BE%relax_tendency(:,irelax) = BE%relax_tendency(:,irelax) + relax_step*dt_sub
                                else
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s)
                                end if
                            else
                                call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                      diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr)
                            end if

                        end if
                        BE%SED%swi_flux(ivar) = swi_flux 
                                       
                        !-------------------------------------------------------------
                        !  Bioirrigation (only for solutes)
                        !-------------------------------------------------------------
                        ! NOTE: bioirrigation of solutes is done on porewater concentrations 
                        if (BE%SED%use_bioirrigation) then
                            call apply_bioirrigation(dt=dt_sub, nsed=nsed, ntotal=nz, alpha=BE%SED%bioirr,                               &
                                                    faunal_activity=BE%SED%faunal_activity, porewat_thickness=BE%SED%porewat_thickness,  &
                                                    dz_wat_btm=BE%wat_grid%dz(1), k_wat_btm=kwb,                                         &
                                                    concentration=BE%BS%interior_state(:, ivar), bioirr_flux=BE%SED%bioirr_flux(ivar))
                        end if
                        ! Convert sediment-water fluxes to d-1 and compute total flux.
                        BE%SED%swi_flux_out(ivar)    = BE%SED%swi_flux(ivar)    * sec_per_day                   ! Diffusive component of the SWI flux
                        BE%SED%bioirr_flux_out(ivar) = BE%SED%bioirr_flux(ivar) * sec_per_day                   ! Bioirrigation contribution to SWI fluxes
                        BE%SED%total_swi_flux(ivar)  = BE%SED%swi_flux_out(ivar) + BE%SED%bioirr_flux_out(ivar) ! Total SWI flux [conc units * m d-1]

                    end if

                    !---------------------------------------------------------
                    ! BIOTURBATION: only fpr particulate matter (solids)
                    !----------------------------------------------------------
                    if (BE%SED%use_bioturbation .and. BE%tracer_info(ivar)%is_particulate) then
                        ! NOTE: Bioturbation is modelled as a bioduiffusivity process on concentrations per solid volume
                        call scalar_diffusion_sed(Var=BE%BS%interior_state(1:nsed, ivar), N=nsed, dt=dt_sub,   &
                                                  h=BE%sed_grid%dz, phase_thickness=BE%SED%solid_thickness, &
                                                  diff=BE%SED%Db_eff_solids, cnpar=BE%SED%params_SI%cnpar_sed, tricoef=BE%SED%sed_trid, ierr=ierr)            
                    end if
                end do 

                ! Convert from phase-specific concentrations to bulk-sediment volume concentrations
                call phase_to_bulk_all(C_phase     = BE%BS%interior_state(1:kss, 1:nint), &
                                       poro        = BE%SED%poro(1:kss), &
                                       tracer_info = BE%tracer_info(1:nint), &
                                       C_bulk      = BE%SED%bulk_conc(1:kss, 1:nint))
                

                !----------------------------------------------------------
                !--- Two-way particulate exchange at the sediment-water interface
                !    Sediment concentrations are PER BULK VOLUME at this point:
                !    Cbulk=(1-porosity)*Csolid. The analytical routine conserves
                !    Cw*dz_w + Cbulk*dz_s, using the same top-layer porosity.
                !----------------------------------------------------------
                do ivar=1, nint
                    if (BE%tracer_info(ivar)%disable_transport) cycle
                    if (.not. BE%tracer_info(ivar)%is_particulate) cycle

                    vel_swi = BE%velocity(kwb, ivar)
                    if (BE%SED%params_SI%resuspension_enabled) then
                        call apply_particulate_exchange( &
                            Cw_bot          = BE%BS%interior_state(kwb, ivar), &
                            dz_w_bot        = BE%wat_grid%dz(1), &
                            vel_swi         = vel_swi, &
                            dt              = dt_sub, &
                            dz_sed_top      = BE%sed_grid%dz(kss), &
                            Cbulk_sed_top   = BE%SED%bulk_conc(kss, ivar), &
                            porosity_top    = BE%SED%poro(kss), &
                            erosion_flux    = erosion_flux, &
                            sediment_density= BE%SED%params_SI%sediment_density, &
                            dep_flux        = BE%SED%deposition_flux(ivar), &
                            resusp_flux     = BE%SED%resuspension_flux(ivar))
                    else
                        ! Preserve the original deposition algorithm when disabled.
                        call apply_particulate_deposition( &
                            Cw_bot          = BE%BS%interior_state(kwb, ivar), &
                            dz_w_bot        = BE%wat_grid%dz(1), &
                            vel_swi         = vel_swi, &
                            dt              = dt_sub, &
                            dz_sed_top      = BE%sed_grid%dz(kss), &
                            Cbulk_sed_top   = BE%SED%bulk_conc(kss, ivar), &
                            dep_flux        = BE%SED%deposition_flux(ivar))
                        BE%SED%resuspension_flux(ivar) = 0._rk
                    end if

                    ! Gross fluxes from each substep are time-integrated to
                    ! main-step mean fluxes; never overwrite with the last step.
                    BE%SED%deposition_flux_out(ivar) = BE%SED%deposition_flux_out(ivar) + &
                        BE%SED%deposition_flux(ivar) * (dt_sub / dt_main) * sec_per_day
                    BE%SED%resuspension_flux_out(ivar) = BE%SED%resuspension_flux_out(ivar) + &
                        BE%SED%resuspension_flux(ivar) * (dt_sub / dt_main) * sec_per_day
                end do

                !----------------------------------------------------------------
                !-- Burial advection in the sediments (for porewater and solids)
                !----------------------------------------------------------------
                do ivar = 1, nint
                    if (BE%tracer_info(ivar)%disable_transport) cycle
                    if (BE%tracer_info(ivar)%is_solute) then
                        ! Porewater burial
                        call apply_vertical_transport(BE%SED%bulk_conc(:, ivar),BE%sed_grid, BE%SED%vel_solutes, &                                                      
                                                      dt_sub, bottom_outflow_only=BE%SED%params_SI%bottom_outflow)
                    else
                        ! Solids burial                        
                        call apply_vertical_transport(BE%SED%bulk_conc(:, ivar), BE%sed_grid, BE%SED%vel_solids, &                                                        
                                                      dt_sub, bottom_outflow_only=BE%SED%params_SI%bottom_outflow)                      
                    end if
                end do
 
                ! Update phase-specific concentrations from bulk-concentrations
                call bulk_to_phase_all(C_bulk      = BE%SED%bulk_conc(1:kss, 1:nint), &
                                       poro        = BE%SED%poro(1:kss), &
                                       tracer_info = BE%tracer_info(1:nint), &
                                       C_phase     = BE%BS%interior_state(1:kss, 1:nint))
            end if

            !------------------------------------------------------------
            ! Apply vertical residual movement and mix tracers vertically in the water column only
            !------------------------------------------------------------
            if (nint>0) then                
                do ivar=1, nint

                    enforce_nonneg = .false.
                    irelax = 0
                    if (BE%has_input .and. BE%inputs%has_active_relaxations) then
                        irelax = BE%inputs%relaxation_index(ivar)
                    end if
                    if (.not. BE%tracer_info(ivar)%disable_transport) then

                        ! Mix internal tracers vertically due to turbulent diffusion.
                        if (.not. BE%params%sediments_enabled .or. BE%tracer_info(ivar)%is_particulate) then
                            ! If sediments are enabled, diffusion of solutes within the water column is handled above
                            if (irelax > 0) then
                                if (BE%inputs%relaxations(irelax)%output) then
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s, &
                                                      relax_tendency=relax_step)
                                    BE%relax_tendency(:,irelax) = BE%relax_tendency(:,irelax) + relax_step*dt_sub
                                else
                                    call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                          diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr, &
                                                          relax_target=BE%inputs%relaxation_targets(:,irelax), &
                                                          relax_timescale=BE%inputs%relaxations(irelax)%timescale_s)
                                end if
                            else
                                call scalar_diffusion(Var=BE%BS%interior_state(kwb:kws,ivar), N=nwat, dt=dt_sub, h=BE%wat_grid%dz, &
                                                      diff=BE%BS%vert_diff(kwb-1:kws), cnpar=BE%params%cnpar, tricoef=BE%wat_trid, ierr=ierr)
                            end if
                        end if

                        if (any(BE%vel_faces(:, ivar) /= 0._rk)) then  
                            ! Only if the tracer has vertical motion
                            ! Move tracers due to sinking or floating 
                            call apply_vertical_transport(BE%BS%interior_state(kwb:kws,ivar), BE%wat_grid,&
                                                          w_face=BE%vel_faces(kwb-1:kws,ivar), dt=dt_sub)
                        end if                       

                    end if
                end do
            end if  
            
            !------------------------------------------------------
            ! Apply instantaneous external events (e.g. trawling)
            ! or events that directly modify the state (e.g. tracer removal)
            !------------------------------------------------------
            if (BE%has_events .and. EVT%any_events) then
                call EVT%apply_direct_state_changes(BE, current_time, dt_sub)
                call EVT%apply_instantaneous(BE, current_time + dt_sub)
            end if

            !-----------------------------------------------------------------------------
            ! Repair state for interior tracers after vertical redistribution of tracers
            !----------------------------------------------------------------------------
            call check_and_repair_state(BE)
            
            !------------------------------------------------------
            ! Let FABM compute any remaining outputs (diagnostics) 
            !------------------------------------------------------
            call BE%model%finalize_outputs()

            call update_bio_diagnostics(BE) 
            
            ! Advance time
            dt_done = dt_done + dt_sub     
        end do     
        !----- End of inner loop (Adaptive substeps)

        ! Main-step average of the actually applied implicit relaxation sources.
        if (allocated(BE%relax_tendency)) BE%relax_tendency = BE%relax_tendency / dt_main

        ! Compute totals for conserved quantities if needed
        if (BE%params%output_conserved .and. BE%n_conserved > 0) then
            call BE%model%get_interior_conserved_quantities(1, nz, BE%conserved_interior)
            call BE%model%get_horizontal_conserved_quantities(BE%conserved_boundary)
            do ivar = 1, BE%n_conserved
                BE%conserved_total(ivar) = sum(BE%grid%dz(1:nz) * BE%conserved_interior(1:nz, ivar)) + BE%conserved_boundary(ivar)
            end do
        end if    
        
    end subroutine integrate_bio_fabm

    ! The internal diffusion CFL check covers interior cells. At the SWI the exchange
    ! flux is explicit even for fully implicit internal diffusion. A unit concentration
    ! difference gives the combined conductance for the fastest diffusing solute.
    subroutine limit_dispersion_timestep(BE, D0_max, dt_safe)
        type(BioEnv), intent(in) :: BE
        real(rk), intent(in) :: D0_max
        real(rk), intent(inout) :: dt_safe
        integer :: n
        real(rk) :: G, Deff, rate, explicit_fraction

        n = BE%nsed
        Deff = D0_max / max(BE%SED%theta2(n), 1.0e-12_rk) + BE%SED%dispersion(n)
        call compute_solute_flux_swi(c_w=0.0_rk, c_s=1.0_rk, phi_swi=BE%SED%poro_w(n), &
            u_taub=BE%BS%u_taub, z0b=BE%BS%z0b, h0b=BE%BS%h0b, Nz=BE%BS%Nz_btm, Kz=BE%BS%Kz_btm, &
            D_sol=D0_max, D_eff=Deff, dz_w=BE%wat_grid%dz(1), dz_sed=BE%sed_grid%dz(n), &
            kin_visc=BE%SED%bottom_kin_visc, swi_flux=G)

        ! Keep the two exchanging cells from overshooting equilibrium.
        rate = G * (1.0_rk / BE%wat_grid%dz(1) + 1.0_rk / BE%SED%porewat_thickness(n))
        explicit_fraction = 1.0_rk - BE%SED%params_SI%cnpar_sed
        if (n > 1 .and. explicit_fraction > 0.0_rk) then
            rate = rate + explicit_fraction * 2.0_rk * BE%SED%diff_sed_max(n-1) / &
                ((BE%sed_grid%dz(n) + BE%sed_grid%dz(n-1)) * BE%SED%porewat_thickness(n))
            rate = max(rate, explicit_fraction * 2.0_rk * BE%SED%diff_sed_max(1) / &
                ((BE%sed_grid%dz(1) + BE%sed_grid%dz(2)) * BE%SED%porewat_thickness(1)))
        end if
        if (rate > 0.0_rk) dt_safe = min(dt_safe, 1.0_rk / rate)
    end subroutine limit_dispersion_timestep

    !==============================================================
    ! Clears memory associated with bio_main
    !==============================================================
    subroutine end_bio_fabm(BE)
        type(BioEnv), intent(inout) :: BE

        integer :: i

        ! Report number of times that variables where repaired
        if (BE%params%repair) then
            if (BE%nrepair_int>0 .or. BE%nrepair_sfc>0 .or. BE%nrepair_btm>0) then
                write(*,*) 'Warning: FABM repaired some state variables;'
                write(*,*) '         reducing the time step may prevent this.'
            end if
            if (BE%BS%n_interior > 0) write(*,'(A,I0,A)') 'FABM repaired the interior variables ', BE%nrepair_int, ' time(s).'
            if (BE%BS%n_surface > 0)  write(*,'(A,I0,A)') 'FABM repaired the surface variables ', BE%nrepair_sfc, ' time(s).'
            if (BE%BS%n_bottom > 0)   write(*,'(A,I0,A)') 'FABM repaired the bottom variables ', BE%nrepair_btm, ' time(s).'
        end if

        ! Clear FABM model instance 
        if (associated(BE%model)) then
            call BE%model%finalize()
            nullify(BE%model)
        end if

        if(BE%params%sediments_enabled) then
            call clear_sediment_env(BE%SED)
        end if

        ! Deallocate BioState arrays
        if (allocated(BE%BS%interior_state)) deallocate(BE%BS%interior_state)
        if (allocated(BE%BS%bottom_state))   deallocate(BE%BS%bottom_state)
        if (allocated(BE%BS%surface_state))  deallocate(BE%BS%surface_state)

        if (allocated(BE%BS%temp))      deallocate(BE%BS%temp)
        if (allocated(BE%BS%sal))       deallocate(BE%BS%sal)
        if (allocated(BE%BS%rho))       deallocate(BE%BS%rho)
        if (allocated(BE%BS%pres))      deallocate(BE%BS%pres)
        if (allocated(BE%BS%swr))       deallocate(BE%BS%swr)
        if (allocated(BE%BS%par))       deallocate(BE%BS%par)
        if (allocated(BE%BS%vert_diff)) deallocate(BE%BS%vert_diff)
        if (allocated(BE%BS%atten_coeff)) deallocate(BE%BS%atten_coeff)
        if (allocated(BE%BS%porosity))  deallocate(BE%BS%porosity)
        if (allocated(BE%BS%full_dispersion)) deallocate(BE%BS%full_dispersion)
        if(allocated(BE%BS%full_bioirr)) deallocate(BE%BS%full_bioirr)
        if(allocated(BE%BS%full_biotur)) deallocate(BE%BS%full_biotur)  

        if(associated(BE%atten_ptr)) nullify(BE%atten_ptr)

        if (allocated(BE%vel_faces))   deallocate(BE%vel_faces)
        if (allocated(BE%tracer_info)) deallocate(BE%tracer_info)

        !Clean variable Metadata
        ! Interior bio variables
        if (allocated(BE%int_vars)) then
            do i = 1, size(BE%int_vars)
                nullify(BE%int_vars(i)%data_0d)
                nullify(BE%int_vars(i)%data_1d)
            end do
            deallocate(BE%int_vars)
        end if

        ! Surface bio variables
        if (allocated(BE%sfc_vars)) then
            do i = 1, size(BE%sfc_vars)
                nullify(BE%sfc_vars(i)%data_0d)
                nullify(BE%sfc_vars(i)%data_1d)
            end do
            deallocate(BE%sfc_vars)
        end if

        ! Bottom bio variables
        if (allocated(BE%btm_vars)) then
            do i = 1, size(BE%btm_vars)
                nullify(BE%btm_vars(i)%data_0d)
                nullify(BE%btm_vars(i)%data_1d)
            end do
            deallocate(BE%btm_vars)
        end if      
        
        ! Diagnostics interior and horizontal
        if (allocated(BE%diag_int))       deallocate(BE%diag_int)
        if (allocated(BE%diag_int_index)) deallocate(BE%diag_int_index)
        if (allocated(BE%diag_hz))        deallocate(BE%diag_hz)
        if (allocated(BE%diag_hz_index))  deallocate(BE%diag_hz_index)
        ! Clearing metadata for interior diagnostics
        if (allocated(BE%diag_int_vars)) then
            do i = 1, size(BE%diag_int_vars)
                nullify(BE%diag_int_vars(i)%data_0d)
                nullify(BE%diag_int_vars(i)%data_1d)
            end do
            deallocate(BE%diag_int_vars)
        end if
        ! Clearing metadata for horizontale diagnostics
        if (allocated(BE%diag_hz_vars)) then
            do i = 1, size(BE%diag_hz_vars)
                nullify(BE%diag_hz_vars(i)%data_0d)
                nullify(BE%diag_hz_vars(i)%data_1d)
            end do
            deallocate(BE%diag_hz_vars)
        end if

        BE%n_diag_int = 0
        BE%n_diag_hz  = 0

        ! Deallocate arrays for conserved quantities
        if (allocated(BE%conserved_interior)) deallocate(BE%conserved_interior)
        if (allocated(BE%conserved_boundary)) deallocate(BE%conserved_boundary)
        if (allocated(BE%conserved_total))    deallocate(BE%conserved_total)

        if (allocated(BE%conserved_vars)) then
            do i = 1, size(BE%conserved_vars)
                nullify(BE%conserved_vars(i)%data_0d)
                nullify(BE%conserved_vars(i)%data_1d)
            end do
            deallocate(BE%conserved_vars)
        end if
        BE%n_conserved = 0

        if (allocated(BE%env_int_vars)) then
            do i = 1, size(BE%env_int_vars)
                nullify(BE%env_int_vars(i)%data_0d)
                nullify(BE%env_int_vars(i)%data_1d)
            end do
            deallocate(BE%env_int_vars)
        end if

        if (allocated(BE%dif_swiflux_vars)) then
            do i = 1, size(BE%dif_swiflux_vars)
                nullify(BE%dif_swiflux_vars(i)%data_0d)
                nullify(BE%dif_swiflux_vars(i)%data_1d)
            end do
            deallocate(BE%dif_swiflux_vars)
        end if

        if (allocated(BE%tot_swiflux_vars)) then
            do i = 1, size(BE%tot_swiflux_vars)
                nullify(BE%tot_swiflux_vars(i)%data_0d)
                nullify(BE%tot_swiflux_vars(i)%data_1d)
            end do
            deallocate(BE%tot_swiflux_vars)
        end if

        if (allocated(BE%bio_swiflux_vars)) then
            do i = 1, size(BE%bio_swiflux_vars)
                nullify(BE%bio_swiflux_vars(i)%data_0d)
                nullify(BE%bio_swiflux_vars(i)%data_1d)
            end do
            deallocate(BE%bio_swiflux_vars)
        end if

        if (allocated(BE%deposition_flux_vars)) then
            do i = 1, size(BE%deposition_flux_vars)
                nullify(BE%deposition_flux_vars(i)%data_0d)
                nullify(BE%deposition_flux_vars(i)%data_1d)
            end do
            deallocate(BE%deposition_flux_vars)
        end if
        if (allocated(BE%relax_vars)) then
            do i = 1, size(BE%relax_vars)
                nullify(BE%relax_vars(i)%data_0d)
                nullify(BE%relax_vars(i)%data_1d)
            end do
            deallocate(BE%relax_vars)
        end if
        if (allocated(BE%resuspension_flux_vars)) then
            do i = 1, size(BE%resuspension_flux_vars)
                nullify(BE%resuspension_flux_vars(i)%data_0d)
                nullify(BE%resuspension_flux_vars(i)%data_1d)
            end do
            deallocate(BE%resuspension_flux_vars)
        end if

        ! Deallocate BioEnv working arrays
        if (allocated(BE%relax_tendency))     deallocate(BE%relax_tendency)
        if (allocated(BE%velocity))           deallocate(BE%velocity)
        if (allocated(BE%tendency_int))       deallocate(BE%tendency_int)
        if (allocated(BE%tendency_int_evt))   deallocate(BE%tendency_int_evt)
        if (allocated(BE%tendency_int_total)) deallocate(BE%tendency_int_total)
        if (allocated(BE%tendency_sf))        deallocate(BE%tendency_sf)
        if (allocated(BE%tendency_bt))        deallocate(BE%tendency_bt)
        if (allocated(BE%flux_sf))            deallocate(BE%flux_sf)
        if (allocated(BE%flux_bt))            deallocate(BE%flux_bt)

        if (allocated(BE%SED%swi_flux))        deallocate(BE%SED%swi_flux)
        if (allocated(BE%SED%swi_flux_out))    deallocate(BE%SED%swi_flux_out)
        if (allocated(BE%SED%bioirr_flux))     deallocate(BE%SED%bioirr_flux)
        if (allocated(BE%SED%bioirr_flux_out)) deallocate(BE%SED%bioirr_flux_out)
        if (allocated(BE%SED%total_swi_flux))  deallocate(BE%SED%total_swi_flux)
        if (allocated(BE%SED%deposition_flux))     deallocate(BE%SED%deposition_flux)
        if (allocated(BE%SED%deposition_flux_out)) deallocate(BE%SED%deposition_flux_out)
        if (allocated(BE%SED%resuspension_flux)) deallocate(BE%SED%resuspension_flux)
        if (allocated(BE%SED%resuspension_flux_out)) deallocate(BE%SED%resuspension_flux_out)
        BE%SED%natural_erosion_flux_out = 0._rk

        ! Clear Tridiagonal workspace 
        call clear_tridiag(BE%wat_trid)

        ! Reset counters and flags
        BE%BS%n_interior = 0
        BE%BS%n_surface  = 0
        BE%BS%n_bottom   = 0
        BE%BS%n_total    = 0

        BE%need_temp    = .false.
        BE%need_salt    = .false.
        BE%need_rho     = .false.
        BE%need_pres    = .false.
        BE%need_par     = .false.
        BE%need_swr     = .false.
        BE%need_windspd = .false.
        BE%need_slp     = .false.
        BE%need_par_sfc = .false.
        BE%need_swr_sfc = .false.
        BE%need_stressb = .false. 

        BE%is_init = .false.
    end subroutine end_bio_fabm



    !============== INTERNAL HELPERS ===============================

    ! Communicates environmental data to FABM
    subroutine update_environment_data(PS, FS, BE)
        type(PhysicsState),    intent(in)    :: PS
        type(ForcingSnapshot), intent(in)    :: FS
        type(BioEnv),          intent(inout) :: BE

        integer :: nz, nwat, nsed
        integer :: kwb, kws
        real(rk) :: Tbot, Sbot, Rhobot, Pbot, nu_bottom

        real(rk), parameter :: sec_per_yr = 365.25_rk * 86400.0_rk
        real(rk), parameter :: m2s_to_cm2yr = 1.0e4_rk * sec_per_yr

        nz   = BE%grid%nz
        nsed = BE%nsed
        nwat = BE%nwat

        kwb  = BE%k_wat_btm   ! = nsed + 1 when sediments are enabled
        kws  = BE%k_wat_sfc

        ! ---- Fill water part from physics
        if (BE%need_temp) BE%BS%temp(kwb:kws) = PS%temp(1:nwat)
        if (BE%need_salt) BE%BS%sal (kwb:kws) = PS%sal(1:nwat)
        if (BE%need_rho)  BE%BS%rho (kwb:kws) = PS%rho(1:nwat)

        ! ---- Sediments: repeating deepest water value
        if (BE%params%sediments_enabled .and. nsed > 0) then
            if (BE%need_temp) then
                Tbot = BE%BS%temp(kwb)
                BE%BS%temp(1:nsed) = Tbot
            end if
            if (BE%need_salt) then
                Sbot = BE%BS%sal(kwb)
                BE%BS%sal(1:nsed) = Sbot
            end if
            if (BE%need_rho) then
                Rhobot = BE%BS%rho(kwb)
                BE%BS%rho(1:nsed) = Rhobot
            end if
        end if

        ! ---- Vertical diffusivity at layer interfaces
        if (BE%params%sediments_enabled .and. nsed > 0) then
            BE%BS%vert_diff(0:nsed-1)      = 0.0_rk                      ! sediment interfaces Kz is zero in the sediments
            BE%BS%vert_diff(nsed:nz)     = PS%Kz(0:nwat) + mol_diff      ! Vertical eddy diffusivity
        else
            BE%BS%vert_diff(0:nz)        = PS%Kz(0:nwat) + mol_diff
        end if

        ! ---- Surface forcing scalars
        BE%BS%short_rad = FS%short_rad
        BE%BS%wind_spd  = PS%wind_speed
        BE%BS%slp       = FS%slp * 100.0_rk   ! Converting from hPa to Pa
        BE%BS%stressb   = PS%stressb
        BE%BS%par_sfc   = PS%par_sfc

        ! Bottom scalars
        BE%BS%u_taub  = PS%u_taub
        BE%BS%z0b     = PS%z0b
        BE%BS%Nz_btm  = PS%Nz(1)  ! Momentum viscosity just above the sediment-water interface
        BE%BS%Kz_btm  = PS%Kz(1)  ! Eddy diffusivity just above the sediment-water interface


        ! ---- Pressure: compute on water only, then keep constant in sediments
        if (BE%need_pres) then
            ! compute water-only pressure into the water domain
            call compute_pressure(BE%wat_grid%dz, BE%BS%rho(kwb:kws), BE%BS%pres(kwb:kws))   ! [dbar]
            if (BE%params%sediments_enabled) then
                Pbot = BE%BS%pres(kwb)
                BE%BS%pres(1:nsed) = Pbot   ! Copy bottom-water pressure in sediment layers
            end if
        end if

        ! Update once for the initial output and once per main step, before transport subcycling.
        if (BE%params%sediments_enabled .and. nsed > 0) then
            nu_bottom = viscosity(BE%BS%temp(kwb), BE%BS%sal(kwb), &
                BE%BS%pres(kwb)*0.1_rk) * 1.0e-3_rk / BE%BS%rho(kwb)
            BE%SED%bottom_kin_visc = nu_bottom
            call update_hydrodynamic_dispersion(BE%SED, BE%BS%u_taub, nu_bottom)
            if (allocated(BE%BS%full_dispersion)) then
                BE%BS%full_dispersion(0:nsed) = BE%SED%dispersion * (1.0e4_rk * sec_per_day)
            end if
        end if

        ! ---- SWR/PAR: provided by physics (water), zero in sediments
        if (BE%need_swr) then
            BE%BS%swr(kwb:kws) = PS%swr(1:nwat)
            if (BE%params%sediments_enabled) BE%BS%swr(1:nsed) = 0.0_rk
        end if

        if (BE%need_par) then
            BE%BS%par(kwb:kws) = PS%par(1:nwat)
            if (BE%params%sediments_enabled) BE%BS%par(1:nsed) = 0.0_rk
        end if

        ! Extending bioturbation and bioirrigation arrays when they're dynamic for output
        if (BE%params%sediments_enabled) then
            ! Bioirrigation on full column (centres)
            if (allocated(BE%BS%full_bioirr) .and. BE%SED%output_bioirr_dynamic) then
                BE%BS%full_bioirr = get_nan_rk()
                BE%BS%full_bioirr(1:nsed) = BE%SED%bioirr(1:nsed) * BE%SED%faunal_activity * sec_per_yr
            end if

            ! Bioturbation on full column
            if (allocated(BE%BS%full_biotur) .and. BE%SED%output_bioturb_dynamic) then
                BE%BS%full_biotur = get_nan_rk()
                BE%BS%full_biotur(0:nsed) = BE%SED%bioturb(0:nsed) * BE%SED%faunal_activity * m2s_to_cm2yr
            end if
        end if

    end subroutine update_environment_data


    subroutine check_and_repair_state(BE)
        type(BioEnv), intent(inout) :: BE

        integer  :: k, ivar
        real(rk) :: cmin, cmax, eps_bound, tol
        logical  :: repair

        repair = BE%params%repair

        ! Small tolerance for roundoff-level boundary excursions.
        eps_bound = 100.0_rk * epsilon(1.0_rk)

        !---------------------------------------------------------------
        ! Return tiny roundoff-level excursions back to valid FABM intervals
        ! before asking FABM to validate/repair the state.
        !---------------------------------------------------------------

        ! Interior state variables
        if (BE%BS%n_interior > 0) then
            do ivar = 1, BE%BS%n_interior
                cmin = BE%model%interior_state_variables(ivar)%minimum
                cmax = BE%model%interior_state_variables(ivar)%maximum

                do k = 1, BE%grid%nz
                    tol = eps_bound * max(1.0_rk, abs(cmin))
                    if (BE%BS%interior_state(k,ivar) < cmin .and. &
                        BE%BS%interior_state(k,ivar) >= cmin - tol) then
                        BE%BS%interior_state(k,ivar) = cmin
                    end if

                    tol = eps_bound * max(1.0_rk, abs(cmax))
                    if (BE%BS%interior_state(k,ivar) > cmax .and. &
                        BE%BS%interior_state(k,ivar) <= cmax + tol) then
                        BE%BS%interior_state(k,ivar) = cmax
                    end if
                end do
            end do
        end if

        ! Surface state variables
        if (BE%BS%n_surface > 0) then
            do ivar = 1, BE%BS%n_surface
                cmin = BE%model%surface_state_variables(ivar)%minimum
                cmax = BE%model%surface_state_variables(ivar)%maximum

                tol = eps_bound * max(1.0_rk, abs(cmin))
                if (BE%BS%surface_state(ivar) < cmin .and. &
                    BE%BS%surface_state(ivar) >= cmin - tol) then
                    BE%BS%surface_state(ivar) = cmin
                end if

                tol = eps_bound * max(1.0_rk, abs(cmax))
                if (BE%BS%surface_state(ivar) > cmax .and. &
                    BE%BS%surface_state(ivar) <= cmax + tol) then
                    BE%BS%surface_state(ivar) = cmax
                end if
            end do
        end if

        ! Bottom state variables
        if (BE%BS%n_bottom > 0) then
            do ivar = 1, BE%BS%n_bottom
                cmin = BE%model%bottom_state_variables(ivar)%minimum
                cmax = BE%model%bottom_state_variables(ivar)%maximum

                tol = eps_bound * max(1.0_rk, abs(cmin))
                if (BE%BS%bottom_state(ivar) < cmin .and. &
                    BE%BS%bottom_state(ivar) >= cmin - tol) then
                    BE%BS%bottom_state(ivar) = cmin
                end if

                tol = eps_bound * max(1.0_rk, abs(cmax))
                if (BE%BS%bottom_state(ivar) > cmax .and. &
                    BE%BS%bottom_state(ivar) <= cmax + tol) then
                    BE%BS%bottom_state(ivar) = cmax
                end if
            end do
        end if

        ! Repair state, if needed, to let FABM restore all state variables within their registered bounds.
        if (BE%BS%n_interior > 0) then
            call BE%model%check_interior_state(1, BE%grid%nz, repair, BE%valid_int)
            if (.not. BE%valid_int .and. repair) BE%nrepair_int = BE%nrepair_int + 1
        end if

        if (BE%BS%n_surface > 0) then
            call BE%model%check_surface_state(repair, BE%valid_sfc)
            if (.not. BE%valid_sfc .and. repair) BE%nrepair_sfc = BE%nrepair_sfc + 1
        end if

        if (BE%BS%n_bottom > 0) then
            call BE%model%check_bottom_state(repair, BE%valid_btm)
            if (.not. BE%valid_btm .and. repair) BE%nrepair_btm = BE%nrepair_btm + 1
        end if 

        if (.not. (BE%valid_int .and. BE%valid_sfc .and. BE%valid_btm) .and. .not. repair) then            
            write(*,*) 'ERROR in integrate_bio_fabm: invalid biogeochemical state detected.'
            write(*,*) '      Try reducing the main time-step and/or the minimum substep (min_timestep).'
            stop 1
        end if  
    end subroutine check_and_repair_state

    subroutine update_bio_diagnostics(BE)
        type(BioEnv), intent(inout) :: BE

        integer :: j, idx

        ! Interior diagnostics 
        if (BE%n_diag_int > 0) then
            do j = 1, BE%n_diag_int
                idx   = BE%diag_int_index(j)    ! FABM index
                BE%diag_int(:, j) = BE%model%get_interior_diagnostic_data(idx)
            end do
        end if

        ! Horizontal diagnostics 
        if (BE%n_diag_hz > 0) then
            do j = 1, BE%n_diag_hz
                idx   = BE%diag_hz_index(j)
                BE%diag_hz(j) = BE%model%get_horizontal_diagnostic_data(idx)
            end do
        end if

        ! Store bioattenuation coefficients in the state-array
        if (BE%params%sediments_enabled .and. BE%nsed > 0) then
            BE%BS%atten_coeff(1:BE%nsed) = 0.0_rk
        end if
        BE%BS%atten_coeff(BE%k_wat_btm:BE%k_wat_sfc) = BE%atten_ptr(BE%k_wat_btm:BE%k_wat_sfc)
    end subroutine update_bio_diagnostics

    ! Allocate arrays for Variables Metadata if not allocated 
    ! Ensure optional arrays are at least allocated with size 0 (important for output)
    subroutine allocate_metadata_arrays(BE)
        type(BioEnv), intent(inout) :: BE

        if (.not. allocated(BE%int_vars))         allocate(BE%int_vars(0))
        if (.not. allocated(BE%btm_vars))         allocate(BE%btm_vars(0))
        if (.not. allocated(BE%sfc_vars))         allocate(BE%sfc_vars(0))
        if (.not. allocated(BE%diag_int_vars))    allocate(BE%diag_int_vars(0))
        if (.not. allocated(BE%diag_hz_vars))     allocate(BE%diag_hz_vars(0))
        if (.not. allocated(BE%conserved_vars))   allocate(BE%conserved_vars(0))
        if (.not. allocated(BE%relax_vars))       allocate(BE%relax_vars(0))
        if (.not. allocated(BE%env_int_vars))     allocate(BE%env_int_vars(0))
        if (.not. allocated(BE%tot_swiflux_vars)) allocate(BE%tot_swiflux_vars(0))
        if (.not. allocated(BE%bio_swiflux_vars)) allocate(BE%bio_swiflux_vars(0))
        if (.not. allocated(BE%dif_swiflux_vars)) allocate(BE%dif_swiflux_vars(0))
        if (.not. allocated(BE%deposition_flux_vars)) allocate(BE%deposition_flux_vars(0))
        if (.not. allocated(BE%resuspension_flux_vars)) allocate(BE%resuspension_flux_vars(0))
    end subroutine allocate_metadata_arrays

end module bio_main
