!> ########################################################################################### 
!> \file ufs_mpas_subdriver.F90
!> UFSATM subdriver for MPAS dynamical core.
!>
!> Overview:
!> Initialization is broken down into two phases, with ufs_mpas_define_scalars() called in
!> between:
!> ufs_mpas_init          :  Initialize MPAS framework, Read in namelist, Read static data.
!> ufs_mpas_atm_core_init :  Complete MPAS initialization
!>
!> Forward integration of the dycore is handled in ufs_mpas_run. The current forecast time,
!> forecast interval, and MPAS dycore time step are used to integrate the model forward in
!> time. Afterwards, atm_compute_output_diagnostics() is called to compute fields needed by
!> the Physics.
!>
!> ###########################################################################################
module ufs_mpas_subdriver
  use mpi_f08
  use mpas_kind_types,    only : StrKIND, rkind
  use mpas_derived_types, only : MPAS_LOG_ERR, MPAS_LOG_CRIT
  use mpas_log,           only : mpas_log_write
  use module_mpas_config, only : pioid_ic, pioid_invariant, pioid_restart, oro_filename
  use module_mpas_config, only : warm_start, restart_run
  use module_mpas_config, only : fcst_mpi_comm
  use module_mpas_config, only : zref, zref_edge, sphere_radius, pref, pref_edge
  use module_mpas_config, only : maxNCells, maxEdges, nVertLevels
  use module_mpas_config, only : nCellsGlobal, nEdgesGlobal, nVerticesGlobal
  use module_mpas_config, only : nEdgesSolve, nVerticesSolve, nVertLevelsSolve
  use module_mpas_config, only : dt_atmos, n_atmos
  use module_mpas_config, only : latCellGlobal, lonCellGlobal, areaCellGlobal
  use module_mpas_config, only : nml_filename, nml_funit
  use module_mpas_config, only : mpas_output_times, mpas_restart_times, mpas_mpasout_times
  use module_mpas_config, only : out_file_index, restart_file_index, mpasout_file_index
  use module_mpas_config, only : pio_subsystem_ic, pioid_oro
  use ufs_mpas_tools
  use ufs_mpas_io_mod
  use ufs_mpas_io,        only : ufs_mpas_read_warm_start, ufs_mpas_read_restart
  use ufs_mpas_boundaries
  use ufs_mpas_constituents

  implicit none

  private

  public :: ufs_mpas_init
  public :: ufs_mpas_run
  public :: ufs_mpas_write_streams
  public :: ufs_mpas_mpasout_due
  public :: ufs_mpas_history_due
  public :: ufs_mpas_restart_due

  logical :: init_lbc    = .true.

contains

  !> #########################################################################################
  !> Procedure to initialize UWM with MPAS dynamical core.
  !>
  !> Follows mpas_init() in MPAS-Model/src/driver/mpas_subdriver.F
  !>
  !> #########################################################################################
  subroutine ufs_mpas_init(me, master, mpicomm, nconst, nwat, time_start, time_end,          &
                           total_time, calendar, logUnits, mpas_from_ufs_cnst,               &
                           ufs_from_mpas_cnst, debug, nlevs, dt_dycore)
    ! MPAS
    use mpas_pool_routines,         only : mpas_pool_add_config, mpas_pool_get_subpool
    use mpas_pool_routines,         only : mpas_pool_add_dimension, mpas_pool_get_field
    use mpas_pool_routines,         only : mpas_pool_get_array, mpas_pool_get_config
    use mpas_framework,             only : mpas_framework_init_phase1, mpas_framework_init_phase2
    use mpas_domain_routines,       only : mpas_allocate_domain, mpas_pool_get_dimension
    use mpas_bootstrapping,         only : mpas_bootstrap_framework_phase1
    use mpas_bootstrapping,         only : mpas_bootstrap_framework_phase2
    use mpas_stream_inquiry,        only : mpas_stream_inquiry_new_streaminfo
    use mpas_derived_types,         only : mpas_pool_type, mpas_IO_NETCDF
    use mpas_derived_types,         only : MPAS_STREAM_MGR_NOERR
    use mpas_kind_types,            only : StrKIND, RKIND
    use atm_core_interface,         only : atm_setup_core, atm_setup_domain
    use mpas_constants,             only : mpas_constants_compute_derived, pi => pii
    use mpas_attlist,               only : mpas_add_att
    use mpas_rbf_interpolation,     only : mpas_rbf_interp_initialize
    use mpas_vector_reconstruction, only : mpas_init_reconstruct
    use mpas_timekeeping,           only : mpas_NOW
    ! PIO
    use pio,                        only : pio_global, pio_get_att, pio_closefile, file_desc_t
    ! Arguments
    integer,          intent(in   ) :: me, master
    type(MPI_Comm),   intent(in   ) :: mpicomm
    integer,          intent(in   ) :: nconst
    integer,          intent(in   ) :: nwat
    integer,          intent(in   ) :: time_start(6), time_end(6), logUnits(2)
    integer,          intent(in   ) :: total_time
    character(17),    intent(in   ) :: calendar
    integer, pointer, intent(in   ) :: mpas_from_ufs_cnst(:), ufs_from_mpas_cnst(:)
    logical,          intent(in   ) :: debug
    integer,          intent(  out) :: nlevs, dt_dycore
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_subdriver::ufs_mpas_init'
    integer :: ndate1, ndate2, tod, ierr
    type (mpas_pool_type), pointer :: state, mesh, lbc
    integer, pointer :: num_scalars
    logical, pointer :: config_apply_lbcs
    logical :: file_exists
    !> File with the mesh and the static fields: ic_filename (init.nc) for a cold start,
    !> invariant_filename for a warm start (an mpasout file has neither).
    type(file_desc_t), pointer :: pioid_static

    ! Setup MPAS infrastructure
    allocate(corelist, stat=ierr)
    !if ( ierr /= 0 ) call mpas_log_write(subname // " failed to allocate corelist array", messageType=MPAS_LOG_CRIT)
    nullify(corelist % next)

    allocate(corelist % domainlist, stat=ierr)
    !if ( ierr /= 0 ) call mpas_log_write(subname // " failed to allocate corelist%domainlist%next", messageType=MPAS_LOG_CRIT)
    nullify(corelist % domainlist % next)

    domain_ptr => corelist % domainlist
    domain_ptr % core => corelist

    call mpas_allocate_domain(domain_ptr)
    domain_ptr % domainID = 0

    !
    ! Initialize MPAS infrastructure (phase 1)
    !
    call mpas_framework_init_phase1(domain_ptr % dminfo, external_comm=fcst_mpi_comm)

    call atm_setup_core(corelist)
    call atm_setup_domain(domain_ptr)

    ! Set up the log manager as early as possible so we can use it for any errors/messages
    ! during subsequent init steps.  We need:
    ! 1) domain_ptr to be allocated,
    ! 2) dmpar_init complete to access dminfo,
    ! 3) *_setup_core to assign the setup_log function pointer
    domain_ptr % core % git_version = 'unknown'
    domain_ptr % core % build_target = 'N/A'
    !ierr = domain_ptr % core % setup_log(domain_ptr % logInfo, domain_ptr, unitNumbers=logUnits)
    if (me == master) then
       ierr = domain_ptr % core % setup_log(domain_ptr % logInfo, domain_ptr, unitNumbers=logUnits)
    else
       ierr = domain_ptr % core % setup_log(domain_ptr % logInfo, domain_ptr)
    end if
    if ( ierr /= 0 ) then
       call mpas_log_write(subname // " Log setup failed for MPAS-A dycore", messageType=MPAS_LOG_CRIT)
    end if

    !
    ! Read MPAS namelist.
    !
    INQUIRE(FILE='input.nml', EXIST=file_exists)
    if (file_exists) then
       call read_mpas_namelist('input.nml', domain_ptr % configs, mpicomm, master, me)
    else
       call mpas_log_write(subname // " Cannot find MPAS namelist file, input.nml", messageType=MPAS_LOG_CRIT)
    end if

    ! Set forecast start time (config_start_time)
    ndate1 = time_start(1)*10000 + time_start(2)*100 + time_start(3)
    tod    = time_start(4)*3600  + time_start(5)*60  + time_start(6)
    call mpas_pool_add_config(domain_ptr % configs, 'config_start_time', date2yyyymmdd(ndate1)//'_'//sec2hms(tod))
    call mpas_log_write('config_start_time = '//date2yyyymmdd(ndate1)//'_'//sec2hms(tod))

    ! Set forecast end time (config_stop_time)
    ndate2 = time_end(1)*10000   + time_end(2)*100   + time_end(3)
    tod	   = time_end(4)*3600    + time_end(5)*60    + time_end(6)
    call mpas_pool_add_config(domain_ptr % configs, 'config_stop_time', date2yyyymmdd(ndate2)//'_'//sec2hms(tod))
    call mpas_log_write('config_stop_time  = '//date2yyyymmdd(ndate2)//'_'//sec2hms(tod))

    ! Set forecaste run time (config_run_duration)
    tod = max(ndate2 - ndate1 - 1,0)
    call mpas_pool_add_config(domain_ptr % configs, 'config_run_duration', trim(int2str(tod))//'_'//sec2hms(total_time))
    call mpas_log_write('config_run_duration = '//trim(int2str(tod))//'_'//sec2hms(total_time))

    ! Set other MPAS required configuration information.
    call mpas_pool_add_config(domain_ptr % configs, 'config_restart_timestamp_name',  'restart_timestamp')
    call mpas_pool_add_config(domain_ptr % configs, 'config_IAU_option',              'off')
    call mpas_pool_add_config(domain_ptr % configs, 'config_do_DAcycling',            warm_start)
    call mpas_pool_add_config(domain_ptr % configs, 'config_halo_exch_method',        'mpas_halo')
    call mpas_pool_add_config(domain_ptr % configs, 'config_gpu_aware_mpi',           .false.)
    call mpas_pool_add_config(domain_ptr % configs, 'config_mix_scalars',             .false.)
    call mpas_pool_add_config(domain_ptr % configs, 'config_les_model',               'none')
    call mpas_pool_add_config(domain_ptr % configs, 'config_les_surface',             'none')
    call mpas_pool_add_config(domain_ptr % configs, 'config_surface_heat_flux',       0.)
    call mpas_pool_add_config(domain_ptr % configs, 'config_surface_moisture_flux',   0.)
    call mpas_pool_add_config(domain_ptr % configs, 'config_surface_drag_coefficient',0.)

    !
    ! Initialize MPAS infrastructure (phase 2)
    !
    call mpas_framework_init_phase2(domain_ptr, io_system=pio_subsystem_ic, calendar = trim(calendar))

    !
    ! Before defining packages, initialize the stream inquiry instance for the domain
    !
    domain_ptr % streamInfo => mpas_stream_inquiry_new_streaminfo()
    if (.not. associated(domain_ptr % streamInfo)) then
       call mpas_log_write(subname // " Failed to instantiate streamInfo object for "// &
                           trim(domain_ptr % core % coreName), messageType=MPAS_LOG_CRIT)
    end if

    ierr = domain_ptr % core % define_packages(domain_ptr % packages)
    if (ierr /= 0) then
       call mpas_log_write(subname // " Package definition failed for "// &
                           trim(domain_ptr % core % coreName), messageType=MPAS_LOG_CRIT)
    end if

    ierr = domain_ptr % core % setup_packages(domain_ptr % configs,  domain_ptr % streamInfo,       &
                                              domain_ptr % packages, domain_ptr % iocontext)
    if (ierr /= 0) then
       call mpas_log_write(subname // " Package setup failed for "// &
            trim(domain_ptr % core % coreName), messageType=MPAS_LOG_CRIT)
    end if

    ierr = domain_ptr % core % setup_decompositions(domain_ptr % decompositions)
    if (ierr /= 0) then
       call mpas_log_write(subname // " Decomposition setup failed for "// &
            trim(domain_ptr % core % coreName), messageType=MPAS_LOG_CRIT)
    end if

    ierr = domain_ptr % core % setup_clock(domain_ptr % clock, domain_ptr % configs)
    if (ierr /= 0) then
       call mpas_log_write(subname // " Clock setup failed for "// &
            trim(domain_ptr % core % coreName), messageType=MPAS_LOG_CRIT)
    end if

    ! Adding a config named 'cam_pcnst' with the number of constituents will indicate to
    ! MPAS-A setup code that it is operating as a UFS dycore, and that it is necessary to
    ! allocate scalars separately from other Registry-defined fields
    call mpas_pool_add_config(domain_ptr % configs, 'cam_pcnst', nconst)

    if (warm_start) then
       pioid_static => pioid_invariant
    else
       pioid_static => pioid_ic
    end if

    ! Call MPAS framework bootstrap (phase 1)
    call mpas_bootstrap_framework_phase1(domain_ptr, "external mesh file", mpas_IO_NETCDF, pio_file_desc=pioid_static)

    !
    ! Finalize the setup of blocks and fields
    !
    call mpas_bootstrap_framework_phase2(domain_ptr, pio_file_desc=pioid_static)

    !
    ! END OF MPAS-Model/src/driver/mpas_subdriver.F:mpas_init()
    !

    ! Add num_scalars from "state" pool to "dimensions".
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
    call mpas_pool_get_dimension(state, 'num_scalars', num_scalars)
    call mpas_pool_add_dimension(domain_ptr % blocklist % dimensions, 'num_scalars', num_scalars)

    !
    ! Setup scalars for State pool and scalars for Tend pool
    call ufs_mpas_define_scalars(mpas_from_ufs_cnst, ufs_from_mpas_cnst, ierr)
    if (ierr /= 0) then
       call mpas_log_write(subname // " Set-up of constituents for MPAS-A dycore failed.", messageType=MPAS_LOG_CRIT)
    end if

    !
    ! Setup scalars for LBC pool and scalars_tend for LBC pool.
    !
    call mpas_pool_get_config( domain_ptr % blocklist % configs, 'config_apply_lbcs', config_apply_lbcs)
    if (config_apply_lbcs) then
       call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'lbc', lbc)
       call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'num_scalars', num_scalars)
       call mpas_pool_add_dimension(lbc, 'num_scalars', num_scalars)
       call mpas_pool_add_dimension(lbc, 'moist_start', 1)
       call mpas_pool_add_dimension(lbc, 'moist_end', nwat)
       call mpas_pool_add_dimension(lbc, 'index_qv', 1)
       nullify (lbc)
       call ufs_mpas_define_lbc_scalars(mpas_from_ufs_cnst, ufs_from_mpas_cnst, ierr)
       if (ierr /= 0) then
          call mpas_log_write(subname // " Set-up of LBC constituents for MPAS-A dycore failed.", messageType=MPAS_LOG_CRIT)
       end if
    end if

    !
    ! Read in static (invariant) data
    !
    call dyn_mpas_read_write_stream(domain_ptr % clock,  'r', 'invariant', pio_file_desc=pioid_static, &
                                    ierr=ierr, timeLevel=1, whence=mpas_NOW, nRecord=1, debug=debug)
    if (ierr /= MPAS_STREAM_MGR_NOERR) then
       call mpas_log_write(subname // " Could not read from ''invariant'' stream ",messageType=MPAS_LOG_CRIT)
    end if

    ! FROM CAM/driver/cam_mpas_subdriver.F90
    ! Compute unit vectors giving the local north and east directions as well as
    ! the unit normal vector for edges
    call ufs_mpas_compute_unit_vectors()

    ! FROM CAM/dyn_grid.F90:setup_time_invariant()
    ! Initialize fields needed for reconstruction of cell-centered winds from edge-normal winds
    ! Note: This same pair of calls happens a second time later in the initialization of
    !       the MPAS-A dycore (in atm_mpas_init_block), but the redundant calls do no harm
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh', mesh)
    call mpas_rbf_interp_initialize(mesh)
    call mpas_init_reconstruct(mesh)
    nullify (mesh)

    ! Read the global sphere_radius attribute.  This is needed to normalize the cell areas.
    ierr = pio_get_att(pioid_static, pio_global, 'sphere_radius', domain_ptr % sphere_radius)
    if( ierr /= 0 ) then
       call mpas_log_write(subname // " Could not find sphere_radius PIO attribute",messageType=MPAS_LOG_CRIT)
    endif

    ! All reads of the mesh and static fields are done. Close the warm start's invariant file;
    ! a cold start's file (init.nc) stays open for the input and sfc_input streams.
    if (warm_start) call pio_closefile(pioid_invariant)
    nullify(pioid_static)

    ! FROM CAM/dyn_grid.F90:dyn_grid_init()
    ! Query global grid dimensions from MPAS
    call ufs_mpas_get_global_dims(nCellsGlobal, nEdgesGlobal, nVerticesGlobal, maxEdges, nVertLevels, maxNCells)

    ! Setup constants
    call mpas_constants_compute_derived()

    ! Set MPAS mesh lon/lat/area.
    allocate(latCellGlobal(nCellsGlobal), lonCellGlobal(nCellsGlobal), areaCellGlobal(nCellsGlobal))
    call ufs_mpas_get_global_coords(latCellGlobal, lonCellGlobal, areaCellGlobal)

    !
    ! Read in MPAS Stream_list file(s) (master processor only in ufs_mpas_read_stream_lists).
    ! Done here, before the core initialization, because a warm start reads the mpasout
    ! stream with the stream_list_mpasout subset.
    !
    call ufs_mpas_read_stream_lists(me, master, mpicomm)

    !
    ! Initialize core
    !
    call ufs_mpas_atm_core_init(debug, nlevs, dt_dycore)

  end subroutine ufs_mpas_init

  !> ########################################################################################
  !> Procedure to initialize UWM with MPAS dynamical core.
  !>
  !> Follows atm_core_init() in MPAS-Model/src/core_atmosphere/mpas_atm_core.F.
  !>
  !> ########################################################################################
  subroutine ufs_mpas_atm_core_init(debug, nlevs, dt_dycore)
    use mpas_kind_types,            only : StrKIND, RKIND
    use mpas_derived_types,         only : mpas_pool_type, mpas_Time_Type, field0DReal, field2dreal
    use mpas_derived_types,         only : MPAS_STREAM_MGR_NOERR
    use mpas_domain_routines,       only : mpas_pool_get_dimension
    use mpas_pool_routines,         only : mpas_pool_get_subpool
    use mpas_pool_routines,         only : mpas_pool_initialize_time_levels, mpas_pool_get_config
    use mpas_pool_routines,         only : mpas_pool_get_array, mpas_pool_get_field
    use mpas_atm_dimensions,        only : mpas_atm_set_dims
    use mpas_atm_threading,         only : mpas_atm_threading_init
    use mpas_atm_halos,             only : atm_build_halo_groups, exchange_halo_group
    use atm_core,                   only : atm_mpas_init_block
    use atm_time_integration,       only : mpas_atm_dynamics_checks
    use atm_time_integration,       only : mpas_atm_dynamics_init
    use mpas_timekeeping,           only : mpas_get_clock_time, mpas_get_time, mpas_START_TIME
    use mpas_timekeeping,           only : mpas_NOW, mpas_set_timeInterval, operator(+)
    use mpas_attlist,               only : mpas_modify_att
    use mpas_string_utils,          only : mpas_string_replace
    use mpas_field_routines,        only : mpas_allocate_scratch_field
    use mpas_stochastic_physics,    only : stochastic_physics_pattern_init
    ! Arguments
    logical,                 intent(in   ) :: debug
    integer,                 intent(out  ) :: nlevs, dt_dycore
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_subdriver::ufs_mpas_atm_core_init'
    type (mpas_pool_type), pointer :: state, mesh, tend_pool
    integer :: ierr
    integer, pointer :: nVertLevels1, maxEdges1, maxEdges2, num_scalars
    real (kind=RKIND), pointer :: dt
    logical, pointer :: config_do_restart
    type (mpas_Time_Type) :: startTime
    character(len=StrKIND) :: startTimeStamp
    character (len=StrKIND), pointer :: xtime
    character (len=StrKIND), pointer :: initial_time1, initial_time2
    type(field2dreal), pointer :: field_2d_real
    real(RKIND), dimension(:,:,:), pointer :: field_3d_real
    real (kind=RKIND), pointer :: rt_diabatic_tend(:,:)
    logical, pointer :: config_apply_lbcs, do_sppt

    !
    ! Setup threading
    !
    call mpas_log_write('Setting up OpenMP threading')
    call mpas_atm_threading_init(domain_ptr%blocklist, ierr)
    if ( ierr /= 0 ) then
       call mpas_log_write(subname // " Threading setup failed for core "//trim(domain_ptr % core % coreName))
    end if

    !
    ! Set up inner dimensions used by arrays in optimized dynamics routines
    !
    call mpas_log_write('Setting up dimensions')
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
    call mpas_pool_get_dimension(state, 'nVertLevels', nVertLevels1)
    call mpas_pool_get_dimension(state, 'maxEdges', maxEdges1)
    call mpas_pool_get_dimension(state, 'maxEdges2', maxEdges2)
    call mpas_pool_get_dimension(state, 'num_scalars', num_scalars)
    call mpas_atm_set_dims(nVertLevels1, maxEdges1, maxEdges2, num_scalars)
    nlevs = nVertLevels1 !DJS: Do we need this?
    nullify (state)

    !
    ! Set "local" clock to point to the clock contained in the domain type
    !
    clock => domain_ptr % clock

    !
    ! Build halo exchange groups and set method for exchanging halos in a group
    !
    call mpas_log_write('Building halo exchange groups.')
    nullify(exchange_halo_group)
    call atm_build_halo_groups(domain_ptr, ierr)
    if (ierr /= 0) then
       call mpas_log_write(subname // " failed to build MPAS-A halo exchange groups.",messageType=MPAS_LOG_CRIT)
    end if
    if (.not. associated(exchange_halo_group)) then
       call mpas_log_write(subname // " failed to build MPAS-A halo exchange groups.",messageType=MPAS_LOG_CRIT)
    endif

    !
    call mpas_pool_get_config(domain_ptr % blocklist % configs, 'config_do_restart', config_do_restart)
    call mpas_pool_get_config(domain_ptr % blocklist % configs, 'config_dt', dt)
    dt_dycore = dt

    if (warm_start) then
       !
       ! Warm start: ic_filename is an mpasout (da_state) file. Its mpasout stream provides the
       ! state and the surface fields that cycling can change. (The mesh and the static fields
       ! were read earlier, in ufs_mpas_init, from the invariant file.) After this read,
       ! atm_mpas_init_block, called later in this routine, rebuilds the coupled dynamics fields
       ! (theta_m, rho_zz, ru, rw, ...) from u, w, theta, rho and the scalars.
       !
       call ufs_mpas_read_warm_start(debug)
    else
       !
       ! Cold start: read in initial-conditions
       !
       call mpas_log_write('Reading in MPAS initial condition file.')
       call dyn_mpas_read_write_stream(clock, 'r', 'input', pio_file_desc=pioid_ic, ierr=ierr, &
                                       timeLevel=1, whence=mpas_NOW, nRecord=1, debug=debug)
       if (ierr /= MPAS_STREAM_MGR_NOERR) then
          call mpas_log_write(subname // " Could not read from ''input'' stream ",messageType=MPAS_LOG_CRIT)
       end if
       call dyn_mpas_read_write_stream(clock, 'r', 'sfc_input', pio_file_desc=pioid_ic, ierr=ierr, &
                                       timeLevel=1, whence=mpas_NOW, nRecord=1, debug=debug)
       if (ierr /= MPAS_STREAM_MGR_NOERR) then
          call mpas_log_write(subname // " Could not read from ''sfc_input'' stream ",messageType=MPAS_LOG_CRIT)
       end if
    end if

    !
    ! Read in orography data for GWD.
    ! (only if file has been provided. If bogus filename provided, there would be an error earlier when trying to open the file)
    if (trim(oro_filename) .ne. 'none') then
       call mpas_log_write('Reading in MPAS orography data file for GWD parameterization.')
       call dyn_mpas_read_write_stream(clock, 'r', 'ugwp_oro_data', pio_file_desc=pioid_oro, ierr=ierr, &
                                      timeLevel=1, whence=mpas_NOW, nRecord=1, debug=debug)
       if (ierr /= MPAS_STREAM_MGR_NOERR) then
          call mpas_log_write(subname // " Could not read from ''ugwp_oro_data'' stream ",messageType=MPAS_LOG_CRIT)
       end if
    end if

    !
    ! Restart: read the restart stream over the IC fields (the IC file still provides the
    ! mesh and the static fields).
    !
    if (config_do_restart) then
       ! Scalars without LBC data are held at their initial values on the boundary
       ! (ufs_mpas_atm_update_bdy_tend); keep the initial-condition values for that.
       call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
       call mpas_pool_get_array(state, 'scalars', field_3d_real, timeLevel=1)
       lbc_hold_scalars = field_3d_real
       nullify(state, field_3d_real)
       call ufs_mpas_read_restart(debug)
    end if

    if (.not. config_do_restart) then
       call mpas_log_write('Initializing time levels')
       call mpas_pool_get_subpool(domain_ptr % blocklist  % structs, 'state', state)
       call mpas_pool_initialize_time_levels(state)
       nullify (state)
    end if

    call mpas_log_write('Initializing atmospheric variables')

    ! How many calls to MPAS dycore for each ATMosphere time step?
    n_atmos = dt_atmos/dt ! DJS: Does this need to be here?

    !
    ! Set startTimeStamp based on the start time of the simulation clock
    !
    startTime = mpas_get_clock_time(clock, mpas_START_TIME, ierr)
    if ( ierr /= 0 ) then
       call mpas_log_write(subname // " Failed to get clock_time mpas_START_TIME",messageType=MPAS_LOG_CRIT)
    end if
    call mpas_get_time(startTime, dateTimeString=startTimeStamp, ierr=ierr)
    if ( ierr /= 0 ) then
       call mpas_log_write(subname // " Failed to get time mpas_START_TIME",messageType=MPAS_LOG_CRIT)
    end if
    call mpas_log_write('Setting simulation start time :'//startTimeStamp)

    !
    call exchange_halo_group(domain_ptr, 'initialization:u',ierr=ierr)
    if ( ierr /= 0 ) then
       call mpas_log_write(subname // ' Failed to exchange halo layers for group "initialization:u"',messageType=MPAS_LOG_CRIT)
    end if

    !
    ! Perform basic compatibility checks among the fields that were read and the run-time options that were selected
    !
    call mpas_atm_dynamics_checks(domain_ptr % dminfo, domain_ptr % blocklist, domain_ptr % streamManager, ierr)
    if (ierr /= 0) then
       call mpas_log_write(subname // " Failed dynamics compatibility test.",messageType=MPAS_LOG_CRIT)
    end if
    call mpas_pool_get_config( domain_ptr % blocklist % configs, 'config_apply_lbcs', config_apply_lbcs)
    if (config_apply_lbcs) then
       call ufs_mpas_atm_bdy_checks(domain_ptr % dminfo, domain_ptr % blocklist, ierr)
       if (ierr /= 0) then
          call mpas_log_write(subname // " Failed regional compatibility test.",messageType=MPAS_LOG_CRIT)
       end if
    end if

    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh', mesh)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)

    call atm_mpas_init_block(domain_ptr % dminfo, domain_ptr % streamManager, domain_ptr % blocklist, mesh, dt)
    nullify (mesh)

    call mpas_pool_get_array(state, 'xtime', xtime, timelevel=1)
    xtime = startTimeStamp

    ! Initialize initial_time in second time level. We need to do this because initial state
    ! is read into time level 1, and if we write output from the set of state arrays that
    ! represent the original time level 2, the initial_time field will be invalid.
    call mpas_pool_get_array(state, 'initial_time', initial_time1, timelevel=1)
    call mpas_pool_get_array(state, 'initial_time', initial_time2, timelevel=2)
    initial_time2 = initial_time1
    nullify (state)

    call exchange_halo_group(domain_ptr, 'initialization:pv_edge,ru,rw',ierr=ierr)
    if ( ierr /= 0 ) then
       call mpas_log_write(subname // ' Failed to exchange halo layers for group "initialization:ru,rw"',messageType=MPAS_LOG_CRIT)
    end if

    !
    ! Prepare the dynamics for integration
    !
    call mpas_log_write('Initializing the dynamics')
    call mpas_atm_dynamics_init(domain_ptr)

    !
    ! Allocate additional scratch fields. These are not allocated by MPAS.
    !
    call mpas_pool_get_field(domain_ptr % blocklist % allfields, 'tend_uzonal', field_2d_real, timelevel=1)
    call mpas_allocate_scratch_field(field_2d_real)
    field_2d_real % array(:,:) = 0.0_RKIND
    nullify(field_2d_real)

    call mpas_pool_get_field(domain_ptr % blocklist % allfields, 'tend_umerid', field_2d_real, timelevel=1)
    call mpas_allocate_scratch_field(field_2d_real)
    field_2d_real % array(:,:) = 0.0_RKIND
    nullify(field_2d_real)

    call mpas_pool_get_field(domain_ptr % blocklist % allfields, 'tend_ru_physics', field_2d_real, timelevel=1)
    call mpas_allocate_scratch_field(field_2d_real)
    field_2d_real % array(:,:) = 0.0_RKIND
    nullify(field_2d_real)

    call mpas_pool_get_field(domain_ptr % blocklist % allfields, 'tend_rtheta_physics', field_2d_real, timelevel=1)
    call mpas_allocate_scratch_field(field_2d_real)
    field_2d_real % array(:,:) = 0.0_RKIND
    nullify(field_2d_real)

    call mpas_pool_get_field(domain_ptr % blocklist % allfields, 'tend_rho_physics', field_2d_real, timelevel=1)
    call mpas_allocate_scratch_field(field_2d_real)
    field_2d_real % array(:,:) = 0.0_RKIND
    nullify(field_2d_real)

    ! Initialize stochastic pattern generation
    call mpas_pool_get_config(domain_ptr % blocklist % configs, 'do_sppt', do_sppt)
    if (do_sppt) then
       call stochastic_physics_pattern_init(domain_ptr)
       if (ierr /= 0) then
          call mpas_log_write('Failed stochastic_physics_pattern_init call')
          return
       end if
    endif

    ! Initialize microphysics diabatic heting rate. A restart has it from the restart file
    ! (set by the previous step's microphysics, used by the next step's dynamics).
    if (.not. restart_run) then
       call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'tend', tend_pool)
       call mpas_pool_get_array(tend_pool, 'rt_diabatic_tend', rt_diabatic_tend)
       rt_diabatic_tend(:,:) = 0.0_RKIND
    end if

    call mpas_log_write('Successful initialization of MPAS dynamical core')

  end subroutine ufs_mpas_atm_core_init

  !> #########################################################################################
  !> Routine to call MPAS dynamical core
  !> Loop over dynamical time-step(s) and increment MPAS state (timelevel 1->2)
  !>
  !> #########################################################################################
  subroutine ufs_mpas_run(mpasClock, debug)
    ! MPAS
    use atm_core,             only : atm_do_timestep, atm_compute_output_diagnostics
    use mpas_domain_routines, only : mpas_pool_get_dimension
    use mpas_derived_types,   only : mpas_Time_type, mpas_pool_type, MPAS_TimeInterval_type, field2DReal
    use mpas_kind_types,      only : StrKIND, RKIND, R8KIND
    use mpas_constants,       only : rvord
    use mpas_pool_routines,   only : mpas_pool_get_config, mpas_pool_get_subpool
    use mpas_pool_routines,   only : mpas_pool_shift_time_levels, mpas_pool_get_array
    use mpas_timer,           only : mpas_timer_start, mpas_timer_stop
    use mpas_timekeeping,     only : mpas_advance_clock, mpas_get_clock_time, mpas_get_time
    use mpas_timekeeping,     only : mpas_NOW, mpas_is_clock_stop_time, mpas_dmpar_get_time
    use mpas_timekeeping,     only : mpas_set_timeInterval, operator(+), operator(.LT.), operator(.GT.), operator(.LE.), operator(.EQ.)
    use mpas_stochastic_physics, only : stochastic_physics_pattern_adv
    ! Arguments
    real(kind=R8KIND), intent(inout) :: mpasClock
    logical, intent(in   ) :: debug
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_run::ufs_mpas_run'
    real (kind=RKIND), pointer :: config_dt
    type (mpas_pool_type), pointer :: state, diag, mesh
    type (mpas_Time_type) :: timeNow, timeStop
    character(len=StrKIND) :: timeStamp, timeStampOutFile
    integer :: ierr, itimestep
    real (kind=R8KIND) :: integ_start_time, integ_stop_time
    logical, pointer :: config_apply_lbcs, do_sppt
    type(mpas_timeinterval_type) :: mpas_time_interval
    ! Must be R8KIND. RKIND is 32-bit when built with SINGLE_PRECISION, too coarse for MPI_Wtime().
    real (kind=R8KIND) :: start_time, stop_time

    ! Start dynamics timer
    start_time = MPI_Wtime()

    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'diag',  diag)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh',  mesh)
    call atm_compute_output_diagnostics(state, 1, diag, mesh)

    ! Grab runtime configuration
    call mpas_pool_get_config( domain_ptr % blocklist % configs, 'config_dt',         config_dt)
    call mpas_pool_get_config( domain_ptr % blocklist % configs, 'config_apply_lbcs', config_apply_lbcs)

    ! Set up clock
    timeNow  = mpas_get_clock_time(clock, mpas_NOW, ierr=ierr)
    if (ierr /= 0) then
       call mpas_log_write(subname // ' Failed to get clock_time for "mpas_NOW"',messageType=MPAS_LOG_CRIT)

    endif

    call mpas_get_time(curr_time=timeNow, dateTimeString=timeStamp, ierr=ierr)
    if (ierr /= 0) then
       call mpas_log_write(subname // ' Failed to get clock_time for "mpas_NOW"',messageType=MPAS_LOG_CRIT)
    endif

    ! Set dycore interval
    call MPAS_set_timeInterval(mpas_time_interval, S=dt_atmos, ierr=ierr)
    if (ierr /= 0) then
       call mpas_log_write(subname // ' Failed to set dynamics time step',messageType=MPAS_LOG_CRIT)
    endif

    !
    ! Read initial boundary state
    ! During integration, time level 1 stores the boundary tendencies (next-current) file records,
    ! and time level 2 stores the state at the next file record.
    if (config_apply_lbcs .and. init_lbc) then
       call mpas_log_write('--------------------------------------------------')
       call mpas_log_write('Compute initial lateral boundary conditions for timestep '//trim(timeStamp))
       call ufs_mpas_atm_update_bdy_tend(clock, domain_ptr % blocklist, .true.,  ierr, debug)
       if (ierr /= 0) then
          call mpas_log_write(subname //' Failed to process LBC data at next time after '//trim(timeStamp), messageType=MPAS_LOG_ERR)
          return
       end if
       init_lbc = .false.
    end if

    ! During integration, time level 1 stores the model state at the beginning of the
    !   time step, and time level 2 stores the state advanced config_dt in time by timestep
    timeStop = timeNow + mpas_time_interval
    itimestep =	0
    call mpas_log_write('--------------------------------------------------')
    call mpas_log_write('MPAS dynamics start timestep')
    do while (timeNow .LT. timeStop)
       itimestep = itimestep + 1

       call mpas_get_time(curr_time=timeNow, dateTimeString=timeStamp, ierr=ierr)
       if ( ierr /= 0 ) then
          call mpas_log_write(subname // ' Failed to get time "mpas_NOW"',messageType=MPAS_LOG_CRIT)
       end if
       call mpas_log_write(' Start timestep at '//trim(timeStamp))

       !
       ! Read future boundary state and compute boundary tendencies
       !
       if (config_apply_lbcs) then
          if (LBC_intv_end .LE. timeNow) then
             call mpas_log_write('--------------------------------------------------')
             call mpas_log_write('Update lateral boundary conditions for timestep '//trim(timeStamp))
             call ufs_mpas_atm_update_bdy_tend(clock, domain_ptr % blocklist, .false., ierr, debug)
             if (ierr /= 0) then
                call mpas_log_write(subname // ' Failed to process LBC data at next time after '//trim(timeStamp), messageType=MPAS_LOG_ERR)
                return
             end if
          end if
       end if

       ! Update stochastic physics pattern
       call mpas_pool_get_config(domain_ptr % blocklist % configs, 'do_sppt', do_sppt)
       if (do_sppt) then
          call stochastic_physics_pattern_adv(domain_ptr, itimestep)
       endif

       ! Integrate forward one dycore time step
       call mpas_timer_start('time integration')
       call mpas_dmpar_get_time(integ_start_time)
       call atm_do_timestep(domain_ptr, config_dt, itimestep)
       call mpas_dmpar_get_time(integ_stop_time)
       call mpas_timer_stop('time integration')
       call mpas_log_write(' Timing for integration step: $r s', realArgs=(/real(integ_stop_time - integ_start_time, kind=RKIND)/))

       ! Move time level 2 fields back into time level 1 for next time step
       call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
       call mpas_pool_shift_time_levels(state)

       ! Advance clock.
       call mpas_advance_clock(clock, ierr=ierr)
       if (ierr /= 0) then
          call mpas_log_write(subname // ' Failed to advance clock',messageType=MPAS_LOG_CRIT)
       endif
       timeNow = mpas_get_clock_time(clock, mpas_NOW, ierr=ierr)
       if (ierr /= 0) then
          call mpas_log_write(subname // ' Failed to get clock_time for "mpas_NOW"',messageType=MPAS_LOG_CRIT)
       endif
    end do
    call mpas_log_write('MPAS dynamics stop timestep')
    stop_time = MPI_Wtime()
    mpasClock = mpasClock + (stop_time - start_time)

  end subroutine ufs_mpas_run

  !> #########################################################################################
  !> Returns .true. when the next ufs_mpas_write_streams call will write an mpasout file.
  !>
  !> #########################################################################################
  logical function ufs_mpas_mpasout_due()
    use mpas_derived_types, only : mpas_Time_type
    use mpas_timekeeping,   only : mpas_get_clock_time, mpas_NOW, operator(.EQ.)
    type (mpas_Time_type) :: timeNow
    integer :: ierr

    ufs_mpas_mpasout_due = .false.
    if (.not. allocated(mpas_mpasout_times)) return
    if (mpasout_file_index > size(mpas_mpasout_times)) return
    timeNow = mpas_get_clock_time(clock, mpas_NOW, ierr=ierr)
    if (ierr /= 0) return
    ufs_mpas_mpasout_due = (timeNow .EQ. mpas_mpasout_times(mpasout_file_index))
  end function ufs_mpas_mpasout_due

  !> #########################################################################################
  !> Returns .true. when the next ufs_mpas_write_streams call will write a history file.
  !>
  !> #########################################################################################
  logical function ufs_mpas_history_due()
    use mpas_derived_types, only : mpas_Time_type
    use mpas_timekeeping,   only : mpas_get_clock_time, mpas_NOW, operator(.EQ.)
    type (mpas_Time_type) :: timeNow
    integer :: ierr

    ufs_mpas_history_due = .false.
    if (.not. allocated(mpas_output_times)) return
    if (out_file_index > size(mpas_output_times)) return
    timeNow = mpas_get_clock_time(clock, mpas_NOW, ierr=ierr)
    if (ierr /= 0) return
    ufs_mpas_history_due = (timeNow .EQ. mpas_output_times(out_file_index))
  end function ufs_mpas_history_due

  !> #########################################################################################
  !> Returns .true. when the next ufs_mpas_write_streams call will write a restart file, and
  !> the file time stamp (as in restart.<timestamp>.nc).
  !>
  !> #########################################################################################
  logical function ufs_mpas_restart_due(timestamp)
    use mpas_derived_types, only : mpas_Time_type
    use mpas_timekeeping,   only : mpas_get_clock_time, mpas_NOW, operator(.EQ.)
    character(len=*), intent(out) :: timestamp
    type (mpas_Time_type) :: timeNow
    character(len=StrKIND) :: stamp
    integer :: ierr

    ufs_mpas_restart_due = .false.
    timestamp = ''
    if (.not. allocated(mpas_restart_times)) return
    if (restart_file_index > size(mpas_restart_times)) return
    timeNow = mpas_get_clock_time(clock, mpas_NOW, ierr=ierr)
    if (ierr /= 0) return
    ufs_mpas_restart_due = (timeNow .EQ. mpas_restart_times(restart_file_index))
    if (ufs_mpas_restart_due) then
       call create_file_timeStamp(timeNow, stamp)
       timestamp = trim(stamp)
    end if
  end function ufs_mpas_restart_due

  !> #########################################################################################
  !> Procedure  to write MPAS output/diag_phys/restart streams
  !>
  !> #########################################################################################
  subroutine ufs_mpas_write_streams(outClock, debug, phys_diag)
    use atm_core,           only : atm_compute_output_diagnostics
    use ufs_mpas_io_diag,   only : ufs_mpas_reset_diag_max
    use mpas_derived_types, only : mpas_Time_type, mpas_pool_type
    use mpas_kind_types,    only : StrKIND, R8KIND
    use mpas_pool_routines, only : mpas_pool_get_subpool
    use mpas_timekeeping,   only : mpas_get_clock_time, mpas_NOW, operator(.EQ.)
    real(kind=R8KIND), intent(inout) :: outClock
    logical,           intent(in   ) :: debug, phys_diag
    character(len=*), parameter :: subname = 'ufs_mpas_subdriver::ufs_mpas_write_streams'
    type (mpas_pool_type), pointer :: state, diag, mesh
    type (mpas_Time_type) :: timeNow
    character(len=StrKIND) :: timeStampOutFile
    integer :: ierr
    real(kind=R8KIND) :: start_time, stop_time

    start_time = MPI_Wtime()

    ! Diagnostic fields (theta, rho, pressure) from the final prognostic state
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'diag',  diag)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh',  mesh)
    call atm_compute_output_diagnostics(state, 1, diag, mesh)

    timeNow = mpas_get_clock_time(clock, mpas_NOW, ierr=ierr)
    if (ierr /= 0) call mpas_log_write(subname // ' Failed to get clock_time for "mpas_NOW"', messageType=MPAS_LOG_CRIT)
    call create_file_timeStamp(timeNow, timeStampOutFile)

    ! Output stream
    ! (out_file_index/restart_file_index run past the end of their lists once the last
    !  time has been written, so check the bounds before comparing.)
    if (allocated(mpas_output_times)) then
       if (out_file_index <= size(mpas_output_times)) then
          if (timeNow .EQ. mpas_output_times(out_file_index)) then
             call ufs_mpas_write("output", timeStampOutFile, debug)
             if (phys_diag) then
                call ufs_mpas_write("diag_phys", timeStampOutFile, debug)
                ! Start the next "maximum since the last output" window.
                call ufs_mpas_reset_diag_max()
             end if
             out_file_index = out_file_index + 1
          end if
       end if
    end if

    ! Restart stream
    if (allocated(mpas_restart_times)) then
       if (restart_file_index <= size(mpas_restart_times)) then
          if (timeNow .EQ. mpas_restart_times(restart_file_index)) then
             call ufs_mpas_write("restart", timeStampOutFile, debug)
             restart_file_index = restart_file_index + 1
          end if
       end if
    end if

    ! da_state (mpasout) stream
    ! The mpasout-only fields are filled from the CCPP data (ufs_mpas_fill_mpasout) in
    ! atmos_model_output before this call (also before history writes, which carry some of
    ! the same land-surface fields).
    if (allocated(mpas_mpasout_times)) then
       if (mpasout_file_index <= size(mpas_mpasout_times)) then
          if (timeNow .EQ. mpas_mpasout_times(mpasout_file_index)) then
             call ufs_mpas_write("mpasout", timeStampOutFile, debug)
             mpasout_file_index = mpasout_file_index + 1
          end if
       end if
    end if
    
    stop_time = MPI_Wtime()
    outClock = outClock + (stop_time - start_time)
  end subroutine ufs_mpas_write_streams

  !> #########################################################################################
  !> Procedure to read MPAS namelist(s).
  !>
  !> The namelist for MPAS are described in MPAS-Model/src/core_atmosphere/Registry.xml, this
  !> is also where the default values defined below originate.
  !>
  !> DJS: We should parse the MPAS Registry file before reading in the namelist, and set the
  !>      defualts then. Below the defaults are hardcoded. 
  !> #########################################################################################
  subroutine read_mpas_namelist(nml_file,configPool, mpicomm, master, me)
    use mpi_f08,            only: MPI_Comm, MPI_CHARACTER, MPI_INTEGER, MPI_REAL8,  MPI_LOGICAL
    use mpi_f08,            only: mpi_bcast, mpi_barrier
    use mpas_derived_types, only: mpas_pool_type
    use mpas_kind_types,    only: StrKIND, RKIND
    use mpas_pool_routines, only: mpas_pool_add_config
    use mpas_typedefs,      only: r8 => kind_dbl_prec

    ! Inputs
    type(MPI_Comm),       intent(in   ) :: mpicomm
    integer,              intent(in   ) :: master, me
    character(len=*),     intent(in   ) :: nml_file
    type(mpas_pool_type), intent(inout) :: configPool

    ! Namelist nhyd_model
    character (len=StrKIND) :: mpas_time_integration               = 'SRK3'
    integer                 :: mpas_time_integration_order         = 2
    real(r8)                :: mpas_dt                             = 720.0_r8
    logical                 :: mpas_split_dynamics_transport       = .true.
    integer                 :: mpas_number_of_sub_steps            = 2
    integer                 :: mpas_dynamics_split_steps           = 3
    real(r8)                :: mpas_h_mom_eddy_visc2               = 0.0_r8
    real(r8)                :: mpas_h_mom_eddy_visc4               = 0.0_r8
    real(r8)                :: mpas_v_mom_eddy_visc2               = 0.0_r8
    real(r8)                :: mpas_h_theta_eddy_visc2             = 0.0_r8
    real(r8)                :: mpas_h_theta_eddy_visc4             = 0.0_r8
    real(r8)                :: mpas_v_theta_eddy_visc2             = 0.0_r8
    character (len=StrKIND) :: mpas_horiz_mixing                   = '2d_smagorinsky'
    real(r8)                :: mpas_len_disp                       = 0.0_r8
    real(r8)                :: mpas_visc4_2dsmag                   = 0.05_r8
    real(r8)                :: mpas_del4u_div_factor               = 10.0_r8
    integer                 :: mpas_w_adv_order                    = 3
    integer                 :: mpas_theta_adv_order                = 3
    integer                 :: mpas_scalar_adv_order               = 3
    real(r8)                :: mpas_h_scalar_filter4               = 0.0_r8
    logical                 :: mpas_scalar_eddy_mix                = .false.
    integer                 :: mpas_u_vadv_order                   = 3
    integer                 :: mpas_w_vadv_order                   = 3
    integer                 :: mpas_theta_vadv_order               = 3
    integer                 :: mpas_scalar_vadv_order              = 3
    logical                 :: mpas_scalar_advection               = .true.
    logical                 :: mpas_positive_definite              = .false.
    logical                 :: mpas_monotonic                      = .true.
    real(r8)                :: mpas_coef_3rd_order                 = 0.25_r8
    real(r8)                :: mpas_smagorinsky_coef               = 0.125_r8
    logical                 :: mpas_mix_full                       = .true.
    !real(r8)                :: mpas_epssm                          = 0.1_r8
    real(r8)                :: mpas_smdiv                          = 0.1_r8
    real(r8)                :: mpas_apvm_upwinding                 = 0.5_r8
    logical                 :: mpas_h_ScaleWithMesh                = .true.
    ! Namelist damping
    real(r8)                :: mpas_zd                             = 22000.0_r8
    real(r8)                :: mpas_xnutr                          = 0.2_r8
    real(r8)                :: mpas_cam_coef                       = 0.0_r8
    integer                 :: mpas_cam_damping_levels             = 4
    logical                 :: mpas_rayleigh_damp_u                = .false.
    real(r8)                :: mpas_rayleigh_damp_u_timescale_days = 5.0_r8
    integer                 :: mpas_number_rayleigh_damp_u_levels  = 6
    real(r8)                :: mpas_epssm_minimum                  = 0.1_r8
    real(r8)                :: mpas_epssm_maximum                  = 0.5_r8
    real(r8)                :: mpas_epssm_transition_bottom_z      = 30000._r8
    real(r8)                :: mpas_epssm_transition_top_z         = 50000._r8
    ! Namelist limited_area
    logical                 :: mpas_apply_lbcs                     = .false.
    character (len=StrKIND) :: mpas_lbc_w                          = "zero"
    ! Namelist PIO
    integer                 :: mpas_pio_num_iotasks                = 1
    integer                 :: mpas_pio_stride                     = 1
    ! Namelist assimilation
    logical                 :: mpas_jedi_da                        = .false.
    ! Namelist decomposition
    character (len=StrKIND) :: mpas_block_decomp_file_prefix       = 'x1.40962.graph.info.part.'
    ! Namelist restart
    logical                 :: mpas_do_restart                     = .false.
    ! Namelist printout
    logical                 :: mpas_print_global_minmax_vel        = .true.
    logical                 :: mpas_print_detailed_minmax_vel      = .true.
    logical                 :: mpas_print_global_minmax_sca        = .true.
    ! Namelist "physics"
    logical                 :: mpas_sfc_albedo                     = .true.
    logical                 :: mpas_frac_seaice                    = .true.
    character (len=StrKIND) :: mpas_lsm_scheme                     = 'sf_ruc'
    integer                 :: mpas_input_soil_temperature_lag     = 140
    integer                 :: mpas_noznlev                        = 59
    logical                 :: mpas_print_global_minmax_tend_ps    = .false.
    logical                 :: mpas_print_detailed_minmax_tend_ps  = .false.
    ! Namelist nam_stochy
    logical                 :: mpas_do_sppt                        = .false.
    logical                 :: mpas_do_skeb                        = .false.
    integer                 :: mpas_spptint                        = 0
    real(r8)                :: mpas_sppt_1                         = 0.0_r8
    real(r8)                :: mpas_sppt_2                         = 0.0_r8
    real(r8)                :: mpas_sppt_3                         = 0.0_r8
    real(r8)                :: mpas_sppt_tau_1                     = 21600._r8
    real(r8)                :: mpas_sppt_tau_2                     = 86400._r8
    real(r8)                :: mpas_sppt_tau_3                     = 21600._r8
    real(r8)                :: mpas_sppt_lscale_1                  = 500000._r8
    real(r8)                :: mpas_sppt_lscale_2                  = 1000000._r8
    real(r8)                :: mpas_sppt_lscale_3                  = 2000000._r8
    logical                 :: mpas_sppt_logit                     = .true.
    logical                 :: mpas_sppt_sfclimit                  = .true.
    character (len=StrKIND) :: mpas_iseed_sppt1                    = '2026010112001'
    character (len=StrKIND) :: mpas_iseed_sppt2                    = '0'
    character (len=StrKIND) :: mpas_iseed_sppt3                    = '0'
    real(r8)                :: mpas_sppt_hgt_top1                  = 15000._r8
    real(r8)                :: mpas_sppt_hgt_top2                  = 27000._r8
    logical                 :: mpas_stochini                       = .false.

    namelist /mpas_nhyd_model/ mpas_time_integration, mpas_time_integration_order, mpas_dt,   &
         mpas_split_dynamics_transport, mpas_number_of_sub_steps, mpas_dynamics_split_steps,  &
         mpas_h_mom_eddy_visc2, mpas_h_mom_eddy_visc4, mpas_v_mom_eddy_visc2,                 &
         mpas_h_theta_eddy_visc2, mpas_h_theta_eddy_visc4, mpas_v_theta_eddy_visc2,           &
         mpas_horiz_mixing, mpas_len_disp, mpas_visc4_2dsmag, mpas_del4u_div_factor,          &
         mpas_w_adv_order, mpas_theta_adv_order, mpas_scalar_adv_order, mpas_h_scalar_filter4,&
         mpas_scalar_eddy_mix, mpas_u_vadv_order,                                             &
         mpas_w_vadv_order, mpas_theta_vadv_order, mpas_scalar_vadv_order,                    &
         mpas_scalar_advection, mpas_positive_definite, mpas_monotonic, mpas_coef_3rd_order,  &
         mpas_smagorinsky_coef, mpas_mix_full, mpas_smdiv, mpas_apvm_upwinding,   &
         mpas_h_ScaleWithMesh
    !
    namelist /mpas_damping/ mpas_zd, mpas_xnutr, mpas_cam_coef, mpas_cam_damping_levels,      &
         mpas_rayleigh_damp_u, mpas_rayleigh_damp_u_timescale_days,                           &
         mpas_number_rayleigh_damp_u_levels, mpas_epssm_minimum, mpas_epssm_maximum,          &
         mpas_epssm_transition_bottom_z, mpas_epssm_transition_top_z
    !
    namelist /mpas_limited_area/  mpas_apply_lbcs, mpas_lbc_w
    !
    namelist /mpas_io/ mpas_pio_num_iotasks, mpas_pio_stride
    !
    namelist /mpas_assimilation/ mpas_jedi_da
    !
    namelist /mpas_decomposition/ mpas_block_decomp_file_prefix
    !
    namelist /mpas_restart/ mpas_do_restart
    !
    namelist /mpas_printout/ mpas_print_global_minmax_vel, mpas_print_detailed_minmax_vel,    &
         mpas_print_global_minmax_sca, mpas_print_global_minmax_tend_ps,                      &
         mpas_print_detailed_minmax_tend_ps
    !
    namelist /mpas_physics/ mpas_sfc_albedo, mpas_frac_seaice, mpas_lsm_scheme,               &
         mpas_input_soil_temperature_lag, mpas_noznlev
    !
    namelist /mpas_nam_stochy/ mpas_do_sppt, mpas_do_skeb, mpas_spptint, mpas_sppt_1,         &
         mpas_sppt_2, mpas_sppt_3, mpas_sppt_tau_1, mpas_sppt_tau_2, mpas_sppt_tau_3,         &
         mpas_sppt_lscale_1, mpas_sppt_lscale_2, mpas_sppt_lscale_3, mpas_sppt_logit,         &
         mpas_sppt_sfclimit, mpas_iseed_sppt1, mpas_iseed_sppt2, mpas_iseed_sppt3,            &
         mpas_sppt_hgt_top1, mpas_sppt_hgt_top2, mpas_stochini

    ! These configuration parameters must be set in the MPAS configPool, but can't be changed
    ! in UFS. *From CAM src/dynamics/mpas/dyn_comp.F90*
    integer                :: config_num_halos = 2
    integer                :: config_number_of_blocks = 0
    logical                :: config_explicit_proc_decomp = .false.
    character(len=StrKIND) :: config_proc_decomp_file_prefix = 'graph.info.part'
    real(RKIND)            :: config_relax_zone_divdamp_coef = 6

    ! Locals
    integer :: io, mpierr
    character(len=*), parameter :: subname = 'ufs_mpas_subdriver::read_mpas_namelist'
    logical :: file_exists

    ! Read in namelists...
    if (me == master) then
       inquire(file = trim(nml_filename), exist=file_exists)
       if (file_exists) then
          call mpas_log_write('Reading MPAS-A dynamical core namelist')
          open(newunit=nml_funit,file=trim(nml_filename),status='unknown')
          ! nhyd_model
          read(nml_funit, nml=mpas_nhyd_model, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_nhyd_model',messageType=MPAS_LOG_CRIT)
          ! damping
          read(nml_funit, nml=mpas_damping, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_damping',messageType=MPAS_LOG_CRIT)
          ! limited_area
          read(nml_funit, nml=mpas_limited_area, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_limited_area',messageType=MPAS_LOG_CRIT)
          ! PIO
          read(nml_funit, nml=mpas_io, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_io',messageType=MPAS_LOG_CRIT)
          ! assimilation
          read(nml_funit, nml=mpas_assimilation, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_assimilation',messageType=MPAS_LOG_CRIT)
          ! decomposition
          read(nml_funit, nml=mpas_decomposition, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_decomposition',messageType=MPAS_LOG_CRIT)
          ! restart
          read(nml_funit, nml=mpas_restart, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_restart',messageType=MPAS_LOG_CRIT)
          ! printout
          read(nml_funit, nml=mpas_printout, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_printout',messageType=MPAS_LOG_CRIT)
          ! "physics"
          read(nml_funit, nml=mpas_physics, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_physics',messageType=MPAS_LOG_CRIT)
          ! nam_stochy
          read(nml_funit, nml=mpas_nam_stochy, iostat=io)
          if (io .ne. 0) call mpas_log_write(subname // ' Reading in MPAS namelist mpas_nam_stochy',messageType=MPAS_LOG_CRIT)
       endif
    endif

    ! Other processors waiting...
    call mpi_barrier(mpicomm, mpierr)

    !
    ! MPI Broadcast to all
    !
    call mpi_bcast(mpas_time_integration,         StrKIND, mpi_character, master, mpicomm, mpierr)
    call mpi_bcast(mpas_time_integration_order,         1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_dt,                             1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_split_dynamics_transport,       1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_number_of_sub_steps,            1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_dynamics_split_steps,           1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_h_mom_eddy_visc2,               1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_h_mom_eddy_visc4,               1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_v_mom_eddy_visc2,               1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_h_theta_eddy_visc2,             1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_h_theta_eddy_visc4,             1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_v_theta_eddy_visc2,             1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_horiz_mixing,             StrKIND, mpi_character, master, mpicomm, mpierr)
    call mpi_bcast(mpas_len_disp,                       1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_visc4_2dsmag,                   1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_del4u_div_factor,               1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_w_adv_order,                    1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_theta_adv_order,                1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_scalar_adv_order,               1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_h_scalar_filter4,               1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_scalar_eddy_mix,                1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_u_vadv_order,                   1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_w_vadv_order,                   1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_theta_vadv_order,               1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_scalar_vadv_order,              1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_scalar_advection,               1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_positive_definite,              1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_monotonic,                      1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_coef_3rd_order,                 1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_smagorinsky_coef,               1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_mix_full,                       1, mpi_logical,   master, mpicomm, mpierr)
    !call mpi_bcast(mpas_epssm,                          1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_smdiv,                          1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_apvm_upwinding,                 1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_h_ScaleWithMesh,                1, mpi_logical,   master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_zd,                             1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_xnutr,                          1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_cam_coef,                       1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_cam_damping_levels,             1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_rayleigh_damp_u,                1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_rayleigh_damp_u_timescale_days, 1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_number_rayleigh_damp_u_levels,  1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_epssm_minimum,                  1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_epssm_maximum,                  1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_epssm_transition_bottom_z,      1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_epssm_transition_top_z,         1, mpi_real8,     master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_apply_lbcs,                     1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_lbc_w,                    StrKIND, mpi_character, master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_pio_num_iotasks,                1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_pio_stride,                     1, mpi_integer,   master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_jedi_da,                        1, mpi_logical,   master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_block_decomp_file_prefix, StrKIND, mpi_character, master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_do_restart,                     1, mpi_logical,   master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_print_global_minmax_vel,        1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_print_detailed_minmax_vel,      1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_print_global_minmax_sca,        1, mpi_logical,   master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_sfc_albedo,                     1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_frac_seaice,                    1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_lsm_scheme,               StrKIND, mpi_character, master, mpicomm, mpierr)
    call mpi_bcast(mpas_input_soil_temperature_lag,     1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_noznlev,                        1, mpi_integer,   master, mpicomm, mpierr)

    call mpi_bcast(mpas_print_global_minmax_tend_ps,    1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_print_detailed_minmax_tend_ps,  1, mpi_logical,   master, mpicomm, mpierr)
    !
    call mpi_bcast(mpas_do_sppt,                        1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_do_skeb,                        1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_spptint,                        1, mpi_integer,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_1,                         1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_2,                         1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_3,                         1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_tau_1,                     1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_tau_2,                     1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_tau_3,                     1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_lscale_1,                  1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_lscale_2,                  1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_lscale_3,                  1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_sfclimit,                  1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_logit,                     1, mpi_logical,   master, mpicomm, mpierr)
    call mpi_bcast(mpas_iseed_sppt1,              StrKIND, mpi_character, master, mpicomm, mpierr)
    call mpi_bcast(mpas_iseed_sppt2,              StrKIND, mpi_character, master, mpicomm, mpierr)
    call mpi_bcast(mpas_iseed_sppt3,              StrKIND, mpi_character, master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_hgt_top1,                  1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_sppt_hgt_top2,                  1, mpi_real8,     master, mpicomm, mpierr)
    call mpi_bcast(mpas_stochini,                       1, mpi_logical,   master, mpicomm, mpierr)
    !
    ! Set MPAS configuration information pool variables
    !
    call mpas_pool_add_config(configPool, 'config_time_integration',               mpas_time_integration)
    call mpas_pool_add_config(configPool, 'config_time_integration_order',         mpas_time_integration_order)
    call mpas_pool_add_config(configPool, 'config_dt',                             real(mpas_dt,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_split_dynamics_transport',       mpas_split_dynamics_transport)
    call mpas_pool_add_config(configPool, 'config_number_of_sub_steps',            mpas_number_of_sub_steps)
    call mpas_pool_add_config(configPool, 'config_dynamics_split_steps',           mpas_dynamics_split_steps)
    call mpas_pool_add_config(configPool, 'config_h_mom_eddy_visc2',               real(mpas_h_mom_eddy_visc2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_h_mom_eddy_visc4',               real(mpas_h_mom_eddy_visc4,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_v_mom_eddy_visc2',               real(mpas_v_mom_eddy_visc2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_h_theta_eddy_visc2',             real(mpas_h_theta_eddy_visc2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_h_theta_eddy_visc4',             real(mpas_h_theta_eddy_visc4,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_v_theta_eddy_visc2',             real(mpas_v_theta_eddy_visc2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_horiz_mixing',                   mpas_horiz_mixing)
    call mpas_pool_add_config(configPool, 'config_len_disp',                       real(mpas_len_disp,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_visc4_2dsmag',                   real(mpas_visc4_2dsmag,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_del4u_div_factor',               real(mpas_del4u_div_factor,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_w_adv_order',                    mpas_w_adv_order)
    call mpas_pool_add_config(configPool, 'config_theta_adv_order',                mpas_theta_adv_order)
    call mpas_pool_add_config(configPool, 'config_scalar_adv_order',               mpas_scalar_adv_order)
    call mpas_pool_add_config(configPool, 'config_h_scalar_filter4',               real(mpas_h_scalar_filter4,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_scalar_eddy_mix',                mpas_scalar_eddy_mix)
    call mpas_pool_add_config(configPool, 'config_u_vadv_order',                   mpas_u_vadv_order)
    call mpas_pool_add_config(configPool, 'config_w_vadv_order',                   mpas_w_vadv_order)
    call mpas_pool_add_config(configPool, 'config_theta_vadv_order',               mpas_theta_vadv_order)
    call mpas_pool_add_config(configPool, 'config_scalar_vadv_order',              mpas_scalar_vadv_order)
    call mpas_pool_add_config(configPool, 'config_scalar_advection',               mpas_scalar_advection)
    call mpas_pool_add_config(configPool, 'config_positive_definite',              mpas_positive_definite)
    call mpas_pool_add_config(configPool, 'config_monotonic',                      mpas_monotonic)
    call mpas_pool_add_config(configPool, 'config_coef_3rd_order',                 real(mpas_coef_3rd_order,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_smagorinsky_coef',               real(mpas_smagorinsky_coef,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_mix_full',                       mpas_mix_full)
    !call mpas_pool_add_config(configPool, 'config_epssm',                          real(mpas_epssm,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_smdiv',                          real(mpas_smdiv,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_apvm_upwinding',                 real(mpas_apvm_upwinding,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_h_ScaleWithMesh',                mpas_h_ScaleWithMesh)
    !
    call mpas_pool_add_config(configPool, 'config_zd',                             real(mpas_zd,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_xnutr',                          real(mpas_xnutr,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_mpas_cam_coef',                  real(mpas_cam_coef,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_number_cam_damping_levels',      mpas_cam_damping_levels)
    call mpas_pool_add_config(configPool, 'config_rayleigh_damp_u',                mpas_rayleigh_damp_u)
    call mpas_pool_add_config(configPool, 'config_rayleigh_damp_u_timescale_days', real(mpas_rayleigh_damp_u_timescale_days,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_number_rayleigh_damp_u_levels',  mpas_number_rayleigh_damp_u_levels)
    call mpas_pool_add_config(configPool, 'config_epssm_minimum',                  real(mpas_epssm_minimum,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_epssm_maximum',                  real(mpas_epssm_maximum,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_epssm_transition_bottom_z',      real(mpas_epssm_transition_bottom_z,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_epssm_transition_top_z',         real(mpas_epssm_transition_top_z,kind=RKIND))
    !
    call mpas_pool_add_config(configPool, 'config_apply_lbcs',                     mpas_apply_lbcs)
    call mpas_pool_add_config(configPool, 'config_lbc_w',                          mpas_lbc_w)
    !
    call mpas_pool_add_config(configPool, 'config_pio_num_iotasks',                mpas_pio_num_iotasks)
    call mpas_pool_add_config(configPool, 'config_pio_stride',                     mpas_pio_stride)
    !
    call mpas_pool_add_config(configPool, 'config_jedi_da',                        mpas_jedi_da)
    !
    call mpas_pool_add_config(configPool, 'config_block_decomp_file_prefix',       mpas_block_decomp_file_prefix)
    !
    ! A restart is requested with restart_run in atmos_model_nml, which also restarts the
    ! CCPP physics; mpas_do_restart alone would restart the dynamics only.
    if (mpas_do_restart .and. .not. restart_run) then
       call mpas_log_write('read_mpas_namelist: set restart_run = .true. in atmos_model_nml '// &
                           'for a restart (mpas_do_restart restarts only the dynamics)', messageType=MPAS_LOG_CRIT)
    end if
    call mpas_pool_add_config(configPool, 'config_do_restart',                     restart_run)
    !
    call mpas_pool_add_config(configPool, 'config_print_global_minmax_vel',        mpas_print_global_minmax_vel)
    call mpas_pool_add_config(configPool, 'config_print_detailed_minmax_vel',      mpas_print_detailed_minmax_vel)
    call mpas_pool_add_config(configPool, 'config_print_global_minmax_sca',        mpas_print_global_minmax_sca)
    call mpas_pool_add_config(configPool, 'config_print_global_minmax_tend_ps',    mpas_print_global_minmax_tend_ps)
    call mpas_pool_add_config(configPool, 'config_print_detailed_minmax_tend_ps',  mpas_print_detailed_minmax_tend_ps)
    !
    call mpas_pool_add_config(configPool, 'config_sfc_albedo',                     mpas_sfc_albedo)
    call mpas_pool_add_config(configPool, 'config_frac_seaice',                    mpas_frac_seaice)
    call mpas_pool_add_config(configPool, 'config_lsm_scheme',                     mpas_lsm_scheme)
    call mpas_pool_add_config(configPool, 'input_soil_temperature_lag',            mpas_input_soil_temperature_lag)
    call mpas_pool_add_config(configPool, 'noznlev',                               mpas_noznlev)
    !
    call mpas_pool_add_config(configPool, 'do_sppt',                               mpas_do_sppt)
    call mpas_pool_add_config(configPool, 'do_skeb',                               mpas_do_skeb)
    call mpas_pool_add_config(configPool, 'config_spptint',                        mpas_spptint)
    call mpas_pool_add_config(configPool, 'config_sppt_1',                         real(mpas_sppt_1,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_2',                         real(mpas_sppt_2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_3',                         real(mpas_sppt_3,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_tau_1',                     real(mpas_sppt_tau_1,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_tau_2',                     real(mpas_sppt_tau_2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_tau_3',                     real(mpas_sppt_tau_3,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_lscale_1',                  real(mpas_sppt_lscale_1,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_lscale_2',                  real(mpas_sppt_lscale_2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_lscale_3',                  real(mpas_sppt_lscale_3,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_logit',                     mpas_sppt_logit)
    call mpas_pool_add_config(configPool, 'config_sppt_sfclimit',                  mpas_sppt_sfclimit)
    call mpas_pool_add_config(configPool, 'config_iseed_sppt1',                    mpas_iseed_sppt1)
    call mpas_pool_add_config(configPool, 'config_iseed_sppt2',                    mpas_iseed_sppt2)
    call mpas_pool_add_config(configPool, 'config_iseed_sppt3',                    mpas_iseed_sppt3)
    call mpas_pool_add_config(configPool, 'config_sppt_hgt_top1',                  real(mpas_sppt_hgt_top1,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_sppt_hgt_top2',                  real(mpas_sppt_hgt_top2,kind=RKIND))
    call mpas_pool_add_config(configPool, 'config_stochini',                       mpas_stochini)
    
    ! Set some configuration parameters that cannot be changed by UFSATM. *From CAM src/dynamics/mpas/dyn_comp.F90*
    call mpas_pool_add_config(configPool, 'config_num_halos',                      config_num_halos)
    call mpas_pool_add_config(configPool, 'config_number_of_blocks',               config_number_of_blocks)
    call mpas_pool_add_config(configPool, 'config_explicit_proc_decomp',           config_explicit_proc_decomp)
    call mpas_pool_add_config(configPool, 'config_proc_decomp_file_prefix',        config_proc_decomp_file_prefix)
    call mpas_pool_add_config(configPool, 'config_relax_zone_divdamp_coef',        config_relax_zone_divdamp_coef)

    ! Display namelist information (master processor only)
    if (me == master) then
       call mpas_log_write('-------------------------------- MPAS-A dycore namelist ---------------------------------')
       call mpas_log_write('')
       call mpas_log_write('   mpas_time_integration               = '//trim(mpas_time_integration))
       call mpas_log_write('   mpas_time_integration_order         = '//int2str(mpas_time_integration_order))
       call mpas_log_write('   mpas_dt                             = '//int2str(int(mpas_dt)))
       call mpas_log_write('   mpas_split_dynamics_transport       = '//log2str(mpas_split_dynamics_transport))
       call mpas_log_write('   mpas_number_of_sub_steps            = '//int2str(mpas_number_of_sub_steps))
       call mpas_log_write('   mpas_dynamics_split_steps           = '//int2str(mpas_dynamics_split_steps))
       call mpas_log_write('   mpas_h_mom_eddy_visc2               = '//int2str(int(mpas_h_mom_eddy_visc2)))
       call mpas_log_write('   mpas_h_mom_eddy_visc4               = '//int2str(int(mpas_h_mom_eddy_visc4)))
       call mpas_log_write('   mpas_v_mom_eddy_visc2               = '//int2str(int(mpas_v_mom_eddy_visc2)))
       call mpas_log_write('   mpas_h_theta_eddy_visc2             = '//int2str(int(mpas_h_theta_eddy_visc2)))
       call mpas_log_write('   mpas_h_theta_eddy_visc4             = '//int2str(int(mpas_h_theta_eddy_visc4)))
       call mpas_log_write('   mpas_v_theta_eddy_visc2             = '//int2str(int(mpas_v_theta_eddy_visc2)))
       call mpas_log_write('   mpas_horiz_mixing                   = '//trim(mpas_horiz_mixing))
       call mpas_log_write('   mpas_len_disp                       = '//int2str(int(mpas_len_disp)))
       call mpas_log_write('   mpas_visc4_2dsmag                   = '//int2str(int(mpas_visc4_2dsmag)))
       call mpas_log_write('   mpas_del4u_div_factor               = '//int2str(int(mpas_del4u_div_factor)))
       call mpas_log_write('   mpas_w_adv_order                    = '//int2str(mpas_w_adv_order))
       call mpas_log_write('   mpas_theta_adv_order                = '//int2str(mpas_theta_adv_order))
       call mpas_log_write('   mpas_scalar_adv_order               = '//int2str(mpas_scalar_adv_order))
       call mpas_log_write('   mpas_u_vadv_order                   = '//int2str(mpas_u_vadv_order))
       call mpas_log_write('   mpas_w_vadv_order                   = '//int2str(mpas_w_vadv_order))
       call mpas_log_write('   mpas_theta_vadv_order               = '//int2str(mpas_theta_vadv_order))
       call mpas_log_write('   mpas_scalar_vadv_order              = '//int2str(mpas_scalar_vadv_order))
       call mpas_log_write('   mpas_scalar_advection               = '//log2str(mpas_scalar_advection))
       call mpas_log_write('   mpas_positive_definite              = '//log2str(mpas_positive_definite))
       call mpas_log_write('   mpas_monotonic                      = '//log2str(mpas_monotonic))
       call mpas_log_write('   mpas_coef_3rd_order                 = '//int2str(int(mpas_coef_3rd_order)))
       call mpas_log_write('   mpas_smagorinsky_coef               = '//int2str(int(mpas_smagorinsky_coef)))
       call mpas_log_write('   mpas_mix_full                       = '//log2str(mpas_mix_full))
       call mpas_log_write('   mpas_smdiv                          = '//int2str(int(mpas_smdiv)))
       call mpas_log_write('   mpas_apvm_upwinding                 = '//int2str(int(mpas_apvm_upwinding)))
       call mpas_log_write('   mpas_h_ScaleWithMesh                = '//log2str(mpas_h_ScaleWithMesh))
       call mpas_log_write('   mpas_zd                             = '//int2str(int(mpas_zd)))
       call mpas_log_write('   mpas_xnutr                          = '//int2str(int(mpas_xnutr)))
       call mpas_log_write('   mpas_cam_coef                       = '//int2str(int(mpas_cam_coef)))
       call mpas_log_write('   mpas_cam_damping_levels             = '//int2str(mpas_cam_damping_levels))
       call mpas_log_write('   mpas_rayleigh_damp_u                = '//log2str(mpas_rayleigh_damp_u))
       call mpas_log_write('   mpas_rayleigh_damp_u_timescale_days = '//int2str(int(mpas_rayleigh_damp_u_timescale_days)))
       call mpas_log_write('   mpas_number_rayleigh_damp_u_levels  = '//int2str(mpas_number_rayleigh_damp_u_levels))
       call mpas_log_write('   mpas_epssm_minimum                  = '//int2str(int(mpas_epssm_minimum)))
       call mpas_log_write('   mpas_epssm_maximum                  = '//int2str(int(mpas_epssm_maximum)))
       call mpas_log_write('   mpas_epssm_transition_bottom_z      = '//int2str(int(mpas_epssm_transition_bottom_z)))
       call mpas_log_write('   mpas_epssm_transition_top_z         = '//int2str(int(mpas_epssm_transition_top_z)))
       call mpas_log_write('   mpas_apply_lbcs                     = '//log2str(mpas_apply_lbcs))
       call mpas_log_write('   mpas_lbc_w                          = '//trim(mpas_lbc_w))
       call mpas_log_write('   mpas_pio_num_iotasks                = '//int2str(mpas_pio_num_iotasks))
       call mpas_log_write('   mpas_pio_stride                     = '//int2str(mpas_pio_stride))
       call mpas_log_write('   mpas_jedi_da                        = '//log2str(mpas_jedi_da))
       call mpas_log_write('   mpas_block_decomp_file_prefix       = '//trim(mpas_block_decomp_file_prefix))
       call mpas_log_write('   mpas_do_restart                     = '//log2str(mpas_do_restart))
       call mpas_log_write('   mpas_print_global_minmax_vel        = '//log2str(mpas_print_global_minmax_vel))
       call mpas_log_write('   mpas_print_detailed_minmax_vel      = '//log2str(mpas_print_detailed_minmax_vel))
       call mpas_log_write('   mpas_print_global_minmax_sca        = '//log2str(mpas_print_global_minmax_sca))
       call mpas_log_write('   mpas_print_global_minmax_tend_ps    = '//log2str(mpas_print_global_minmax_tend_ps))
       call mpas_log_write('   mpas_print_detailed_minmax_tend_ps  = '//log2str(mpas_print_detailed_minmax_tend_ps))
       call mpas_log_write('   mpas_sfc_albedo                     = '//log2str(mpas_sfc_albedo))
       call mpas_log_write('   mpas_frac_seaice                    = '//log2str(mpas_frac_seaice))
       call mpas_log_write('   mpas_lsm_scheme                     = '//trim(mpas_lsm_scheme))
       call mpas_log_write('   mpas_input_soil_temperature_lag     = '//trim(int2str(mpas_input_soil_temperature_lag)))
       call mpas_log_write('   mpas_noznlev                        = '//trim(int2str(mpas_noznlev)))
       call mpas_log_write('----------------------------- stochastic physics namelist -------------------------------')
       call mpas_log_write('   do_sppt                             = '//log2str(mpas_do_sppt))
       call mpas_log_write('   do_skeb                             = '//log2str(mpas_do_skeb))
       call mpas_log_write('   mpas_spptint                        = '//int2str(mpas_spptint))
       call mpas_log_write('   mpas_sppt_1                         = '//int2str(int(mpas_sppt_1)))
       call mpas_log_write('   mpas_sppt_2                         = '//int2str(int(mpas_sppt_2)))
       call mpas_log_write('   mpas_sppt_3                         = '//int2str(int(mpas_sppt_3)))
       call mpas_log_write('   mpas_sppt_tau_1                     = '//int2str(int(mpas_sppt_tau_1)))
       call mpas_log_write('   mpas_sppt_tau_2                     = '//int2str(int(mpas_sppt_tau_2)))
       call mpas_log_write('   mpas_sppt_tau_3                     = '//int2str(int(mpas_sppt_tau_3)))
       call mpas_log_write('   mpas_sppt_lscale_1                  = '//int2str(int(mpas_sppt_lscale_1)))
       call mpas_log_write('   mpas_sppt_lscale_2                  = '//int2str(int(mpas_sppt_lscale_2)))
       call mpas_log_write('   mpas_sppt_lscale_3                  = '//int2str(int(mpas_sppt_lscale_3)))
       call mpas_log_write('   mpas_sppt_logit                     = '//log2str(mpas_sppt_logit))
       call mpas_log_write('   mpas_sppt_sfclimit                  = '//log2str(mpas_sppt_sfclimit))
       call mpas_log_write('   mpas_iseed_sppt1                    = '//trim(mpas_iseed_sppt1))
       call mpas_log_write('   mpas_iseed_sppt2                    = '//trim(mpas_iseed_sppt1))
       call mpas_log_write('   mpas_iseed_sppt3                    = '//trim(mpas_iseed_sppt1))
       call mpas_log_write('   mpas_sppt_hgt_top1                  = '//int2str(int(mpas_sppt_hgt_top1)))
       call mpas_log_write('   mpas_sppt_hgt_top2                  = '//int2str(int(mpas_sppt_hgt_top2)))
       call mpas_log_write('   mpas_sppt_stochini                  = '//log2str(mpas_stochini))
    end if
 end subroutine read_mpas_namelist
!> ########################################################################################
 !>
 !> \brief  Returns global coordinate arrays
 !> \author Michael Duda
 !> \date   22 August 2019
 !> \details
 !>  This routine returns on all tasks arrays of latitude, longitude, and cell
 !>  area for all (global) cells.
 !>
 !>  It is assumed that latCellGlobal, lonCellGlobal, and areaCellGlobal have
 !>  been allocated by the caller with a size equal to the global number of
 !>  cells in the mesh.
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 subroutine ufs_mpas_get_global_coords(latCellGlobal, lonCellGlobal, areaCellGlobal)
   use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_get_dimension, mpas_pool_get_array
   use mpas_derived_types, only : mpas_pool_type
   use mpas_kind_types,    only : RKIND
   use mpas_dmpar,         only : mpas_dmpar_sum_int, mpas_dmpar_max_real_array
   use module_mpas_config, only : nCellsSolve, latCell, lonCell
   use mpas_log,           only : mpas_log_write
   use mpas_derived_types, only : MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT

   real (kind=RKIND), dimension(:), intent(out) :: latCellGlobal
   real (kind=RKIND), dimension(:), intent(out) :: lonCellGlobal
   real (kind=RKIND), dimension(:), intent(out) :: areaCellGlobal

   integer :: iCell

   integer, dimension(:), pointer :: indexToCellID

   type (mpas_pool_type), pointer :: meshPool
   integer :: nCellsGlobal,ierr

   real (kind=RKIND), dimension(:), pointer :: areaCell
   real (kind=RKIND), dimension(:), pointer :: temp

   character(len=*), parameter :: subname = 'ufs_mpas_io::ufs_mpas_get_global_coords'


   call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh', meshPool)
   call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
   call mpas_pool_get_array(meshPool, 'indexToCellID', indexToCellID)
   call mpas_pool_get_array(meshPool, 'latCell', latCell)
   call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
   call mpas_pool_get_array(meshPool, 'areaCell', areaCell)

   call mpas_dmpar_sum_int(domain_ptr % dminfo, nCellsSolve, nCellsGlobal)

   ! check: size(latCellGlobal) ?= nCellsGlobal
   allocate(temp(nCellsGlobal), stat=ierr)
   if ( ierr /= 0 ) then
      call mpas_log_write(subname // " failed to allocate temp array", messageType=MPAS_LOG_CRIT)
   endif

   !
   ! latCellGlobal
   !
   temp(:) = -huge(temp(0))
   do iCell=1,nCellsSolve
      temp(indexToCellID(iCell)) = latCell(iCell)
   end do

   call mpas_dmpar_max_real_array(domain_ptr % dminfo, nCellsGlobal, temp, latCellGlobal)

   !
   ! lonCellGlobal
   !
   temp(:) = -huge(temp(0))
   do iCell=1,nCellsSolve
      temp(indexToCellID(iCell)) = lonCell(iCell)
   end do

   call mpas_dmpar_max_real_array(domain_ptr % dminfo, nCellsGlobal, temp, lonCellGlobal)

   !
   ! areaCellGlobal
   !
   temp(:) = -huge(temp(0))
   do iCell=1,nCellsSolve
      temp(indexToCellID(iCell)) = areaCell(iCell)
   end do

   call mpas_dmpar_max_real_array(domain_ptr % dminfo, nCellsGlobal, temp, areaCellGlobal)

   deallocate(temp)

 end subroutine ufs_mpas_get_global_coords

 !> ########################################################################################
 !>
 !> \brief  Returns global mesh dimensions
 !> \author Michael Duda
 !> \date   22 August 2019
 !> \details
 !>  This routine returns on all tasks the number of global cells, edges,
 !>  vertices, maxEdges, vertical layers, and the maximum number of cells owned by any task.
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 subroutine ufs_mpas_get_global_dims(nCellsGlobal, nEdgesGlobal, nVerticesGlobal, maxEdges,&
      nVertLevels, maxNCells)
   use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_get_dimension
   use mpas_derived_types, only : mpas_pool_type
   use mpas_dmpar,         only : mpas_dmpar_sum_int, mpas_dmpar_max_int
   use module_mpas_config, only : nCellsSolve, nEdgesSolve, nVerticesSolve

   integer, intent(out) :: nCellsGlobal
   integer, intent(out) :: nEdgesGlobal
   integer, intent(out) :: nVerticesGlobal
   integer, intent(out) :: maxEdges
   integer, intent(out) :: nVertLevels
   integer, intent(out) :: maxNCells

   integer, pointer :: maxEdgesLocal
   integer, pointer :: nVertLevelsLocal

   type (mpas_pool_type), pointer :: meshPool

   call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh', meshPool)
   call mpas_pool_get_dimension(meshPool, 'nCellsSolve', nCellsSolve)
   call mpas_pool_get_dimension(meshPool, 'nEdgesSolve', nEdgesSolve)
   call mpas_pool_get_dimension(meshPool, 'nVerticesSolve', nVerticesSolve)
   call mpas_pool_get_dimension(meshPool, 'maxEdges', maxEdgesLocal)
   call mpas_pool_get_dimension(meshPool, 'nVertLevels', nVertLevelsLocal)

   call mpas_dmpar_sum_int(domain_ptr % dminfo, nCellsSolve, nCellsGlobal)
   call mpas_dmpar_sum_int(domain_ptr % dminfo, nEdgesSolve, nEdgesGlobal)
   call mpas_dmpar_sum_int(domain_ptr % dminfo, nVerticesSolve, nVerticesGlobal)

   maxEdges = maxEdgesLocal
   nVertLevels = nVertLevelsLocal

   call mpas_dmpar_max_int(domain_ptr % dminfo, nCellsSolve, maxNCells)

 end subroutine ufs_mpas_get_global_dims

 !> ########################################################################################
  !>
  !> \brief  Computes local unit north, east, and edge-normal vectors
  !> \author Michael Duda
  !> \date   15 January 2020
  !> \details
  !>  This routine computes the local unit north and east vectors at all cell
  !>  centers, storing the resulting fields in the mesh pool as 'north' and
  !>  'east'. It also computes the edge-normal unit vectors by calling
  !>  the mpas_initialize_vectors routine. Before this routine is called,
  !>  the mesh pool must contain 'latCell' and 'lonCell' fields that are valid
  !>  for all cells (not just solve cells), plus any fields that are required
  !>  by the mpas_initialize_vectors routine.
  !>
  !> \update: Dustin Swales April 2025 - Modified for use in UWM
  !>
  !> ########################################################################################
 subroutine ufs_mpas_compute_unit_vectors()
   use mpas_pool_routines,     only : mpas_pool_get_subpool, mpas_pool_get_dimension, mpas_pool_get_array
   use mpas_derived_types,     only : mpas_pool_type
   use mpas_kind_types,        only : RKIND
   use mpas_vector_operations, only : mpas_initialize_vectors
   use module_mpas_config,     only : latCell, lonCell
   
   type (mpas_pool_type), pointer :: meshPool
   real(kind=RKIND), dimension(:,:), pointer :: east, north
   integer, pointer :: nCells
   integer :: iCell

   call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh', meshPool)
   call mpas_pool_get_dimension(meshPool, 'nCells', nCells)
   call mpas_pool_get_array(meshPool, 'latCell', latCell)
   call mpas_pool_get_array(meshPool, 'lonCell', lonCell)
   call mpas_pool_get_array(meshPool, 'east', east)
   call mpas_pool_get_array(meshPool, 'north', north)

   do iCell = 1, nCells
      east(1,iCell) = -sin(lonCell(iCell))
      east(2,iCell) =  cos(lonCell(iCell))
      east(3,iCell) =  0.0_RKIND

      ! Normalize
      east(1:3,iCell) = east(1:3,iCell) / sqrt(sum(east(1:3,iCell) * east(1:3,iCell)))

      north(1,iCell) = -cos(lonCell(iCell))*sin(latCell(iCell))
      north(2,iCell) = -sin(lonCell(iCell))*sin(latCell(iCell))
      north(3,iCell) =  cos(latCell(iCell))

      ! Normalize
      north(1:3,iCell) = north(1:3,iCell) / sqrt(sum(north(1:3,iCell) * north(1:3,iCell)))

   end do

   call mpas_initialize_vectors(meshPool)

 end subroutine ufs_mpas_compute_unit_vectors

 !> ########################################################################################
 !> Helper routine to convert timestamp
 !>
 !> ########################################################################################
 subroutine create_file_timeStamp(curr_time,timeStampOutFile)
   use esmf
   use mpas_derived_types,  only : MPAS_Time_Type
   implicit none
   type (MPAS_Time_type),  intent(in ) :: curr_time
   character(len=StrKIND), intent(out) :: timeStampOutFile
   integer :: YY,MM,DD,H,M,S,S_n,S_d,ierr
   character(len=4) :: yy_str
   character(len=2) :: mm_str, dd_str, h_str, m_str, s_str

   call ESMF_TimeGet(curr_time % t, YY=YY, MM=MM, DD=DD, H=H, M=M, S=S, Sn=S_n, Sd=S_d, rc=ierr)
   write(yy_str, '(I4)') YY
   write(mm_str, '(I2.2)') MM
   write(dd_str, '(I2.2)') DD
   write(h_str,  '(I2.2)') H
   write(m_str,  '(I2.2)') M
   write(s_str,  '(I2.2)') S
   timeStampOutFile = yy_str//'-'//mm_str//'-'//dd_str//'_'//h_str//'.'//m_str//'.'//s_str

 end subroutine create_file_timeStamp
 
end module ufs_mpas_subdriver
