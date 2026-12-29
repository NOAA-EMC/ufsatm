! ###########################################################################################
!> \file atmos_model.F90
!>  Driver for the UFS ATMospheric model with MPAS dynamical core and CCPP Physics.
!>  Contains routines to advance the atmospheric model state by one forecast time step.
!>
! ###########################################################################################
module atmos_model_mod
  use esmf
  use mpi_f08
  ! MPAS 
  use MPAS_typedefs,         only : MPAS_kind_phys => kind_phys
  use mpas_kind_types,       only : RKIND, R8KIND
  use ufs_mpas_constituents, only : constituent_name, is_water_species, constituent_type
  ! CCPP
  use CCPP_data,             only : control      => GFS_control
  use CCPP_data,             only : diag         => GFS_intdiag
  use CCPP_data,             only : interstitial => GFS_interstitial
  use CCPP_data,             only : grid         => GFS_grid
  use CCPP_data,             only : tbd          => GFS_tbd
  use CCPP_data,             only : surface      => GFS_sfcprop
  use CCPP_data,             only : statein      => GFS_statein
  use CCPP_data,             only : stateout     => GFS_stateout
  use CCPP_data,             only : cldprop      => GFS_cldprop
  use CCPP_data,             only : radiation    => GFS_radtend
  use CCPP_data,             only : coupling     => GFS_coupling
  use CCPP_driver,           only : ccpp_suite
  use CCPP_driver,           only : CCPP_step
  ! MPAS
  use mpas_log,              only : mpas_log_write
  use mpas_derived_types,    only : MPAS_LOG_CRIT
  ! UFSATM
  use module_mpas_config,    only : ic_filename, invariant_filename, lbc_filename, oro_filename, nCellsSolve, nCellsGlobal
  use module_mpas_config,    only : stream_list_history, stream_list_restart, stream_list_diag, stream_list_mpasout
  use module_mpas_config,    only : warm_start
  use module_mpas_config,    only : restart_run, restart_filename, restart_phys_filename
  use module_mpas_config,    only : lonCell, latCell, areaCellGlobal
  use module_mpas_config,    only : mpas_errfile_funit, mpas_errfilename
  use module_mpas_config,    only : mpas_logfile_funit, mpas_logfilename
  use module_mpas_config,    only : nml_filename, nml_funit
  use module_mpas_config,    only : tracer_funit, tracer_filename, constituents_file
  use module_mpas_config,    only : pi, dt_atmos, fcst_ntasks
#ifdef _OPENMP
  use omp_lib
#endif
  implicit none

  ! Day of year. Surface properties are updated daily using this time index.
  integer :: doyc

  private

  public :: dycore_only
  public :: phys_diag
  public :: atmos_control_type
  public :: atmos_model_init
  public :: atmos_model_end
  public :: atmos_model_radiation_physics
  public :: atmos_model_microphysics
  public :: atmos_model_dynamics
  public :: update_atmos_model_state
  public :: atmos_model_output

  !> #########################################################################################
  !> Type containing information on MPAS enabled UFSATM forecast.
  !>
  !> #########################################################################################
  type atmos_control_type
     logical          :: isAtCapTime ! true if currTime is at the cap driverClock's currTime
     integer          :: nblks      ! Number of physics blocks.
     type(ESMF_Time)  :: CurrTime, StartTime, StopTime
     type(ESMF_TimeInterval) :: timeStep
  end type atmos_control_type

  ! Index map between MPAS tracers and UFS constituents
  integer, dimension(:), pointer :: mpas_from_ufs_cnst => null() ! indices into UFS constituent array
  ! Index map between UFS tracers and MPAS constituents
  integer, dimension(:), pointer :: ufs_from_mpas_cnst => null() ! indices into MPAS tracers array

  ! Namelist
  integer :: blocksize        = 1
  logical :: dycore_only      = .false.
  logical :: debug            = .false.
  logical :: regional         = .false.
  logical :: phys_diag        = .false.

  namelist /atmos_model_nml/ blocksize, dycore_only, phys_diag, debug, ccpp_suite, ic_filename, &
       lbc_filename, oro_filename, regional, stream_list_history, stream_list_restart,          &
       stream_list_diag, stream_list_mpasout, constituents_file, warm_start, invariant_filename,&
       restart_run, restart_filename, restart_phys_filename

  ! Component Timers. Always 64-bit, 32-bit is too coarse for MPI_Wtime().
  real(R8KIND) :: setupClock = 0., atmiClock = 0., radClock = 0., physClock = 0., &
                  mpasClock = 0., mpClock = 0., outClock = 0.
  ! MPAS-CCPP coupling timers
  real(R8KIND) :: toPhysClock = 0., fromPhysClock = 0., toMpClock = 0., fromMpClock = 0., &
                  sfcClock = 0., diagClock = 0., physRstClock = 0.

contains
  !> #########################################################################################
  !> Procedure to initialize UWM ATMosphere with MPAS dynamical core.
  !>
  !> - Read in ATMosphere namelist
  !> - Initialize MPAS framework
  !> - Read in MPAS namelist
  !> - Initialize MPAS dynamical core
  !>   - Read in MPAS initial conditions
  !> - Read in physics namelist
  !> - Initialize CCPP framework
  !> - Initialize CCPP Physics
  !>
  !> #########################################################################################
  subroutine atmos_model_init(Atmos, mpicomm, calendar, CurrTime, StartTime, StopTime)
    use ufs_mpas_subdriver,     only : ufs_mpas_init
    use ufs_mpas_io_cold,       only : ufs_mpas_open_init, ufs_mpas_open_oro, ufs_mpas_open_invariant
    use ufs_mpas_io_restart,    only : ufs_mpas_open_restart
    use ufs_mpas_io_phys_restart, only : ufs_mpas_read_phys_restart
    use ufs_mpas_io_lbc,        only : ufs_mpas_init_lbc
    use ufs_mpas_io,            only : ufs_mpas_landuse_read
    use ufs_mpas_io_mpasout,    only : ufs_mpas_init_mpasout
    use atmos_coupling_mod,     only : ufs_mpas_to_physics, ufs_mpas_grid_to_physics, ufs_mpas_sfc_to_physics
    use atmos_coupling_mod,     only : ufs_mpas_landuse_update, ufs_mpas_gwd_to_physics, ufs_mpas_surface_update
    use atmos_coupling_mod,     only : ufs_mpas_sfc_rad_update
    use atmos_coupling_mod,     only : ufs_mpas_reference_pressure, ufs_mpas_warm_start_to_physics
    use MPAS_init,              only : MPAS_initialize

    ! Arguments
    type(atmos_control_type), intent(inout) :: Atmos
    type(MPI_Comm),           intent(in   ) :: mpicomm
    character(17),            intent(in   ) :: calendar
    type(ESMF_Time),          intent(in   ) :: CurrTime, StartTime, StopTime

    ! Locals
    integer :: ierr,  rc, dt_dyn, dt_phys
    integer :: times(6), timee(6), ttime,  nthrds, me, master, nlevs
    integer :: logUnits(2)=-1
    ! Horizontal-resolution proxy (lonr/latr) and dycore-neutral reference pressure
    ! profile (p_ref) for UGWPv1 under MPAS; see the block below and MPAS_init.F90.
    ! p_ref is built in MPAS's own RKIND (matching ufs_mpas_reference_pressure) and
    ! converted to CCPP's kind_phys only at the MPAS_initialize() call.
    integer :: lonr, latr
    real(RKIND), allocatable :: p_ref(:)
    logical :: file_exists
    real(R8KIND) :: start_time, stop_time
    integer              :: nConstituents   !< Number of constituents (tracers).
    integer              :: nwat            !< number of hydrometeors in dcyore (including water vapor)
    integer              :: bdat(8)         !< model begin date in GFS format   (same as idat)
    integer              :: cdat(8)         !< model current date in GFS format (same as jdat)
    integer              :: nblks           !< Number of data (physics) blocks
    integer, pointer     :: blksz(:)        !< Block size for  data blocking (default blksz(1)=[nCells])
    logical              :: restart         !< flag whether this is a coldstart (.false.) or a warmstart/restart (.true.)
    integer              :: nlbc            !< Number of LBC files for simulation
    character(len=:), pointer, dimension(:) :: input_nml_file => null()
    character(len=*), parameter :: subname = 'atmos_model::atmos_model_init'
    character(len=64) :: phys_restart_time, curr_time_stamp

    ! Start timer for this procedure (init).
    start_time = MPI_Wtime()

    ! Set MPI bookeeping parameters.
    master = 0
    call MPI_Comm_rank(MPI_COMM_WORLD, me, ierr)

    ! Open log files.
    if ( me == master) then
       open(newunit=mpas_logfile_funit, file=trim(mpas_logfilename), action='write', status='unknown')
       open(newunit=mpas_errfile_funit, file=trim(mpas_errfilename), action='write', status='unknown')
       logunits(1) = mpas_logfile_funit
       logunits(2) = mpas_errfile_funit
    endif

    ! Set atmospheric model time.
    Atmos % isAtCapTime = .false.
    Atmos % StartTime = StartTime
    Atmos % CurrTime  = CurrTime
    Atmos % StopTime  = StopTime

    dt_phys = real(dt_atmos)

    ! Get forecast start/stop times (year/month/day/hour/minute/second)
    call ESMF_TimeIntervalGet(StopTime-StartTime, s=ttime, rc=rc)
    call ESMF_TimeGet (StartTime, YY=times(1),MM=times(2),DD=times(3),H=times(4),M=times(5),S=times(6),rc=rc)
    call ESMF_TimeGet (StopTime,  YY=timee(1),MM=timee(2),DD=timee(3),H=timee(4),M=timee(5),S=timee(6),rc=rc)

    ! Set forecast time interval
    call ESMF_TimeIntervalSet(Atmos % timeStep, s=dt_atmos, rc=rc)

    !
    ! Read in ATMosphere namelist (master processor only)
    !
    if ( me == master) then
       inquire(file = trim(nml_filename), exist=file_exists)
       if (file_exists) then
          open(newunit=nml_funit,file=trim(nml_filename),status='unknown')
          read(nml_funit, nml=atmos_model_nml, iostat=ierr)
          if (ierr/=0) then
             print*,'ERROR: When Reading in ATM Namelist'
             stop
          endif
       endif
    end if

    ! Number of LBC files
    nlbc = size(lbc_filename)

    ! Broadcast ATMosphere namelist to all processors.
    call mpi_barrier(mpicomm, ierr)
    call mpi_bcast(regional,            1,                        MPI_LOGICAL,   master, mpicomm, ierr)
    call mpi_bcast(dycore_only,         1,                        MPI_LOGICAL,   master, mpicomm, ierr)
    call mpi_bcast(debug,               1,                        MPI_LOGICAL,   master, mpicomm, ierr)
    call mpi_bcast(phys_diag,           1,                        MPI_LOGICAL,   master, mpicomm, ierr)
    call mpi_bcast(ccpp_suite,          len(ccpp_suite),          MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(blocksize,           1,                        MPI_INTEGER,   master, mpicomm, ierr)
    call mpi_bcast(ic_filename,         len(ic_filename),         MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(invariant_filename,  len(invariant_filename),  MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(lbc_filename,        len(lbc_filename)*nlbc,   MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(oro_filename,        len(oro_filename),        MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(stream_list_history, len(stream_list_history), MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(stream_list_restart, len(stream_list_restart), MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(stream_list_diag,    len(stream_list_diag),    MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(stream_list_mpasout, len(stream_list_mpasout), MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(warm_start,          1,                        MPI_LOGICAL,   master, mpicomm, ierr)
    call mpi_bcast(restart_run,         1,                        MPI_LOGICAL,   master, mpicomm, ierr)
    call mpi_bcast(restart_filename,    len(restart_filename),    MPI_CHARACTER, master, mpicomm, ierr)
    call mpi_bcast(restart_phys_filename, len(restart_phys_filename), MPI_CHARACTER, master, mpicomm, ierr)

    ! A restart continues a forecast; a warm start begins a new one from an mpasout file.
    if (warm_start .and. restart_run) then
       print*,'ERROR: warm_start and restart_run cannot both be .true. in atmos_model_nml'
       stop
    end if

    ! Restart: the MPAS clock starts at the restart time, the current time of the model clock
    ! (start time + fhrot in model_configure). The CCPP forecast hour and time step count
    ! (control%fhour, control%kdt) still count from the initial time (bdat, below).
    if (restart_run) then
       if (CurrTime <= StartTime) then
          print*,'ERROR: restart_run = .true. but the model clock starts at its start time;', &
                 ' set fhrot in model_configure to the restart forecast hour'
          stop
       end if
       call ESMF_TimeIntervalGet(StopTime-CurrTime, s=ttime, rc=rc)
       call ESMF_TimeGet (CurrTime, YY=times(1),MM=times(2),DD=times(3),H=times(4),M=times(5),S=times(6),rc=rc)
    end if
    call mpi_bcast(constituents_file,   len(constituents_file),   MPI_CHARACTER, master, mpicomm, ierr)

    !
    ! Handle constituents (scalars/tracers) XML
    !
    call get_tracers(constituents_file, nConstituents, nwat, debug, ierr)
    if (ierr/=0) then
       print*,'ERROR: Could not parse xml file: ',constituents_file
       stop
    end if

    ! Open (PIO) MPAS Initial Condition (IC) file.
    call ufs_mpas_open_init(ierr)
    if (ierr/=0) then
       print*,'ERROR: Could not open MPAS IC file ', trim(ic_filename)
       stop
    end if

    restart = warm_start .or. restart_run
    ! Open (PIO) MPAS invariant file, which provides the mesh and the static fields.
    ! cold_start does not need invariant_filename, it has all in one file
    if (warm_start) then
       if (len_trim(invariant_filename) == 0 .or. trim(invariant_filename) == trim(ic_filename)) then
          print*,'ERROR: A warm start needs invariant_filename, different from ic_filename'
          stop
       end if
       call ufs_mpas_open_invariant(ierr)
       if (ierr/=0) then
          print*,'ERROR: Could not open MPAS invariant file ', trim(invariant_filename)
          stop
       end if
    end if

    ! Open (PIO) the restart file (dynamics). It is read in ufs_mpas_init, after the IC file,
    ! and replaces the state. The physics restart file is read below, before CCPP init.
    if (restart_run) then
       call ufs_mpas_open_restart(ierr)
       if (ierr/=0) then
          print*,'ERROR: Could not open MPAS restart file ', trim(restart_filename)
          stop
       end if
    end if

    ! Open (PIO) MPAS Lateral Boundary Condition (LBC) file.
    if (regional) then
       call ufs_mpas_init_lbc(me, master, mpicomm, ierr)
       if (ierr/=0) then
          print*,'ERROR: Could not open MPAS LBC file(s)'
          stop
       endif
    endif

    ! Open (PIO) MPAS orography file for GWD parameterization(s).
    if (trim(oro_filename) .ne. "none") then
       call ufs_mpas_open_oro(ierr)
       if (ierr/=0) then
          print*,'ERROR: Could not open MPAS Orography file'
          stop
       end if
    end if

    ! Call MPAS initialization.
    ! - Set up MPAS framework
    ! - Read in MPAS namelists
    ! - Set up MPAS logging
    ! - Read in static data, setup MPAS invariant stream
    ! - Setup physical constants used by MPAS dycore
    ! - Read in MPAS Stream_list file(s) (before the warm-start read, which uses the mpasout list)
    ! - Read in the initial conditions (and the mpasout file for a warm start)
    call ufs_mpas_init(me, master, mpicomm, nConstituents, nwat, times, timee, ttime, calendar,&
                       logUnits, mpas_from_ufs_cnst, ufs_from_mpas_cnst, debug, nlevs, dt_dyn)

    !> #########################################################################################
    !> #########################################################################################
    !> END MPAS DYCORE INITIALIZATION
    !> #########################################################################################
    !> #########################################################################################

    !> #########################################################################################
    !> #########################################################################################
    !> BEGIN CCPP PHYSICS INITIALIZATION
    !> #########################################################################################
    !> #########################################################################################
#ifdef _OPENMP
    nthrds = omp_get_max_threads()
#else
    nthrds = 1
#endif

    if (dycore_only) then
       stop_time = MPI_Wtime()
       atmiClock = atmiClock + (stop_time - start_time)
       return
    end if

    ! Number of physics blocks
    Atmos % nblks = nCellsSolve / blocksize
    if (mod(nCellsSolve, blocksize) .gt. 0) Atmos % nblks = Atmos % nblks + 1

    ! Physics block sizes.
    nblks = Atmos % nblks
    allocate(blksz(Atmos % nblks))
    blksz(:) = blocksize
    blksz(Atmos % nblks) = nCellsSolve - (Atmos % nblks - 1)*blocksize

    allocate(interstitial(nthrds+1))

    ! Update time (UFS specific time formatting array)
    bdat(:) = 0
    call ESMF_TimeGet (StartTime, YY=bdat(1),MM=bdat(2),DD=bdat(3),H=bdat(5),M=bdat(6),S=bdat(7),rc=rc)
    cdat(:) = 0
    call ESMF_TimeGet (CurrTime,  YY=cdat(1),MM=cdat(2),DD=cdat(3),H=cdat(5),M=cdat(6),S=cdat(7),rc=rc)

    ! Reference vertical pressure profile for UGWPv1. Must be built before
    ! MPAS_initialize(), which is where control_initialize() consumes p_ref.
    ! Safe here: the MPAS dycore init above (ufs_mpas_init) has already populated the base
    ! state and set nlevs.
    allocate(p_ref(nlevs + 1))
    call ufs_mpas_reference_pressure(nlevs, p_ref)

    ! Horizontal-resolution proxy for the GFS physics (lonr/latr = Gaussian-grid points
    ! around the equator / pole to pole). For a quasi-uniform mesh the number of cells
    ! around the equator is sqrt(pi*N): 359 for x1.40962 (120 km). Undefined for
    ! variable-resolution meshes. Consumed by control_initialize via gnx/gny.
    lonr = nint(sqrt(pi * real(nCellsGlobal, kind=MPAS_kind_phys)))
    latr = lonr / 2
    if (me == master) call mpas_log_write('UGWP resolution proxy: lonr = $i, latr = $i from $i global cells', &
                                          intArgs=(/lonr, latr, nCellsGlobal/))

    ! Read in physics namelist and allocate data containers.
    call MPAS_initialize(control, diag, grid, tbd, surface, statein, stateout, cldprop, radiation,&
         coupling, me, master, mpicomm, nlevs, dt_dyn, dt_phys, nml_funit, nml_filename, bdat,    &
         cdat, nwat, fcst_ntasks, blksz, input_nml_file, constituent_name, constituent_type,      &
         restart, gnx=lonr, gny=latr, p_ref=real(p_ref, MPAS_kind_phys))

    ! Radiation intervals must be integer multiples of the physics time step.
    call check_radiation_interval('fhswr', control%fhswr, control%dtp)
    call check_radiation_interval('fhlwr', control%fhlwr, control%dtp)
    
    !> Read and initialize landuse fields needed by surface physics.
    call ufs_mpas_landuse_read(mpicomm, me, master)
    call ESMF_TimeGet(CurrTime, dayOfYear=doyc, rc=rc)

    ! Standalone MPAS skips the per-cell surface-property initialization when cycling
    ! (config_do_DAcycling): the warm-start file already holds those fields.
    ! A restart runs it: it uses only the IC file, so it sets the MPAS-side surface fields
    ! (thc, z0, sfc_emibck, mavail and xicem outside land, ...) as the continuous run did;
    ! sfc_albedo/sfc_emiss are reset from the restarted CCPP surface below.
    if (.not. warm_start) call ufs_mpas_landuse_update(doyc)
    doyc = -999

    ! Populate UFSATM data containers with MPAS "input" stream. We need to do this becuase
    ! we are calling the physics before the MPAS dynamical core.
    call ufs_mpas_grid_to_physics(grid)
    call ufs_mpas_sfc_to_physics(surface, control)
    call ufs_mpas_init_mpasout(warm_start) ! Set the invariant mpasout fields.
    call ufs_mpas_gwd_to_physics(control, surface)
    call ufs_mpas_to_physics(statein, stateout, surface, radiation, mpas_from_ufs_cnst)

    ! Warm start: copy the cycled physics state read from the mpasout file into CCPP.
    ! (After ufs_mpas_to_physics, which sets the air density used to convert the fluxes.)
    if (warm_start) call ufs_mpas_warm_start_to_physics(control, statein, surface, tbd)

    ! Restart: read the CCPP physics state over what the copies above set (surface
    ! properties, physics arrays, accumulators), before the CCPP init steps, as UFS-FV3
    ! reads its sfc_data/phy_data restart files before CCPP init.
    if (restart_run) then
       call ufs_mpas_read_phys_restart(restart_phys_filename, phys_restart_time, debug)
       call ESMF_TimeGet(CurrTime, YY=cdat(1),MM=cdat(2),DD=cdat(3),H=cdat(5),M=cdat(6),S=cdat(7),rc=rc)
       write(curr_time_stamp,'(i4.4,"-",i2.2,"-",i2.2,"_",i2.2,".",i2.2,".",i2.2)') &
            cdat(1), cdat(2), cdat(3), cdat(5), cdat(6), cdat(7)
       if (trim(phys_restart_time) /= trim(curr_time_stamp)) then
          call mpas_log_write(subname//' Physics restart file '//trim(restart_phys_filename)//' valid at '// &
                              trim(phys_restart_time)//', but the forecast restarts at '//trim(curr_time_stamp), &
                              messageType=MPAS_LOG_CRIT)
       end if
       ! sfc_albedo/sfc_emiss (passed to radiation at each step) as the continuous run set
       ! them after its last physics step, from the restarted surface state.
       call ufs_mpas_sfc_rad_update(surface, control)
    end if

    ! Register CCPP
    call CCPP_step (step="register", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
    if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP register step failed",messageType=MPAS_LOG_CRIT)

    ! Initialize the CCPP framework
    call CCPP_step (step="init", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
    if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP init step failed",messageType=MPAS_LOG_CRIT)

    ! Initialize the CCPP physics
    call CCPP_step (step="physics_init", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
    if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP physics_init step failed",messageType=MPAS_LOG_CRIT)

    ! Initialize stochastic physics pattern generation / cellular automata
    ! NOT YET IMPLEMENTED

    ! Initialize three-dimensional physics.
    ! NOT YET IMPLEMENTED

    stop_time = MPI_Wtime()
    atmiClock = atmiClock + (stop_time - start_time)
    !
  end subroutine atmos_model_init

  !> #########################################################################################
  !> Procedure to finalize atmospheric forecast.
  !>
  !> #########################################################################################
  subroutine atmos_model_end(Atmos)
    use ufs_mpas_io_lbc,     only : ufs_mpas_close_lbc
    type (atmos_control_type), intent(inout) :: Atmos
    ! Locals
    integer :: ierr
    character(len=*), parameter :: subname = 'atmos_model::atmos_model_end'

    ! Finalize the CCPP physics (not for dycore only simulations).
    if (.not. dycore_only) then
       call CCPP_step (step="final", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
       if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP final step failed",messageType=MPAS_LOG_CRIT)
    endif
    
    call write_timing_table()

    ! Close any open files
    close(unit=mpas_logfile_funit)
    close(unit=mpas_errfile_funit)
    call ufs_mpas_close_lbc()

  end subroutine atmos_model_end

  !> #########################################################################################
  !> Procedure to write the component timers to the MPAS log.
  !> Must be called by all forecast tasks (MPI reductions).
  !>
  !> #########################################################################################
  subroutine write_timing_table()
    use atmos_coupling_mod, only : haloClock
    use module_mpas_config, only : fcst_mpi_comm
    ! Locals
    integer, parameter :: nClocks = 16
    character(len=36)  :: labels(nClocks)
    real(R8KIND)       :: clocks(nClocks), cmin(nClocks), cmax(nClocks), csum(nClocks)
    character(len=128) :: msg
    integer            :: i, ntasks, ierr

    labels(1)  = 'Total runtime:'                      ; clocks(1)  = 0._R8KIND
    labels(2)  = 'Time-Step Setup:'                    ; clocks(2)  = setupClock
    labels(3)  = 'ATMosphere Initialization:'          ; clocks(3)  = atmiClock
    labels(4)  = 'CCPP Radiation:'                     ; clocks(4)  = radClock
    labels(5)  = 'CCPP Physics:'                       ; clocks(5)  = physClock
    labels(6)  = 'MPAS Dynamics:'                      ; clocks(6)  = mpasClock
    labels(7)  = 'CCPP Microphysics:'                  ; clocks(7)  = mpClock
    labels(8)  = 'MPAS Output:'                        ; clocks(8)  = outClock
    labels(9)  = 'CCPP Restart Output:'                ; clocks(9)  = physRstClock
    labels(10) = 'Coupling, MPAS to Physics:'          ; clocks(10) = toPhysClock
    labels(11) = 'Coupling, Physics to MPAS:'          ; clocks(11) = fromPhysClock
    labels(12) = 'Coupling, MPAS to Microphysics:'     ; clocks(12) = toMpClock
    labels(13) = 'Coupling, Microphysics to MPAS:'     ; clocks(13) = fromMpClock
    labels(14) = 'Coupling, Surface/Ozone Updates:'    ; clocks(14) = sfcClock
    labels(15) = 'Coupling, Diagnostics Copy:'         ; clocks(15) = diagClock
    ! Already included in "Coupling, Physics to MPAS", so not part of the total.
    labels(16) = '  Halo Exchange in Physics to MPAS:' ; clocks(16) = haloClock
    clocks(1)  = sum(clocks(2:15))

    call MPI_Comm_size(fcst_mpi_comm, ntasks, ierr)
    call MPI_Reduce(clocks, cmin, nClocks, MPI_REAL8, MPI_MIN, 0, fcst_mpi_comm, ierr)
    call MPI_Reduce(clocks, cmax, nClocks, MPI_REAL8, MPI_MAX, 0, fcst_mpi_comm, ierr)
    call MPI_Reduce(clocks, csum, nClocks, MPI_REAL8, MPI_SUM, 0, fcst_mpi_comm, ierr)

    ! Only the master task writes to the MPAS log; the reductions are only defined there.
    call MPI_Comm_rank(fcst_mpi_comm, i, ierr)
    if (i /= 0) return

    call mpas_log_write(repeat('-', 92))
    call mpas_log_write('UFSATM-MPAS Timing Information (seconds, over forecast tasks):')
    write(msg, '(a36,4a14)') ' ', 'task 0', 'min', 'mean', 'max'
    call mpas_log_write(msg)
    do i = 1, nClocks
       write(msg, '(a36,4f14.6)') labels(i), clocks(i), cmin(i), csum(i)/ntasks, cmax(i)
       call mpas_log_write(msg)
    end do
    call mpas_log_write(repeat('-', 92))

  end subroutine write_timing_table

  !> #########################################################################################
  !> Procedure to call atmospheric radiation and physics groups (CCPP).
  !>
  !> #########################################################################################
  subroutine atmos_model_radiation_physics(Atmos)
    use atmos_coupling_mod,     only : ufs_mpas_to_physics, ufs_physics_to_mpas
    use atmos_coupling_mod,     only : ufs_mpas_landuse_update, ufs_mpas_surface_update
    use atmos_coupling_mod,     only : ufs_mpas_sfc_rad_update, ufs_mpas_ozone_init
    use ufs_mpas_io_diag,       only : ufs_mpas_phys_diag
    type (atmos_control_type), intent(inout) :: Atmos
    ! Locals
    integer :: ierr
    real(R8KIND) :: start_time, stop_time
    character(len=*), parameter :: subname = 'atmos_model::atmos_model_radiation_physics'
    integer :: jdat(8), rc, doy, moy, dom
    integer :: i, k
    real(MPAS_kind_phys) :: rho1, E, Qp
    real(MPAS_kind_phys), parameter :: g = 9.80665, rd = 287.05, fv = 0.6078
 
    ! Update physics time
    jdat(:) = 0
    call ESMF_TimeGet (Atmos%CurrTime, YY=jdat(1),MM=jdat(2),DD=jdat(3),H=jdat(5),M=jdat(6),S=jdat(7),rc=rc)
    control%jdat(:) = jdat(:)

    ! Update surface properties for this day? (doyc is set to -999 in init to trigger here)
    call ESMF_TimeGet(Atmos%CurrTime, dayOfYear=doy, rc=rc)
    if (doy /= doyc) then
       call ESMF_TimeGet(Atmos%CurrTime, MM=moy, rc=rc)
       call ESMF_TimeGet(Atmos%CurrTime, DD=dom, rc=rc)
       start_time = MPI_Wtime()
       call ufs_mpas_surface_update(dom, moy, control, surface)
       stop_time = MPI_Wtime()
       sfcClock = sfcClock + (stop_time - start_time)
       doyc = doy
    endif

    ! Populate physics inputs with MPAS data.
    start_time = MPI_Wtime()
    call ufs_mpas_to_physics(statein, stateout, surface, radiation, mpas_from_ufs_cnst)
    stop_time = MPI_Wtime()
    toPhysClock = toPhysClock + (stop_time - start_time)

    ! Call CCPP Timestep_initialize Group
    start_time = MPI_Wtime()
    call CCPP_step (step="timestep_init", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
    if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP timestep_init step failed",messageType=MPAS_LOG_CRIT)
    stop_time = MPI_Wtime()
    setupClock = setupClock + (stop_time - start_time)

    ! Initialize prognostic ozone tracer. Not needed for restart, since o3mmr comes from restart files.
    ! DJS2026: UFS-MPAS ICs should include ozone?
    if (control%first_time_step .and. .not. control%restart) then
       start_time = MPI_Wtime()
       call ufs_mpas_ozone_init(control, tbd, statein, stateout, mpas_from_ufs_cnst)
       stop_time = MPI_Wtime()
       sfcClock = sfcClock + (stop_time - start_time)
    end if
    
    ! Call CCPP Radiation Group
    start_time = MPI_Wtime()
    if (control%lsswr .or. control%lslwr) then
       call CCPP_step (step="radiation", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
       if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP radiation step failed",messageType=MPAS_LOG_CRIT)
    endif
    stop_time = MPI_Wtime()
    radClock = radClock + (stop_time - start_time)
    ! Call CCPP Physics Group
    start_time = MPI_Wtime()
    call CCPP_step (step="physics", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
    if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP physics step failed",messageType=MPAS_LOG_CRIT)
    stop_time = MPI_Wtime()
    physClock = physClock + (stop_time - start_time)

    ! Update radiative surface properties from LSM
    start_time = MPI_Wtime()
    call ufs_mpas_sfc_rad_update(surface, control)
    stop_time = MPI_Wtime()
    sfcClock = sfcClock + (stop_time - start_time)

    ! Populate MPAS pools with physics data (for diagnostics).
    start_time = MPI_Wtime()
    call ufs_mpas_phys_diag(statein, control, radiation, diag, tbd, surface, coupling)
    stop_time = MPI_Wtime()
    diagClock = diagClock + (stop_time - start_time)

    ! Prepare MPAS dycore inputs with CCPP physics outputs.
    start_time = MPI_Wtime()
    call ufs_physics_to_mpas(stateout, mpas_from_ufs_cnst)
    stop_time = MPI_Wtime()
    fromPhysClock = fromPhysClock + (stop_time - start_time)

  end subroutine atmos_model_radiation_physics

  !> #########################################################################################
  !> Procedure to call atmospheric dynamics (MPAS).
  !>
  !> #########################################################################################
  subroutine atmos_model_dynamics(Atmos)
    use ufs_mpas_subdriver, only : ufs_mpas_run

    type (atmos_control_type), intent(inout) :: Atmos

    ! Call MPAS dycore
    call ufs_mpas_run(mpasClock, debug)

  end subroutine atmos_model_dynamics

  !> #########################################################################################
  !> Procedure to call microphysics group (CCPP).
  !>
  !> #########################################################################################
  subroutine atmos_model_microphysics(Atmos)
    use atmos_coupling_mod, only : ufs_mpas_to_microphysics, ufs_microphysics_to_mpas
    type (atmos_control_type), intent(inout) :: Atmos
    ! Locals
    integer :: ierr
    character(len=*), parameter :: subname = 'atmos_model::atmos_model_microphysics'
    real(R8KIND) :: start_time, stop_time

    ! Prepare CCPP microphysics inputs with MPAS dycore outputs.
    start_time = MPI_Wtime()
    call ufs_mpas_to_microphysics(stateout, statein, mpas_from_ufs_cnst)
    stop_time = MPI_Wtime()
    toMpClock = toMpClock + (stop_time - start_time)

    ! Call CCPP Microphysics Group
    ! NOT YET IMPLEMENTED in SDF
    start_time = MPI_Wtime()
    call CCPP_step (step="microphysics", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
    if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP microphysics step failed",messageType=MPAS_LOG_CRIT)
    stop_time = MPI_Wtime()
    mpClock = mpClock + (stop_time - start_time)

    ! Call CCPP Timestep_final Group
    start_time = MPI_Wtime()
    call CCPP_step (step="timestep_final", nblks=Atmos % nblks, ierr=ierr, dycore='mpas')
    if (ierr/=0) call mpas_log_write(subname // " ERROR: Call to CCPP timestep_final step failed",messageType=MPAS_LOG_CRIT)
    stop_time = MPI_Wtime()
    setupClock = setupClock + (stop_time - start_time)

    ! Prepare MPAS dycore inputs with CCPP physics outputs.
    start_time = MPI_Wtime()
    call ufs_microphysics_to_mpas(stateout, mpas_from_ufs_cnst)
    stop_time = MPI_Wtime()
    fromMpClock = fromMpClock + (stop_time - start_time)

    control % first_time_step = .false.

  end subroutine atmos_model_microphysics

  !> #########################################################################################
  !> Procedure to advance the model forecast time
  !>
  !> #########################################################################################
  subroutine update_atmos_model_state(Atmos)
    type (atmos_control_type), intent(inout) :: Atmos
    character(len=*), parameter :: subname = 'atmos_model::update_atmos_model_state'

    ! Advance time
    Atmos % CurrTime = Atmos % CurrTime + Atmos % TimeStep

  end subroutine update_atmos_model_state

  !> #########################################################################################
  !> Procedure to call MPAS native I/O procedures.
  !>
  !> #########################################################################################
  subroutine atmos_model_output(Atmos)
    use ufs_mpas_io_diag,    only : ufs_mpas_phys_diag
    use ufs_mpas_io_mpasout, only : ufs_mpas_fill_mpasout
    use ufs_mpas_subdriver,  only : ufs_mpas_write_streams, ufs_mpas_mpasout_due
    use ufs_mpas_subdriver,  only : ufs_mpas_history_due, ufs_mpas_restart_due
    use ufs_mpas_io_phys_restart, only : ufs_mpas_write_phys_restart
    type (atmos_control_type), intent(inout) :: Atmos
    character(len=*), parameter :: subname = 'atmos_model::atmos_model_output'
    character(len=64) :: timestamp
    real(R8KIND) :: start_time, stop_time
    if (.not. dycore_only) then
       start_time = MPI_Wtime()
       call ufs_mpas_phys_diag(statein, control, radiation, diag, tbd, surface, coupling)
       ! Copy the CCPP land-surface/PBL state into the MPAS pools before writing a history
       ! (output) or mpasout (da_state) file
       if (ufs_mpas_history_due() .or. ufs_mpas_mpasout_due()) then
          call ufs_mpas_fill_mpasout(statein, control, diag, surface, coupling)
       endif
       stop_time = MPI_Wtime()
       diagClock = diagClock + (stop_time - start_time)
       ! CCPP physics state for a restart, next to the MPAS restart file written below.
       if (ufs_mpas_restart_due(timestamp)) then
          start_time = MPI_Wtime()
          call ufs_mpas_write_phys_restart(trim(timestamp), debug)
          stop_time = MPI_Wtime()
          physRstClock = physRstClock + (stop_time - start_time)
       endif
    endif
    call ufs_mpas_write_streams(outClock, debug, phys_diag)
  end subroutine atmos_model_output

  !> ########################################################################################
  !> Procedure to parse constituents.XML file.
  !>
  !> ########################################################################################
  subroutine get_tracers(constituents_file, nvars, nvarsw, debug, ierr)
    use iso_c_binding
    use mpas_log,  only : mpas_log_write
    use mpas_derived_types,  only : MPAS_LOG_CRIT
    use ezxml_mod
    implicit none
    character(len=*), intent(in) :: constituents_file
    logical, intent(in) :: debug
    integer, intent(out) :: ierr, nvars, nvarsw
    type(xml_node) :: root, variable
    integer :: ivar, ivarw
    character(len=200) :: name, standard_name, units, type, kind, allocatble, dimensions
    character(len=200) :: water_species
    character(len=*), parameter :: subname = 'atmos_model:get_tracers'

    ! Initialize
    ierr   = 0
    nvars  = 0
    nvarsw = 0

    ! Open and parse the XML file.
    root = xml_parse_file(trim(constituents_file))
    if (.not. xml_is_valid(root)) then
       print*, subname, ' ERROR: could not find/parse constituents xml: ', trim(constituents_file)
       ierr = -1
       return
    end if

    !
    ! First parse to get number of constituents and number of water-species.
    !
    variable = xml_child(root, "var")
    do while (xml_is_valid(variable))
       water_species = xml_attr(variable, "water_species")
       variable = xml_next(variable)

       ! Increment counters
       nvars = nvars + 1
       if (trim(water_species) == "yes") then
          nvarsw = nvarsw + 1
       end if
    end do
    if (debug) then
       print*, " Number of constituents  : ",nvars
       print*, " Number of water_species : ",nvarsw
    end if

    ! Allocate space for tracer names/attributes
    allocate(constituent_name(nvars))
    allocate(constituent_type(nvars))
    allocate(is_water_species(nvars))

    !
    ! Second parse, save fields and attributes
    !
    ivar  = 0
    ivarw = 0
    is_water_species(:) = .false.
    constituent_type(:) = 0
    ! Move to the <var> child element. Process each <var> in <constituents>.
    variable = xml_child(root, "var")
    do while (xml_is_valid(variable))

       name          = xml_attr(variable, "name")
       standard_name = xml_attr(variable, "standard_name")
       units         = xml_attr(variable, "units")
       type          = xml_attr(variable, "type")
       kind          = xml_attr(variable, "kind")
       allocatble    = xml_attr(variable, "allocatable")
       dimensions    = xml_attr(variable, "dimensions")
       water_species = xml_attr(variable, "water_species")
       if (debug) then
          print '(A,A)', "  name          : ", trim(name)
          print '(A,A)', "  units         : ", trim(units)
          print '(A,A)', "  std_name      : ", trim(standard_name)
          print '(A,A)', "  type          : ", trim(type)
          print '(A,A)', "  kind          : ", trim(kind)
          print '(A,A)', "  alloc         : ", trim(allocatble)
          print '(A,A)', "  dimensions    : ", trim(dimensions)
          print '(A,A)', "  water_species : ", trim(water_species)
       end if

       ! Move to next variable in file
       variable = xml_next(variable)

       ! Save
       ivar = ivar + 1
       if (trim(water_species) == "yes") then
          is_water_species(ivar) = .true.
          constituent_type(ivar) = 0
       end if
       constituent_name(ivar) = trim(name)

    end do

    ! Clean up memory
    call xml_free(root)

  end subroutine get_tracers

  !> ########################################################################################
  !> Abort if a radiation interval (s) is not an exact multiple of the physics step (s).
  !>
  !> ########################################################################################
  subroutine check_radiation_interval(name, interval, dtp)
    character(len=*),     intent(in) :: name
    real(MPAS_kind_phys), intent(in) :: interval, dtp
    real(MPAS_kind_phys) :: nsteps
    character(len=*), parameter :: subname = 'atmos_model::check_radiation_interval'
 
    if (interval <= 0.0_MPAS_kind_phys .or. dtp <= 0.0_MPAS_kind_phys) return  ! not set / not used
 
    nsteps = interval / dtp
    if (abs(nsteps - real(nint(nsteps), MPAS_kind_phys)) > 1.0e-6_MPAS_kind_phys * max(1.0_MPAS_kind_phys, nsteps)) then
       call mpas_log_write(subname // ': '// trim(name) // ' = $r s is not a multiple of the physics '// &
            'time step dt_atmos = $r s ($r steps). Radiation would be called every $i steps ($r s) '// &
            'while the zenith angle is averaged over '// trim(name) // '. Choose '// trim(name) // &
            ' as an integer multiple of dt_atmos.', &
            realArgs=(/real(interval,RKIND), real(dtp,RKIND), real(nsteps,RKIND), &
                       real(max(1,nint(nsteps))*dtp,RKIND)/), &
            intArgs=(/max(1,nint(nsteps))/), messageType=MPAS_LOG_CRIT)
    end if
  end subroutine check_radiation_interval
end module atmos_model_mod
