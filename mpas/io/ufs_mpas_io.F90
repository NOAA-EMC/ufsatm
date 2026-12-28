!> ###########################################################################################
!> \file ufs_mpas_io.F90
!>
!> ###########################################################################################
module ufs_mpas_io
  use mpi_f08
  use mpas_kind_types,     only : StrKIND, RKIND
  use ufs_mpas_io_mpasout, only : mpasout_var_info_list
  use ufs_mpas_io_diag,    only : diag_phys_var_info_list
  use ufs_mpas_io_lbc,     only : lbc_in_var_info_list
  use ufs_mpas_io_restart, only : restart_var_info_list
  use ufs_mpas_io_history, only : history_var_info_list
  use ufs_mpas_io_cold,    only : invariant_var_info_list, input_var_info_list
  use ufs_mpas_io_cold,	   only	: ugwp_oro_data_var_info_list, sfc_input_var_info_list
  use ufs_mpas_io_mod,     only : var_info_type, domain_ptr, clock
  implicit none

  !> #########################################################################################
  !> Data from MPAS LANDUSE.TBL (read in during init)
  !> #########################################################################################
  integer :: lucats,lumatch,luseas,io,ic,is
  character(len=StrKIND) :: lutype
  real(kind=RKIND) :: li
  real(kind=RKIND),dimension(:,:),allocatable :: albd,slmo,sfem,sfz0,therin,scfx,sfhc

  !> #########################################################################################
  !> Data from MPAS GENPARM.TBL (read in during init)
  !> #########################################################################################
  integer :: num_slope
  real(kind=RKIND),dimension(:),allocatable :: slope_data
  real(kind=RKIND) :: sbeta_data, fxexp_data, csoil_data, salp_data, refdk_data, refkdt_data
  real(kind=RKIND) :: frzk_data, zbot_data, czil_data, smlow_data, smhigh_data

contains
  !> #########################################################################################
  !>  Procedure to read in file containing surface properties, LANDUSE.TBL
  !>
  !> #########################################################################################
  subroutine ufs_mpas_landuse_read(mpicomm, me, master)
    use module_mpas_config,  only : mpas_landuse_file, mpas_land_funit
    use mpas_derived_types,  only : mpas_pool_type
    use mpas_pool_routines,  only : mpas_pool_get_subpool, mpas_pool_get_array
    use mpas_log,            only : mpas_log_write
    use mpas_derived_types,  only : MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT
    use ufs_mpas_tools,      only : stringify
    type(MPI_Comm), intent(in) :: mpicomm
    integer,        intent(in) :: me, master
    integer :: io,ic,is
    character(len=StrKIND),pointer :: mminlu
    type(mpas_pool_type), pointer :: sfc_input
    character(len=*), parameter :: subname = 'atmos_coupling::ufs_mpas_landuse_read'

    call mpas_log_write(subname //'   Reading/broadcasting MPAS landuse data ')

    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'sfc_input',    sfc_input)
    call mpas_pool_get_array(sfc_input,'mminlu'    ,mminlu  )

    ! Read in data dimensions (master processor)
    if (me == master) then
       open(newunit = mpas_land_funit,file=trim(mpas_landuse_file),action='READ',status='OLD',iostat=io)
       if (io /= 0) then
          call mpas_log_write(subname // " failed to open LANDUSE.TBL", messageType=MPAS_LOG_CRIT)
       endif

       lumatch=0
       find_lutype : do while (lumatch == 0)
          read(unit=mpas_land_funit,fmt='(a35)') lutype
          read(unit=mpas_land_funit,fmt=*) lucats,luseas

          if(lutype .eq. mminlu)then
             call mpas_log_write(subname //'   landuse type = ' // trim (lutype) // ' found '// stringify([lucats]) &
                  // ' categories '// stringify([luseas])//' seasons')
             lumatch=1
          else
             call mpas_log_write(subname //'   skipping over lutype = ' // trim (lutype))
             do is = 1,luseas
                read(unit=mpas_land_funit,fmt=*,iostat=io)
                do ic = 1,lucats
                   read(unit=mpas_land_funit,fmt=*,iostat=io)
                enddo
             enddo
          endif
       enddo find_lutype
    endif

    ! Broadcast data dimensions (all processors)
    call mpi_barrier(mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure waiting for other MPI processes", messageType=MPAS_LOG_CRIT)
    call mpi_bcast(lutype,  strKIND,      MPI_CHARACTER, master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of lutype",  messageType=MPAS_LOG_CRIT)
    call mpi_bcast(luseas,  1,            MPI_INTEGER,   master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of luseas",  messageType=MPAS_LOG_CRIT)
    call mpi_bcast(lucats,  1,            MPI_INTEGER,   master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of lucats",  messageType=MPAS_LOG_CRIT)

    ! Allocate space (all processors)
    allocate(albd(lucats,luseas))
    allocate(slmo(lucats,luseas))
    allocate(sfem(lucats,luseas))
    allocate(sfz0(lucats,luseas))
    allocate(therin(lucats,luseas))
    allocate(scfx(lucats,luseas))
    allocate(sfhc(lucats,luseas))

    ! Read data (master processor)
    if (me == master) then
       do is = 1, luseas
          read(unit=mpas_land_funit,fmt=*,iostat=io)
          if (io /= 0) then
             call mpas_log_write(subname // " failure reading LANDUSE.TBL", messageType=MPAS_LOG_CRIT)
          end if
          do ic = 1, lucats
             read(unit=mpas_land_funit,fmt=*) li,albd(ic,is),slmo(ic,is),sfem(ic,is),sfz0(ic,is), &
                  therin(ic,is),scfx(ic,is),sfhc(ic,is)
          end do
       end do
       close(mpas_land_funit)
    end if

    ! Broadcast data (all processors)
    call mpi_barrier(mpicomm, io)
    call mpi_bcast(albd,    size(albd),   mpi_real,     master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of albd",    messageType=MPAS_LOG_CRIT)
    call mpi_bcast(slmo,    size(slmo),   mpi_real,     master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of slmo",    messageType=MPAS_LOG_CRIT)
    call mpi_bcast(sfem,    size(sfem),   mpi_real,     master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of sfem",    messageType=MPAS_LOG_CRIT)
    call mpi_bcast(sfz0,    size(sfz0),   mpi_real,     master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of sfz0",    messageType=MPAS_LOG_CRIT)
    call mpi_bcast(therin,  size(therin), mpi_real,     master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of therin",  messageType=MPAS_LOG_CRIT)
    call mpi_bcast(sfhc,    size(sfhc),   mpi_real,     master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of sfhc",    messageType=MPAS_LOG_CRIT)
    call mpi_bcast(scfx,    size(scfx),   mpi_real,     master, mpicomm, io)
    if (io /= 0) call mpas_log_write(subname // " failure during MPI Broadcast of scfx",    messageType=MPAS_LOG_CRIT)

    call mpas_log_write(subname //'   Finished reading/broadcasting MPAS landuse data ')

  end subroutine ufs_mpas_landuse_read

  !> #########################################################################################
  !> Procedure to read in stream_list (a.k.a File with fields to include in output stream)
  !> 
  !> #########################################################################################
  subroutine ufs_mpas_read_stream_lists(me, master, mpicomm)
    use module_mpas_config,  only : stream_list_history, stream_list_history_funit
    use module_mpas_config,  only : stream_list_diag,    stream_list_diag_funit
    use module_mpas_config,  only : stream_list_restart, stream_list_restart_funit
    use module_mpas_config,  only : stream_list_mpasout, stream_list_mpasout_funit

    ! Arguments
    integer,        intent(in) :: me, master
    type(MPI_Comm), intent(in) :: mpicomm
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_io::ufs_mpas_read_stream_list'
    
    call read_stream_list(me, master, mpicomm, stream_list_history,  stream_list_history_funit, 'history')
    call read_stream_list(me, master, mpicomm, stream_list_diag,     stream_list_diag_funit,    'diag_phys')
    call read_stream_list(me, master, mpicomm, stream_list_restart,  stream_list_restart_funit, 'restart')
    call read_stream_list(me, master, mpicomm, stream_list_mpasout,  stream_list_mpasout_funit, 'mpasout')

  end subroutine ufs_mpas_read_stream_lists

  !> #########################################################################################
  !> The procedure reads in a MPAS stream_list and compares the requested variables in the
  !> <stream_list_file> to the available varaibles in  <stream_name>_var_info_list.
  !>
  !> If no MPAS stream_list is provided, all fields included in <stream_name>_var_info_list
  !> will be included in the output file.
  !>
  !> #########################################################################################
  subroutine read_stream_list(me, master, mpicomm, stream_list_file, funit, stream_name)
    use mpas_log,            only : mpas_log_write
    use mpas_derived_types,  only : MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT
    use module_mpas_config,  only : stream_list_history_indices
    use module_mpas_config,  only : stream_list_diag_indices
    use module_mpas_config,  only : stream_list_restart_indices
    use module_mpas_config,  only : stream_list_mpasout_indices

    integer, intent(in) :: me, master
    type(MPI_Comm), intent(in) :: mpicomm
    character(len=*), intent(in) :: stream_list_file
    integer, intent(inout) :: funit
    character(len=*), intent(in) :: stream_name
    integer :: nvars, ivar, io, i, nvar_av, count, mpierr
    integer :: nvars_hist, nvars_rstr,nvars_diag,nvars_mpasout
    logical :: file_exists, found
    character(len=128) :: line_buffer
    character(len=128), allocatable :: var_list(:)
    integer, allocatable :: indices_temp(:), indices(:)
    character(len=*), parameter :: subname = 'ufs_mpas_io::read_stream_list'
    type(var_info_type), allocatable :: var_info_list(:)

    ! Check if file exists before trying to read.
    file_exists = .false.
    INQUIRE(FILE=stream_list_file, EXIST=file_exists)
    if (.not. file_exists) then
       call mpas_log_write(subname // " No stream_list file provided for "//trim(stream_name)// &
                           ". All available fields will be output", messageType=MPAS_LOG_WARN)
       return
    end if
    
    ! Set var_info_list for given <stream_name>.
    select case (trim(adjustl(stream_name)))
    case ('')
       allocate(var_info_list(0))
    case ('restart')
       allocate(var_info_list, source=restart_var_info_list)
       nvars_rstr = size(restart_var_info_list)
    case ('history')
       allocate(var_info_list, source=history_var_info_list)
       nvars_hist = size(history_var_info_list)
    case ('diag_phys')
       allocate(var_info_list, source=diag_phys_var_info_list)
       nvars_diag = size(diag_phys_var_info_list)
    case ('mpasout')
       allocate(var_info_list, source=mpasout_var_info_list)
       nvars_diag = size(mpasout_var_info_list)
    end select

    ! On master process...
    if (me == master) then
       ! Get number of lines (variables) in stream_list file.
       open(newunit=funit,file=trim(stream_list_file))
       nvars = 0
       do
          read(funit, *, iostat=io)
          if (io /= 0) exit  ! Exit loop on end-of-file or error
          nvars = nvars + 1
       end do
       close(funit)

       ! Read in stream_list from file.
       allocate(indices_temp(nvars))
       indices_temp(:) = -999
       allocate(var_list(nvars))
       open(newunit=funit,file=trim(stream_list_file))
       do iVar = 1,nvars
          read(funit, '(A)', iostat=io) line_buffer
          var_list(ivar) = line_buffer
       enddo
       close(funit)

       ! Are requested stream_list variables available in <var_info_list>?
       ! Loop over requested variables in <stream_list>, <nvars>, and check
       ! for existence in <var_info_list>.
       nvar_av = 0
       do iVar = 1,nvars
          found = .false.
          do i = 1, size(var_info_list)
             if (trim(var_list(ivar)) == trim(var_info_list(i)%name)) then
                found = .true.
                nvar_av = nvar_av + 1
                indices_temp(nvar_av) = i
             endif
          enddo
          ! If not found, requested variables is not supported. Print warning message.
          if (.not. found) then
             call mpas_log_write(subname // " Variable not supported, "//trim(var_list(ivar))// &
                                 ", skipping", messageType=MPAS_LOG_WARN)
          end if
       end do

       ! Handle case when fields requested in stream_list are not available.
       if (nvar_av .ne. nvars) then
          allocate(indices(nvar_av))
          count = 0
          do iVar = 1,nvars
             if (indices_temp(ivar) .ne. -999) then
                count = count + 1
                indices(count) = indices_temp(ivar)
             end if
          end do
          nvars = count
       ! Otherwise, use full requested variable list.
       else
          allocate(indices(nvars))
          indices = indices_temp
       end if
    end if

    ! Other processors waiting...
    call mpi_barrier(mpicomm, mpierr)

    ! Broadcast dimension
    select case (trim(adjustl(stream_name)))
    case ('restart')
       nvars_rstr = nvars
       call mpi_bcast(nvars_rstr, 1, MPI_INTEGER, master, mpicomm, mpierr)
    case ('history')
       nvars_hist = nvars
       call mpi_bcast(nvars_hist, 1, MPI_INTEGER, master, mpicomm, mpierr)
    case ('diag_phys')
       nvars_diag = nvars
       call mpi_bcast(nvars_diag, 1, MPI_INTEGER, master, mpicomm, mpierr)
    case ('mpasout')
       nvars_mpasout = nvars
       call mpi_bcast(nvars_mpasout, 1, MPI_INTEGER, master, mpicomm, mpierr)
    end select
    
    ! Allocate
    select case (trim(adjustl(stream_name)))
    case ('restart')
       allocate(stream_list_restart_indices(nvars_rstr))
    case ('history')
       allocate(stream_list_history_indices(nvars_hist))
    case ('diag_phys')
       allocate(stream_list_diag_indices(nvars_diag))
    case ('mpasout')
       allocate(stream_list_mpasout_indices(nvars_mpasout))
    end select
    
    ! Set
    if (me == master) then
       select case (trim(adjustl(stream_name)))
       case ('restart')
          stream_list_restart_indices = indices
       case ('history')
          stream_list_history_indices = indices
       case ('diag_phys')
          stream_list_diag_indices = indices
       case ('mpasout')
          stream_list_mpasout_indices = indices
       end select
       
    end if
    
    ! Broadcast data
    select case (trim(adjustl(stream_name)))
    case ('restart')
       call mpi_bcast(stream_list_restart_indices, nvars_rstr, MPI_INTEGER, master, mpicomm, mpierr)
    case ('history')
       call mpi_bcast(stream_list_history_indices, nvars_hist, MPI_INTEGER, master, mpicomm, mpierr)
    case ('diag_phys')
       call mpi_bcast(stream_list_diag_indices,    nvars_diag, MPI_INTEGER, master, mpicomm, mpierr)
    case ('mpasout')
       call mpi_bcast(stream_list_mpasout_indices, nvars_mpasout, MPI_INTEGER, master, mpicomm, mpierr)
    end select

  end subroutine read_stream_list
  
  !> #########################################################################################
  !> Procedure to create and write to MPAS stream
  !>
  !> #########################################################################################
  subroutine ufs_mpas_write(stream_name, timestamp, debug)
    ! PIO
    use pio, only : pio_openfile, pio_createfile, pio_closefile, PIO_WRITE, PIO_CLOBBER
    use pio, only : PIO_IOTYPE_NETCDF, PIO_IOTYPE_PNETCDF
    use module_mpas_config, only : pio_ioformat, pio_iotype, TIMELEVEL_NOW
    use module_mpas_config, only : pioid_output, pio_subsystem_output
    ! MPAS
    use mpas_timekeeping,   only : MPAS_NOW, MPAS_STREAM_EARLIEST_STRICTLY_AFTER
    use mpas_log,           only : mpas_log_write
    use mpas_derived_types, only : MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT
    ! Arguments
    character(len=*), intent(in) :: stream_name
    character(len=*), intent(in) :: timestamp
    logical,          intent(in) :: debug
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_io::ufs_mpas_write'
    character(len=:), allocatable :: filename
    integer :: ierr
    integer :: timelevel, whence

    if (trim(stream_name) == "output") then
       filename = 'history.'//trim(timestamp)//'.nc'
    else if (trim(stream_name) == "output+diag_phys") then
       filename = 'history.'//trim(timestamp)//'.nc'
    else if (trim(stream_name) == "restart") then
       filename = 'restart.'//trim(timestamp)//'.nc'
    else if (trim(stream_name) == "input") then
       filename = 'input.'//trim(timestamp)//'.nc'
    else if (trim(stream_name) == "diag_phys") then
       filename = 'diag.'//trim(timestamp)//'.nc'
    else if (trim(stream_name) == "mpasout") then
       filename = 'mpasout.'//trim(timestamp)//'.nc'
    else
       stop "Invalid stream_name to ufs_mpas_write: stream_name =" &
            //trim(stream_name)
    end if

    if (debug) call mpas_log_write(subname // " entering ufs_mpas_write")
    if (debug) call mpas_log_write(subname // " creating "//trim(stream_name)//" stream file: "//trim(filename))
    ! Create the file in the netCDF format set by pio_netcdf_format in ufs.configure
    if (pio_iotype == PIO_IOTYPE_NETCDF .or. pio_iotype == PIO_IOTYPE_PNETCDF) then
       ierr = pio_createfile(pio_subsystem_output, pioid_output, pio_iotype, trim(filename), &
                             ior(PIO_CLOBBER, pio_ioformat))
    else
       ierr = pio_createfile(pio_subsystem_output, pioid_output, pio_iotype, trim(filename))
    end if

    if ( ierr /= 0 ) then
       call mpas_log_write(subname // " pio_createfile failed", messageType=MPAS_LOG_CRIT)
    endif

    timelevel = TIMELEVEL_NOW
    whence = MPAS_NOW

    call dyn_mpas_read_write_stream(clock, "write", stream_name, pioid_output, &
                                    timeLevel=timelevel, whence=whence,        &
                                    nRecord=1, ierr=ierr, debug=debug)
    if ( ierr /= 0 ) then
       call mpas_log_write(subname // " dyn_mpas_read_write_stream failed ", &
                           messageType=MPAS_LOG_CRIT)
    endif

    ! dyn_mpas_read_write_stream has synced the file but does not close it, since the file
    ! descriptor is external to MPAS (MPAS_io_close skips PIO_closefile for external_file_desc).
    ! Close it here on all tasks (collective), then flag it as complete for downstream tasks.
    call pio_closefile(pioid_output)

    call ufs_mpas_write_done_marker(filename)

    if (debug) call mpas_log_write(subname // "exiting ufs_mpas_write")
  end subroutine ufs_mpas_write

  !> #########################################################################################
  !> Procedure to create "<filename>.done" after a stream file has been written and closed,
  !> so downstream tasks know the file is complete (same as output_done_marker in standalone
  !> MPAS). Only the I/O root rank writes the marker; it holds a YYYY-MM-DD HH:MM:SS timestamp.
  !> #########################################################################################
  subroutine ufs_mpas_write_done_marker(filename)
    use mpas_dmpar,         only : IO_NODE
    use mpas_log,           only : mpas_log_write
    use mpas_derived_types, only : MPAS_LOG_WARN
    ! Arguments
    character(len=*), intent(in) :: filename
    ! Locals
    character(len=8)  :: date_str
    character(len=10) :: time_str
    integer :: funit, ios

    if (domain_ptr % dminfo % my_proc_id /= IO_NODE) return

    call date_and_time(date=date_str, time=time_str)
    open(newunit=funit, file=trim(filename)//'.done', status='replace', action='write', iostat=ios)
    if (ios /= 0) then
       call mpas_log_write('ufs_mpas_write_done_marker: cannot create '//trim(filename)//'.done', &
                           messageType=MPAS_LOG_WARN)
       return
    end if
    write(funit, '(A)') date_str(1:4)//'-'//date_str(5:6)//'-'//date_str(7:8)//' '// &
                        time_str(1:2)//':'//time_str(3:4)//':'//time_str(5:6)
    close(funit)
  end subroutine ufs_mpas_write_done_marker


  !> #########################################################################################
  !> Procedure to read the mpasout (da_state) stream for a warm start, into the MPAS pools.
  !> The warm-start file is ic_filename. The mesh and the static fields come from the
  !> invariant stream (invariant_filename), read before this.
  !> The fields read are those in mpasout_var_info_list, or the stream_list_mpasout subset.
  !> #########################################################################################
  subroutine ufs_mpas_read_warm_start(debug)
    use mpas_derived_types,  only : mpas_pool_type, MPAS_STREAM_MGR_NOERR
    use mpas_pool_routines,  only : mpas_pool_get_subpool, mpas_pool_get_array
    use mpas_timekeeping,    only : mpas_get_clock_time, mpas_get_time, mpas_START_TIME, mpas_NOW
    use module_mpas_config,  only : ic_filename, pioid_ic
    use mpas_log,            only : mpas_log_write
    use mpas_derived_types,  only : MPAS_Time_Type, MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT

    ! Arguments
    logical, intent(in) :: debug
    ! Locals
    type(mpas_pool_type), pointer :: state
    type(MPAS_Time_Type) :: startTime
    character(len=StrKIND) :: startTimeStamp
    character(len=StrKIND), pointer :: xtime
    integer :: ierr
    character(len=*), parameter :: subname = 'ufs_mpas_io::ufs_mpas_read_warm_start'

    call mpas_log_write('Reading the mpasout stream from MPAS warm-start file: '//trim(ic_filename))
    call dyn_mpas_read_write_stream(clock, 'r', 'mpasout', pio_file_desc=pioid_ic, ierr=ierr, &
                                    timeLevel=1, whence=mpas_NOW, nRecord=1, debug=debug)
    if (ierr /= MPAS_STREAM_MGR_NOERR) then
       call mpas_log_write(subname // " Could not read from ''mpasout'' stream ", messageType=MPAS_LOG_CRIT)
    end if

    ! The file must be valid at the start of this forecast.
    startTime = mpas_get_clock_time(clock, mpas_START_TIME, ierr)
    call mpas_get_time(startTime, dateTimeString=startTimeStamp, ierr=ierr)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
    call mpas_pool_get_array(state, 'xtime', xtime, timelevel=1)
    if (trim(xtime) /= trim(startTimeStamp)) then
       call mpas_log_write(subname // ' Warm-start file valid at '//trim(xtime)// &
                           ', but the forecast starts at '//trim(startTimeStamp), messageType=MPAS_LOG_CRIT)
    end if

  end subroutine ufs_mpas_read_warm_start

  !> #########################################################################################
  !> Procedure to read the restart stream (restart_filename) over the initial-condition
  !> fields, for a restart run. The file must be valid at the start of the MPAS clock (the
  !> restart time). The time levels are not initialized afterwards, and atm_mpas_init_block
  !> treats the state as a restart (config_do_restart).
  !>
  !> #########################################################################################
  subroutine ufs_mpas_read_restart(debug)
    use pio,                 only : pio_closefile
    use mpas_derived_types,  only : mpas_pool_type, MPAS_STREAM_MGR_NOERR
    use mpas_pool_routines,  only : mpas_pool_get_subpool, mpas_pool_get_array
    use mpas_timekeeping,    only : mpas_get_clock_time, mpas_get_time, mpas_START_TIME, mpas_NOW
    use module_mpas_config,  only : restart_filename, pioid_restart
    use mpas_log,            only : mpas_log_write
    use mpas_derived_types,  only : MPAS_Time_Type, MPAS_LOG_CRIT

    ! Arguments
    logical, intent(in) :: debug
    ! Locals
    type(mpas_pool_type), pointer :: state
    type(MPAS_Time_Type) :: startTime
    character(len=StrKIND) :: startTimeStamp
    character(len=StrKIND), pointer :: xtime
    integer :: ierr
    character(len=*), parameter :: subname = 'ufs_mpas_io::ufs_mpas_read_restart'

    call mpas_log_write('Reading in MPAS restart file: '//trim(restart_filename))
    call dyn_mpas_read_write_stream(clock, 'r', 'restart', pio_file_desc=pioid_restart, ierr=ierr, &
                                    timeLevel=1, whence=mpas_NOW, nRecord=1, debug=debug)
    if (ierr /= MPAS_STREAM_MGR_NOERR) then
       call mpas_log_write(subname // " Could not read from ''restart'' stream ", messageType=MPAS_LOG_CRIT)
    end if
    call pio_closefile(pioid_restart)

    ! The file must be valid at the restart time (start of the MPAS clock).
    startTime = mpas_get_clock_time(clock, mpas_START_TIME, ierr)
    call mpas_get_time(startTime, dateTimeString=startTimeStamp, ierr=ierr)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'state', state)
    call mpas_pool_get_array(state, 'xtime', xtime, timelevel=1)
    if (trim(xtime) /= trim(startTimeStamp)) then
       call mpas_log_write(subname // ' Restart file valid at '//trim(xtime)// &
                           ', but the forecast restarts at '//trim(startTimeStamp), messageType=MPAS_LOG_CRIT)
    end if

  end subroutine ufs_mpas_read_restart
 !> ########################################################################################
 !>
 !> subroutine dyn_mpas_exchange_halo
 !>
 !> summary: Update the halo layers of the named field.
 !> author: Michael Duda
 !> date: 16 January 2020
 !>
 !> Given a field name that is defined in MPAS registry, this subroutine updates
 !> the halo layers for that field.
 !> Ported and refactored for CAM-SIMA. (KCW, 2024-03-18)
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 subroutine dyn_mpas_exchange_halo(field_name, debug, timeLevel)
   ! Module(s) from MPAS.
   use mpas_derived_types, only : field1dinteger, field2dinteger, field3dinteger,           &
                                  field1dreal, field2dreal, field3dreal, field4dreal,       &
                                  field5dreal, mpas_pool_field_info_type, mpas_pool_integer,&
                                  mpas_pool_real
   use mpas_dmpar,         only : mpas_dmpar_exch_halo_field
   use mpas_pool_routines, only : mpas_pool_get_field, mpas_pool_get_field_info
   use mpas_log,           only : mpas_log_write
   use mpas_derived_types, only : MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT
   ! Arguments
   character(*), intent(in)           :: field_name
   logical,      intent(in)           :: debug
   integer,      intent(in), optional :: timeLevel
   ! Locals
   integer :: tl
   type(field1dinteger), pointer :: field_1d_integer
   type(field2dinteger), pointer :: field_2d_integer
   type(field3dinteger), pointer :: field_3d_integer
   type(field1dreal), pointer :: field_1d_real
   type(field2dreal), pointer :: field_2d_real
   type(field3dreal), pointer :: field_3d_real
   type(field4dreal), pointer :: field_4d_real
   type(field5dreal), pointer :: field_5d_real
   type(mpas_pool_field_info_type) :: mpas_pool_field_info
   character(*), parameter :: subname = 'dyn_mpas_io::dyn_mpas_exchange_halo'

   if (debug) call mpas_log_write(subname // ' entered')

   tl = 1
   if (present(timeLevel)) tl = timeLevel

   nullify(field_1d_integer)
   nullify(field_2d_integer)
   nullify(field_3d_integer)
   nullify(field_1d_real)
   nullify(field_2d_real)
   nullify(field_3d_real)
   nullify(field_4d_real)
   nullify(field_5d_real)

   if (debug) call mpas_log_write(subname // 'Inquiring field information for "' // trim(adjustl(field_name)) // '"')

   call mpas_pool_get_field_info(domain_ptr % blocklist % allfields, &
        trim(adjustl(field_name)), mpas_pool_field_info)

   if (mpas_pool_field_info % fieldtype == -1 .or. &
        mpas_pool_field_info % ndims == -1 .or. &
        mpas_pool_field_info % nhalolayers == -1) then
      call mpas_log_write(subname // ' Invalid field information for "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
   end if

   ! No halo layers to exchange. This field is not decomposed.
   if (mpas_pool_field_info % nhalolayers == 0) then
      call mpas_log_write(subname // ' Skipping field "' // trim(adjustl(field_name)) // '" due to not decomposed')
      return
   end if

   if (debug) call mpas_log_write(subname // 'Exchanging halo layers for "' // trim(adjustl(field_name)) // '"')

   select case (mpas_pool_field_info % fieldtype)
   case (mpas_pool_integer)
      select case (mpas_pool_field_info % ndims)
      case (1)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_1d_integer, timelevel=tl)

         if (.not. associated(field_1d_integer)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if

         call mpas_dmpar_exch_halo_field(field_1d_integer)

         nullify(field_1d_integer)
      case (2)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_2d_integer, timelevel=tl)

         if (.not. associated(field_2d_integer)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if

         call mpas_dmpar_exch_halo_field(field_2d_integer)

         nullify(field_2d_integer)
      case (3)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_3d_integer, timelevel=tl)

         if (.not. associated(field_3d_integer)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if

         call mpas_dmpar_exch_halo_field(field_3d_integer)

         nullify(field_3d_integer)
      case default
         call mpas_log_write(subname // ' Unsupported field rank "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
      end select
   case (mpas_pool_real)
      select case (mpas_pool_field_info % ndims)
      case (1)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_1d_real, timelevel=tl)

         if (.not. associated(field_1d_real)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if

         call mpas_dmpar_exch_halo_field(field_1d_real)

         nullify(field_1d_real)
      case (2)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_2d_real, timelevel=tl)

         if (.not. associated(field_2d_real)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if
         call mpas_dmpar_exch_halo_field(field_2d_real)
         nullify(field_2d_real)
      case (3)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_3d_real, timelevel=tl)

         if (.not. associated(field_3d_real)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if

         call mpas_dmpar_exch_halo_field(field_3d_real)

         nullify(field_3d_real)
      case (4)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_4d_real, timelevel=tl)

         if (.not. associated(field_4d_real)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if

         call mpas_dmpar_exch_halo_field(field_4d_real)

         nullify(field_4d_real)
      case (5)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(field_name)), field_5d_real, timelevel=tl)

         if (.not. associated(field_5d_real)) then
            call mpas_log_write(subname // ' Failed to find field "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
         end if

         call mpas_dmpar_exch_halo_field(field_5d_real)

         nullify(field_5d_real)
      case default
         call mpas_log_write(subname // ' Unsupported field rank "' // trim(adjustl(field_name)) // '"', messageType=MPAS_LOG_CRIT)
      end select
   case default
      call mpas_log_write(subname // ' Unsupported field type (Must be one of: integer, real)', messageType=MPAS_LOG_CRIT)
   end select

   if (debug) call mpas_log_write(subname // ' completed')
 end subroutine dyn_mpas_exchange_halo

 !> ########################################################################################
 !> subroutine dyn_mpas_read_write_stream
 !>
 !> summary: Read or write an MPAS stream.
 !> author: Kuan-Chih Wang
 !> date: 2024-03-15
 !>
 !> In the context of MPAS, the concept of a "pool" resembles a group of
 !> (related) variables, while the concept of a "stream" resembles a file.
 !> This subroutine reads or writes an MPAS stream. It provides the mechanism
 !> for CAM-SIMA to input/output data to/from MPAS dynamical core.
 !> Analogous to the `{read,write}_stream` subroutines in MPAS stream manager.
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 subroutine dyn_mpas_read_write_stream(clock, stream_mode, stream_name, pio_file_desc,     &
      timeLevel, when, whence, actualWhen, nRecord, ierr, debug)
   ! Module(s) from external libraries.
   use pio,                 only : file_desc_t
   ! Module(s) from MPAS.
   use mpas_derived_types,  only : mpas_pool_type, mpas_stream_noerr, mpas_stream_type
   use mpas_derived_types,  only : mpas_clock_type
   use mpas_io_streams,     only : mpas_closestream, mpas_writestream
   use mpas_pool_routines,  only : mpas_pool_destroy_pool
   use mpas_stream_manager, only : postread_reindex, prewrite_reindex, postwrite_reindex
   use mpas_io_streams,     only : MPAS_STREAM_EXACT_TIME
   use mpas_timekeeping,    only : mpas_get_clock_time, MPAS_NOW
   use mpas_log,            only : mpas_log_write
   use mpas_derived_types,  only : MPAS_Time_Type, MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT
   ! Arguments
   type (mpas_clock_type), intent(in) :: clock
   character(*), intent(in) :: stream_mode
   character(*), intent(in) :: stream_name
   type(file_desc_t), pointer, intent(in) :: pio_file_desc
   integer, intent(in) :: timeLevel
   character (len=*), intent(in), optional :: when
   integer, intent(in), optional :: whence
   character (len=*), intent(out), optional :: actualWhen
   integer, intent(in) :: nRecord
   integer, intent(out) :: ierr
   logical, intent(in) :: debug
   ! Local variables
   character(*), parameter :: subname = 'dyn_mpas_io::dyn_mpas_read_write_stream'
   integer :: i
   type(mpas_pool_type), pointer :: mpas_pool
   type(mpas_stream_type), pointer :: mpas_stream
   type(var_info_type), allocatable :: var_info_list(:)
   
   ierr = 0

   nullify(mpas_pool)
   nullify(mpas_stream)
   if (debug) call mpas_log_write(subname // 'Initializing stream "' // trim(adjustl(stream_name)) // '"')

   call dyn_mpas_init_stream_with_pool(mpas_pool, mpas_stream, pio_file_desc, stream_mode, stream_name, timeLevel, debug)

   if (.not. associated(mpas_pool)) then
      call mpas_log_write(subname // ' Failed to initialize stream "' // trim(adjustl(stream_name)) // '"', messageType=MPAS_LOG_CRIT)
   end if

   if (.not. associated(mpas_stream)) then
      call mpas_log_write(subname // ' Failed to initialize stream "' // trim(adjustl(stream_name)) // '"', messageType=MPAS_LOG_CRIT)
   end if

   select case (trim(adjustl(stream_mode)))
   case ('r', 'read')
      if (debug) call mpas_log_write(subname // 'Reading stream "' // trim(adjustl(stream_name)) // '"')

      call read_stream(mpas_stream, actualWhen, nRecord, ierr)

      if (ierr /= mpas_stream_noerr) then
         call mpas_log_write(subname // ' Failed to initialize stream "' // trim(adjustl(stream_name)) // '"', messageType=MPAS_LOG_CRIT)
      end if

      ! Exchange halo layers because new data have just been read.
      var_info_list = parse_stream_name(stream_name)

      do i = 1, size(var_info_list)
         call dyn_mpas_exchange_halo(var_info_list(i) % name, debug, timeLevel=timeLevel)
         if ( ierr /= 0 ) then
            call mpas_log_write(subname // ' Failed to exchange halo layers for group '//var_info_list(i) % name, messageType=MPAS_LOG_CRIT)
         end if
      end do

      ! For any connectivity arrays in this stream, convert global indexes to local indexes.
      call postread_reindex(domain_ptr % blocklist % allfields, domain_ptr % packages, &
           mpas_pool, mpas_pool)
   case ('w', 'write')
      if (debug) call mpas_log_write(subname // 'Writing stream "' // trim(adjustl(stream_name)) // '"')

      ! WARNING:
      ! The `{pre,post}write_reindex` subroutines are STATEFUL because they store information inside their module
      ! (i.e., module variables). They MUST be called in pairs, like below, to prevent undefined behaviors.
      ! For any connectivity arrays in this stream, temporarily convert local indexes to global indexes.
      call prewrite_reindex(domain_ptr % blocklist % allfields, domain_ptr % packages, &
           mpas_pool, mpas_pool)

      call mpas_writestream(mpas_stream, 1, ierr=ierr)

      if (ierr /= mpas_stream_noerr) then
         call mpas_log_write(subname // ' Failed to write stream "' // trim(adjustl(stream_name)) // '"', messageType=MPAS_LOG_CRIT)
      end if

      ! For any connectivity arrays in this stream, reset global indexes back to local indexes.
      call postwrite_reindex(domain_ptr % blocklist % allfields, mpas_pool)
   case default
      call mpas_log_write(subname // ' Unsupported stream mode "' // trim(adjustl(stream_mode)) // '"', messageType=MPAS_LOG_CRIT)
   end select

   if (debug) call mpas_log_write('Closing stream "' // trim(adjustl(stream_name)) // '"')
   call mpas_log_write( '---------------------------------------------------------------------')

   call mpas_closestream(mpas_stream, ierr=ierr)

   if (ierr /= mpas_stream_noerr) then
      call mpas_log_write(subname // ' Failed to close stream "' // trim(adjustl(stream_name)) // '"', messageType=MPAS_LOG_CRIT)
   end if

   ! Deallocate temporary pointers to avoid memory leaks.
   call mpas_pool_destroy_pool(mpas_pool)
   nullify(mpas_pool)

   deallocate(mpas_stream)
   nullify(mpas_stream)
   if (debug) call mpas_log_write(subname // ' completed')
   
 end subroutine dyn_mpas_read_write_stream

 !> ########################################################################################
 !> subroutine read_stream
 !>
 !>
 !> ########################################################################################
 subroutine read_stream(stream, actualWhen, nRecord, ierr)
   use mpas_io_streams,     only : MPAS_readStream, MPAS_streamTime
   use mpas_derived_types,  only : mpas_pool_type, mpas_stream_noerr, mpas_stream_type
   use mpas_log,            only : mpas_log_write

   type(mpas_stream_type), pointer, intent(inout) :: stream
   integer, intent(in) :: nRecord
   character (len=*), intent(out), optional :: actualWhen
   integer, intent(out) :: ierr

   call MPAS_readStream(stream, nRecord, ierr=ierr)
   if (present(actualWhen)) then
      call MPAS_streamTime(stream, nRecord, actualWhen, ierr=ierr)
      call mpas_log_write('MPAS_streamTime ierr = $i, nRecord = $i', intArgs=[ierr, nRecord])
   endif
   
 end subroutine read_stream
     
 !> ########################################################################################
 !> subroutine dyn_mpas_init_stream_with_pool
 !>
 !> summary: Initialize an MPAS stream with an accompanying MPAS pool.
 !> author: Kuan-Chih Wang
 !> date: 2024-03-14
 !>
 !> In the context of MPAS, the concept of a "pool" resembles a group of
 !> (related) variables, while the concept of a "stream" resembles a file.
 !> This subroutine initializes an MPAS stream with an accompanying MPAS pool by
 !> adding variable and attribute information to them. After that, MPAS is ready
 !> to perform IO on them.
 !> Analogous to the `build_stream` and `mpas_stream_mgr_add_field`
 !> subroutines in MPAS stream manager.
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 subroutine dyn_mpas_init_stream_with_pool(mpas_pool, mpas_stream, pio_file, stream_mode,  &
                                           stream_name, timeLevel, debug)
   ! Module(s) from external libraries.
   use pio, only: file_desc_t, pio_file_is_open
   ! Module(s) from MPAS.
   use mpas_derived_types, only : field0dchar, field1dchar, field0dinteger, field1dinteger,&
                                  field2dinteger, field3dinteger, field0dreal, field1dreal,&
                                  field2dreal, field3dreal, field4dreal, field5dreal,      &
                                  mpas_io_native_precision, mpas_io_pnetcdf, mpas_io_read, &
                                  mpas_io_write, mpas_pool_type, mpas_stream_noerr,        &
                                  mpas_stream_type
   use mpas_io_streams,    only : mpas_createstream, mpas_streamaddfield
   use mpas_pool_routines, only : mpas_pool_add_config, mpas_pool_create_pool, mpas_pool_get_field
   use mpas_log,           only : mpas_log_write
   use mpas_derived_types, only : MPAS_Time_Type, MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT
   use ufs_mpas_tools,     only : stringify

   type(mpas_pool_type), pointer, intent(out) :: mpas_pool
   type(mpas_stream_type), pointer, intent(out) :: mpas_stream
   type(file_desc_t), pointer, intent(in) :: pio_file
   character(*), intent(in) :: stream_mode
   character(*), intent(in) :: stream_name
   integer, intent(in) :: timeLevel
   logical, intent(in) :: debug

   interface add_stream_attribute
      procedure :: add_stream_attribute_0d
      procedure :: add_stream_attribute_1d
   end interface add_stream_attribute

   character(*), parameter :: subname = 'dyn_mpas_io::dyn_mpas_init_stream_with_pool'
   character(strkind) :: stream_filename
   integer :: i, ierr, stream_format
   !> Whether a variable is present on the file (i.e., `pio_file`).
   logical, allocatable :: var_is_present(:)
   !> Whether a variable is type, kind, and rank compatible with what MPAS expects on the file (i.e., `pio_file`).
   logical, allocatable :: var_is_tkr_compatible(:)
   type(field0dchar), pointer :: field_0d_char
   type(field1dchar), pointer :: field_1d_char
   type(field0dinteger), pointer :: field_0d_integer
   type(field1dinteger), pointer :: field_1d_integer
   type(field2dinteger), pointer :: field_2d_integer
   type(field3dinteger), pointer :: field_3d_integer
   type(field0dreal), pointer :: field_0d_real
   type(field1dreal), pointer :: field_1d_real
   type(field2dreal), pointer :: field_2d_real
   type(field3dreal), pointer :: field_3d_real
   type(field4dreal), pointer :: field_4d_real
   type(field5dreal), pointer :: field_5d_real
   type(var_info_type), allocatable :: var_info_list(:)

   if (debug) call mpas_log_write(subname // ' entered')

   nullify(field_0d_char)
   nullify(field_1d_char)
   nullify(field_0d_integer)
   nullify(field_1d_integer)
   nullify(field_2d_integer)
   nullify(field_3d_integer)
   nullify(field_0d_real)
   nullify(field_1d_real)
   nullify(field_2d_real)
   nullify(field_3d_real)
   nullify(field_4d_real)
   nullify(field_5d_real)

   call mpas_pool_create_pool(mpas_pool)

   allocate(mpas_stream, stat=ierr)

   if (ierr /= 0) then
      call mpas_log_write(subname // ' Failed to allocate stream "' // trim(adjustl(stream_name)) // '"', messageType=MPAS_LOG_CRIT)
   end if

   ! Not actually used because a PIO file descriptor is directly supplied.
   stream_filename = 'external stream'
   stream_format = mpas_io_pnetcdf

   if (debug) call mpas_log_write('Checking PIO file descriptor')

   if (.not. associated(pio_file)) then
      call mpas_log_write(subname // ' Invalid PIO file descriptor', messageType=MPAS_LOG_CRIT)
   end if

   if (.not. pio_file_is_open(pio_file)) then
      call mpas_log_write(subname // ' Invalid PIO file descriptor', messageType=MPAS_LOG_CRIT)
   end if

   select case (trim(adjustl(stream_mode)))
   case ('r', 'read')
      if (debug) call mpas_log_write(' Creating stream "' // trim(adjustl(stream_name)) // '" for reading')

      call mpas_createstream( &
           mpas_stream, domain_ptr % iocontext, stream_filename, stream_format, mpas_io_read,  &
           clobberrecords=.false., clobberfiles=.false., truncatefiles=.false., &
           precision=mpas_io_native_precision, pio_file_desc=pio_file, ierr=ierr)
   case ('w', 'write')
      if (debug) call mpas_log_write(' Creating stream "' // trim(adjustl(stream_name)) // '" for writing')

      call mpas_createstream( &
           mpas_stream, domain_ptr % iocontext, stream_filename, stream_format, mpas_io_write, &
           clobberrecords=.false., clobberfiles=.false., truncatefiles=.false., &
           precision=mpas_io_native_precision, pio_file_desc=pio_file, ierr=ierr)
   case default
      call mpas_log_write(subname // ' Unsupported stream mode "' // trim(adjustl(stream_mode)) // '"', messageType=MPAS_LOG_CRIT)
   end select

   if (ierr /= mpas_stream_noerr) then
      call mpas_log_write(subname // ' Failed to create stream "' // trim(adjustl(stream_name)) // '"', messageType=MPAS_LOG_CRIT)
   end if

   var_info_list = parse_stream_name(stream_name)

   ! Add variables contained in `var_info_list` to stream.
   do i = 1, size(var_info_list)
      if (debug) then
         call mpas_log_write('var_info_list(' // stringify([i]) // ') % name = ' // stringify([var_info_list(i) % name]))
         call mpas_log_write('var_info_list(' // stringify([i]) // ') % type = ' // stringify([var_info_list(i) % type]))
         call mpas_log_write('var_info_list(' // stringify([i]) // ') % rank = ' // stringify([var_info_list(i) % rank]))
      endif

      if (trim(adjustl(stream_mode)) == 'r' .or. trim(adjustl(stream_mode)) == 'read') then
         call dyn_mpas_check_variable_status(var_is_present, var_is_tkr_compatible, pio_file, var_info_list(i), debug)

         ! Do not hard crash the model if a variable is missing and cannot be read.
         ! This can happen if users attempt to initialize/restart the model with data generated by
         ! older versions of MPAS. Print a debug message to let users decide if this is acceptable.
         if (.not. any(var_is_present)) then
            call mpas_log_write('Variable ' // trim(adjustl(var_info_list(i) % name)) // &
                                ' not in input file.', messageType=MPAS_LOG_WARN)
            cycle
         end if

         if (any(var_is_present .and. .not. var_is_tkr_compatible)) then
            if (debug) call mpas_log_write('Skipping variable "' // trim(adjustl(var_info_list(i) % name)) // '" due to not TKR compatible')
            !cycle
         end if
      end if

      ! Add "<variable name>" to pool with the value of `1`.
      ! The existence of "<variable name>" in pool causes it to be considered for IO in MPAS.
      call mpas_pool_add_config(mpas_pool, trim(adjustl(var_info_list(i) % name)), 1)
      ! Add "<variable name>:packages" to pool with the value of an empty character string.
      ! This causes "<variable name>" to be always considered active for IO in MPAS.
      !call mpas_pool_add_config(mpas_pool, trim(adjustl(var_info_list(i) % name) // ':packages'), '')

      ! Add "<variable name>" to stream.
      if (debug) call mpas_log_write('Adding variable "' // trim(adjustl(var_info_list(i) % name)) // &
                                     '" to stream "' // trim(adjustl(stream_name)) // '"')

      select case (trim(adjustl(var_info_list(i) % type)))
      case ('character')
         select case (var_info_list(i) % rank)
         case (0)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_0d_char, timelevel=timeLevel)

            if (.not. associated(field_0d_char)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                  trim(adjustl(var_info_list(i) % name)) // '"',     &
                                  messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_0d_char, ierr=ierr)

            nullify(field_0d_char)
         case (1)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_1d_char, timelevel=timeLevel)

            if (.not. associated(field_1d_char)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_1d_char, ierr=ierr)

            nullify(field_1d_char)
         case default
            call mpas_log_write(subname // ' Unsupported variable rank ' //                &
                                stringify([var_info_list(i) % rank]) //                    &
                                ' for "' // trim(adjustl(var_info_list(i) % name)) // '"', &
                                messageType=MPAS_LOG_CRIT)
         end select
      case ('integer')
         select case (var_info_list(i) % rank)
         case (0)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_0d_integer, timelevel=timeLevel)

            if (.not. associated(field_0d_integer)) then
               call mpas_log_write(subname // ' Failed to find variable "' //         &
                                   trim(adjustl(var_info_list(i) % name)) // '"',     &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_0d_integer, ierr=ierr)

            nullify(field_0d_integer)
         case (1)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_1d_integer, timelevel=timeLevel)

            if (.not. associated(field_1d_integer)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_1d_integer, ierr=ierr)

            nullify(field_1d_integer)
         case (2)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_2d_integer, timelevel=timeLevel)

            if (.not. associated(field_2d_integer)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_2d_integer, ierr=ierr)

            nullify(field_2d_integer)
         case (3)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_3d_integer, timelevel=timeLevel)

            if (.not. associated(field_3d_integer)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_3d_integer, ierr=ierr)

            nullify(field_3d_integer)
         case default
            call mpas_log_write(subname // ' Unsupported variable rank ' //                &
                                stringify([var_info_list(i) % rank]) //                    &
                                ' for "' // trim(adjustl(var_info_list(i) % name)) // '"', &
                                messageType=MPAS_LOG_CRIT)
         end select
      case ('real')
         select case (var_info_list(i) % rank)
         case (0)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_0d_real, timelevel=timeLevel)

            if (.not. associated(field_0d_real)) then
               call mpas_log_write(subname // ' Failed to find variable "' //         &
                                   trim(adjustl(var_info_list(i) % name)) // '"',     &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_0d_real, ierr=ierr)

            nullify(field_0d_real)
         case (1)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_1d_real, timelevel=timeLevel)

            if (.not. associated(field_1d_real)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_1d_real, ierr=ierr)

            nullify(field_1d_real)
         case (2)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_2d_real, timelevel=timeLevel)
            if (.not. associated(field_2d_real)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if
            call mpas_streamaddfield(mpas_stream, field_2d_real, ierr=ierr)

            nullify(field_2d_real)
         case (3)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_3d_real, timelevel=timeLevel)

            if (.not. associated(field_3d_real)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if
            call mpas_streamaddfield(mpas_stream, field_3d_real, ierr=ierr)

            nullify(field_3d_real)
         case (4)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_4d_real, timelevel=timeLevel)

            if (.not. associated(field_4d_real)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_4d_real, ierr=ierr)

            nullify(field_4d_real)
         case (5)
            call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
                 trim(adjustl(var_info_list(i) % name)), field_5d_real, timelevel=timeLevel)

            if (.not. associated(field_5d_real)) then
               call mpas_log_write(subname // ' Failed to find variable "' //        &
                                   trim(adjustl(var_info_list(i) % name)) // '"',    &
                                   messageType=MPAS_LOG_CRIT)
            end if

            call mpas_streamaddfield(mpas_stream, field_5d_real, ierr=ierr)

            nullify(field_5d_real)
         case default
            call mpas_log_write(subname // ' Unsupported variable rank ' //                &
                                stringify([var_info_list(i) % rank]) //                    &
                                ' for "' // trim(adjustl(var_info_list(i) % name)) // '"', &
                                messageType=MPAS_LOG_CRIT)
         end select
      case default
         call mpas_log_write(subname // ' Unsupported variable type "' //                &
                             trim(adjustl(var_info_list(i) % type)) //                   &
                             '" for "' // trim(adjustl(var_info_list(i) % name)) // '"', &
                             messageType=MPAS_LOG_CRIT)
      end select

      if (ierr /= mpas_stream_noerr) then
         call mpas_log_write(subname // ' Failed to add variable "' //             &
                             trim(adjustl(var_info_list(i) % name)) //             &
                             '" to stream "' // trim(adjustl(stream_name)) // '"', &
                             messageType=MPAS_LOG_CRIT)
      end if
   end do

   if (trim(adjustl(stream_mode)) == 'w' .or. trim(adjustl(stream_mode)) == 'write') then
      ! Add MPAS-specific attributes to stream.

      ! Attributes related to MPAS core (i.e., `core_type`).
      call add_stream_attribute('conventions', domain_ptr % core % conventions)
      call add_stream_attribute('core_name', domain_ptr % core % corename)
      call add_stream_attribute('git_version', domain_ptr % core % git_version)
      call add_stream_attribute('model_name', domain_ptr % core % modelname)
      call add_stream_attribute('source', domain_ptr % core % source)

      ! Attributes related to MPAS domain (i.e., `domain_type`).
      call add_stream_attribute('is_periodic', domain_ptr % is_periodic)
      call add_stream_attribute('mesh_spec', domain_ptr % mesh_spec)
      call add_stream_attribute('on_a_sphere', domain_ptr % on_a_sphere)
      call add_stream_attribute('parent_id',  domain_ptr % parent_id)
      call add_stream_attribute('sphere_radius', domain_ptr % sphere_radius)
      call add_stream_attribute('x_period',  domain_ptr % x_period)
      call add_stream_attribute('y_period',  domain_ptr % y_period)

      ! Run-time configuration (config_start_time, config_dt, config_lsm_scheme, ...), as
      ! standalone MPAS writes it to every output file (add_stream_attributes in
      ! mpas_subdriver.F). MPASSIT reads config_start_time from the history file.
      call add_config_attributes()
   end if

   if (debug) call mpas_log_write(subname // ' completed')
 contains
   !> Add every configuration option in domain_ptr % configs as a global attribute, as
   !> add_stream_attributes in MPAS-Model/src/driver/mpas_subdriver.F does.
   subroutine add_config_attributes()
     use mpas_derived_types, only : mpas_pool_iterator_type, MPAS_POOL_CONFIG, MPAS_POOL_REAL, &
                                    MPAS_POOL_INTEGER, MPAS_POOL_CHARACTER, MPAS_POOL_LOGICAL
     use mpas_pool_routines, only : mpas_pool_begin_iteration, mpas_pool_get_next_member,     &
                                    mpas_pool_get_config
     type(mpas_pool_iterator_type) :: itr
     real(rkind),        pointer :: real_att
     integer,            pointer :: int_att
     character(strkind), pointer :: char_att
     logical,            pointer :: log_att

     call mpas_pool_begin_iteration(domain_ptr % configs)
     do while (mpas_pool_get_next_member(domain_ptr % configs, itr))
        if (itr % memberType /= MPAS_POOL_CONFIG) cycle
        select case (itr % dataType)
        case (MPAS_POOL_REAL)
           call mpas_pool_get_config(domain_ptr % configs, itr % memberName, real_att)
           call add_stream_attribute(itr % memberName, real_att)
        case (MPAS_POOL_INTEGER)
           call mpas_pool_get_config(domain_ptr % configs, itr % memberName, int_att)
           call add_stream_attribute(itr % memberName, int_att)
        case (MPAS_POOL_CHARACTER)
           call mpas_pool_get_config(domain_ptr % configs, itr % memberName, char_att)
           if (len_trim(char_att) > 0) call add_stream_attribute(itr % memberName, char_att)
        case (MPAS_POOL_LOGICAL)
           call mpas_pool_get_config(domain_ptr % configs, itr % memberName, log_att)
           call add_stream_attribute(itr % memberName, log_att)
        end select
     end do
   end subroutine add_config_attributes

   !> Helper subroutine for adding a 0-d stream attribute by calling `mpas_writestreamatt` with error checking.
   !> (KCW, 2024-03-14)
   subroutine add_stream_attribute_0d(attribute_name, attribute_value)
     ! Module(s) from MPAS.
     use mpas_io_streams, only : mpas_writestreamatt
     character(*), intent(in) :: attribute_name
     class(*), intent(in) :: attribute_value

     if (debug) call mpas_log_write('Adding attribute "' // trim(adjustl(attribute_name)) // &
                                    '" to stream "' // trim(adjustl(stream_name)) // '"')

     select type (attribute_value)
     type is (character(*))
        call mpas_writestreamatt(mpas_stream, &
             trim(adjustl(attribute_name)), trim(adjustl(attribute_value)), syncval=.false., ierr=ierr)
     type is (integer)
        call mpas_writestreamatt(mpas_stream, &
             trim(adjustl(attribute_name)), attribute_value, syncval=.false., ierr=ierr)
     type is (logical)
        if (attribute_value) then
           ! Logical `.true.` becomes character string "YES".
           call mpas_writestreamatt(mpas_stream, &
                trim(adjustl(attribute_name)), 'YES', syncval=.false., ierr=ierr)
        else
           ! Logical `.false.` becomes character string "NO".
           call mpas_writestreamatt(mpas_stream, &
                trim(adjustl(attribute_name)), 'NO', syncval=.false., ierr=ierr)
        end if
     type is (real(rkind))
        call mpas_writestreamatt(mpas_stream, &
             trim(adjustl(attribute_name)), attribute_value, syncval=.false., ierr=ierr)
     class default
        call mpas_log_write(subname // ' Unsupported attribute type (Must be one of: character, integer, logical, real)', &
                            messageType=MPAS_LOG_CRIT)
     end select

     if (ierr /= mpas_stream_noerr) then
        call mpas_log_write(subname // ' Failed to add attribute "' //            &
                            trim(adjustl(attribute_name)) //                      &
                            '" to stream "' // trim(adjustl(stream_name)) // '"', &
                            messageType=MPAS_LOG_CRIT)
     end if
   end subroutine add_stream_attribute_0d

   !> Helper subroutine for adding a 1-d stream attribute by calling `mpas_writestreamatt` with error checking.
   !> (KCW, 2024-03-14)
   subroutine add_stream_attribute_1d(attribute_name, attribute_value)
     ! Module(s) from MPAS.
     use mpas_io_streams, only : mpas_writestreamatt
     character(*), intent(in) :: attribute_name
     class(*), intent(in) :: attribute_value(:)

     if (debug) call mpas_log_write(subname // 'Adding attribute "' // trim(adjustl(attribute_name)) // &
                                    '" to stream "' // trim(adjustl(stream_name)) // '"')

     select type (attribute_value)
     type is (integer)
        call mpas_writestreamatt(mpas_stream, &
             trim(adjustl(attribute_name)), attribute_value, syncval=.false., ierr=ierr)
     type is (real(rkind))
        call mpas_writestreamatt(mpas_stream, &
             trim(adjustl(attribute_name)), attribute_value, syncval=.false., ierr=ierr)
     class default
        call mpas_log_write(subname // ' Unsupported attribute type (Must be one of: integer, real)',&
                            messageType=MPAS_LOG_CRIT)
     end select

     if (ierr /= mpas_stream_noerr) then
        call mpas_log_write(subname // ' Failed to add attribute "' //            &
                            trim(adjustl(attribute_name)) //                      &
                            '" to stream "' // trim(adjustl(stream_name)) // '"', &
                            messageType=MPAS_LOG_CRIT)
     end if
   end subroutine add_stream_attribute_1d
 end subroutine dyn_mpas_init_stream_with_pool
 
 !> ########################################################################################
 !>
 !> Parse a stream name, which consists of one or more stream name fragments, and return the
 !> corresponding variable information as a list of `var_info_type`. Multiple stream name
 !> fragments should be separated by "+" (i.e., a plus, meaning "addition"
 !> operation) or "-" (i.e., a minus, meaning "subtraction" operation).
 !>
 !> A stream name fragment can be a predefined stream name (e.g., "invariant", "input", etc.)
 !> or a single variable name. For example, a stream name of "invariant+input+restart" means
 !> the union of variables in the "invariant", "input", and "restart" streams.
 !>
 !> Duplicate variable information in the resulting list is discarded.
 !>
 !> (KCW, 2024-06-01)
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ######################################################################################## 
 pure function parse_stream_name(stream_name) result(var_info_list)
   character(*), intent(in) :: stream_name
   type(var_info_type), allocatable :: var_info_list(:)

   character(*), parameter :: supported_stream_name_operator = '+-'
   character(1) :: stream_name_operator
   character(:), allocatable :: stream_name_fragment
   character(len(invariant_var_info_list % name)), allocatable :: var_name_list(:)
   integer :: i, j, n, offset
   type(var_info_type), allocatable :: var_info_list_buffer(:)

   n = len_trim(stream_name)

   if (n == 0) then
      ! Empty character string means empty list.
      var_info_list = parse_stream_name_fragment('')

      return
   end if

   i = scan(stream_name, supported_stream_name_operator)

   if (i == 0) then
      ! No operators are present in the stream name. It is just a single stream name fragment.
      stream_name_fragment = stream_name
      var_info_list = parse_stream_name_fragment(stream_name_fragment)

      return
   end if

   offset = 0
   var_info_list = parse_stream_name_fragment('')

   do while (.true.)
      ! Extract operator from the stream name.
      if (offset > 0) then
         stream_name_operator = stream_name(offset:offset)
      else
         stream_name_operator = '+'
      end if

      ! Extract stream name fragment from the stream name.
      if (i > 1) then
         stream_name_fragment = stream_name(offset + 1:offset + i - 1)
      else
         stream_name_fragment = ''
      end if
      
      ! Process the stream name fragment according to the operator.
      if (len_trim(stream_name_fragment) > 0) then
         var_info_list_buffer = parse_stream_name_fragment(stream_name_fragment)

         select case (stream_name_operator)
         case ('+')
            var_info_list = [var_info_list, var_info_list_buffer]
         case ('-')
            do j = 1, size(var_info_list_buffer)
               var_name_list = var_info_list % name
               var_info_list = pack(var_info_list, var_name_list /= var_info_list_buffer(j) % name)
            end do
         case default
            ! Do nothing for unknown operators. Should not happen at all.
         end select
      end if

      offset = offset + i

      ! Terminate loop when everything in the stream name has been processed.
      if (offset + 1 > n) then
         exit
      end if

      i = scan(stream_name(offset + 1:), supported_stream_name_operator)

      ! Run the loop one last time for the remaining stream name fragment.
      if (i == 0) then
         i = n - offset + 1
      end if
   end do

   ! Discard duplicate variable information by names.
   var_name_list = var_info_list % name
   var_info_list = var_info_list(index_unique(var_name_list))
 end function parse_stream_name

 !> ########################################################################################
 !>
 !> Parse a stream name fragment and return the corresponding variable information as a list
 !> of `var_info_type`.
 !> A stream name fragment can be a predefined stream name (e.g., "invariant", "input", etc.)
 !> or a single variable name.
 !>
 !> (KCW, 2024-06-01)
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 pure function parse_stream_name_fragment(stream_name_fragment) result(var_info_list)
   use module_mpas_config,  only : stream_list_history_indices
   use module_mpas_config,  only : stream_list_diag_indices
   use module_mpas_config,  only : stream_list_restart_indices
   use module_mpas_config,  only : stream_list_mpasout_indices

   character(*), intent(in) :: stream_name_fragment
   type(var_info_type), allocatable :: var_info_list(:)

   character(len(invariant_var_info_list % name)), allocatable :: var_name_list(:)
   type(var_info_type), allocatable :: var_info_list_buffer(:)

   select case (trim(adjustl(stream_name_fragment)))
   case ('')
      allocate(var_info_list(0))
   case ('invariant')
      allocate(var_info_list, source=invariant_var_info_list)
   case ('input')
      allocate(var_info_list, source=input_var_info_list)
   case ('restart')
      ! If stream_list provided at runtime, only include requested fields.
      if (allocated(stream_list_restart_indices)) then
         allocate(var_info_list, source=restart_var_info_list(stream_list_restart_indices))
      ! Otherwise, include all available fields from stream (default).
      else
         allocate(var_info_list, source=restart_var_info_list)
      end if
   case ('output')
      ! If stream_list provided at runtime, only include requested fields.
      if (allocated(stream_list_history_indices)) then
         allocate(var_info_list, source=history_var_info_list(stream_list_history_indices))
      ! Otherwise, include all available fields from stream (default).
      else
         allocate(var_info_list, source=history_var_info_list)
      end if
   case ('lbc_in')
      allocate(var_info_list, source=lbc_in_var_info_list)
   case ('sfc_input')
      allocate(var_info_list, source=sfc_input_var_info_list)
   case ('ugwp_oro_data')
      allocate(var_info_list, source=ugwp_oro_data_var_info_list)
   case ('diag_phys')
      ! If stream_list provided at runtime, only include requested fields.
      if (allocated(stream_list_diag_indices)) then
         allocate(var_info_list, source=diag_phys_var_info_list(stream_list_diag_indices))
         ! Otherwise, include all available fields from stream (default).
      else
         allocate(var_info_list, source=diag_phys_var_info_list)
      end if
   case ('mpasout')
      ! If stream_list provided at runtime, only include requested fields (read and write).
      ! Otherwise, include all available fields from stream (default).
      if (allocated(stream_list_mpasout_indices)) then
         allocate(var_info_list, source=mpasout_var_info_list(stream_list_mpasout_indices))
      else
         allocate(var_info_list, source=mpasout_var_info_list)
      end if
   case default
      allocate(var_info_list(0))

      var_name_list = invariant_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(invariant_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if

      var_name_list = input_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(input_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if

      var_name_list = restart_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(restart_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if

      var_name_list = history_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(history_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if

      var_name_list = lbc_in_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(lbc_in_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if

      var_name_list = ugwp_oro_data_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(ugwp_oro_data_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if

      var_name_list = diag_phys_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(diag_phys_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if

      var_name_list = mpasout_var_info_list % name

      if (any(var_name_list == trim(adjustl(stream_name_fragment)))) then
         var_info_list_buffer = pack(mpasout_var_info_list, var_name_list == trim(adjustl(stream_name_fragment)))
         var_info_list = [var_info_list, var_info_list_buffer]
      end if
   end select
 end function parse_stream_name_fragment

 !> ########################################################################################
 !>
 !> Return the index of unique elements in `array`, which can be any intrinsic data types,
 !> as an integer array.
 !> If `array` contains zero element or is of unsupported data types, an empty integer array
 !> is produced. For example, `index_unique([1, 2, 3, 1, 2, 3, 4, 5])` returns `[1, 2, 3, 7, 8]`.
 !>
 !> (KCW, 2024-03-22)
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 pure function index_unique(array)
   use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64

   class(*), intent(in) :: array(:)
   integer, allocatable :: index_unique(:)

   character(:), allocatable :: array_c(:)
   integer :: i, n
   logical :: mask_unique(size(array))

   n = size(array)

   if (n == 0) then
      allocate(index_unique(0))

      return
   end if

   mask_unique = .false.

   select type (array)
   type is (character(*))
      ! Workaround for a bug in GNU Fortran >= 12. This is perhaps the manifestation of GCC Bugzilla Bug 100819.
      ! When a character string array is passed as the actual argument to an unlimited polymorphic dummy argument,
      ! its array index and length parameter are mishandled.
      allocate(character(len(array)) :: array_c(size(array)))

      array_c(:) = array(:)

      do i = 1, n
         if (.not. any(array_c(i) == array_c .and. mask_unique)) then
            mask_unique(i) = .true.
         end if
      end do
      deallocate(array_c)
   type is (integer(int32))
      do i = 1, n
         if (.not. any(array(i) == array .and. mask_unique)) then
            mask_unique(i) = .true.
         end if
      end do
   type is (integer(int64))
      do i = 1, n
         if (.not. any(array(i) == array .and. mask_unique)) then
            mask_unique(i) = .true.
         end if
      end do
   type is (logical)
      do i = 1, n
         if (.not. any((array(i) .eqv. array) .and. mask_unique)) then
            mask_unique(i) = .true.
         end if
      end do
   type is (real(real32))
      do i = 1, n
         if (.not. any(array(i) == array .and. mask_unique)) then
            mask_unique(i) = .true.
         end if
      end do
   type is (real(real64))
      do i = 1, n
         if (.not. any(array(i) == array .and. mask_unique)) then
            mask_unique(i) = .true.
         end if
      end do
   class default
      allocate(index_unique(0))

      return
   end select
 
   index_unique = pack([(i, i = 1, n)], mask_unique)
 end function index_unique
 !> ########################################################################################
 !> subroutine dyn_mpas_check_variable_status
 !>
 !> summary: Check and return variable status on the given file.
 !> author: Kuan-Chih Wang
 !> date: 2024-06-04
 !>
 !> On the given file (i.e., `pio_file`), this subroutine checks whether the
 !> given variable (i.e., `var_info`) is present, and whether it is "TKR"
 !> compatible with what MPAS expects. "TKR" means type, kind, and rank.
 !> This subroutine can handle both ordinary variables and variable arrays.
 !> They are indicated by the `var` and `var_array` elements, respectively,
 !> in MPAS registry. For an ordinary variable, the checks are performed on
 !> itself. Otherwise, for a variable array, the checks are performed on its
 !> constituent parts instead.
 !>
 !> \update: Dustin Swales April 2025 - Modified for use in UWM
 !>
 !> ########################################################################################
 subroutine dyn_mpas_check_variable_status(var_is_present, var_is_tkr_compatible, pio_file,&
                                           var_info, debug)
   ! Module(s) from external libraries.
   use pio, only: file_desc_t, pio_file_is_open, pio_char, pio_int, pio_real, pio_double,  &
                  pio_inq_varid, pio_inq_varndims, pio_inq_vartype, pio_noerr
   ! Module(s) from MPAS.
   use mpas_derived_types, only : field0dchar, field1dchar, field0dinteger, field1dinteger,&
                                  field2dinteger, field3dinteger, field0dreal, field1dreal,&
                                  field2dreal, field3dreal, field4dreal, field5dreal
   use mpas_kind_types,    only : r4kind, r8kind
   use mpas_pool_routines, only : mpas_pool_get_field
   use mpas_log,           only : mpas_log_write
   use mpas_derived_types, only : MPAS_Time_Type, MPAS_LOG_ERR, MPAS_LOG_WARN, MPAS_LOG_CRIT
   use ufs_mpas_tools,     only : stringify

   logical, allocatable, intent(out) :: var_is_present(:)
   logical, allocatable, intent(out) :: var_is_tkr_compatible(:)
   type(file_desc_t), pointer, intent(in) :: pio_file
   type(var_info_type), intent(in) :: var_info
   logical, intent(in) :: debug

   character(*), parameter :: subname = 'dyn_mpas_io::dyn_mpas_check_variable_status'
   character(strkind), allocatable :: var_name_list(:)
   integer :: i, ierr, varid, varndims, vartype
   type(field0dchar), pointer :: field_0d_char
   type(field1dchar), pointer :: field_1d_char
   type(field0dinteger), pointer :: field_0d_integer
   type(field1dinteger), pointer :: field_1d_integer
      type(field2dinteger), pointer :: field_2d_integer
   type(field3dinteger), pointer :: field_3d_integer
   type(field0dreal), pointer :: field_0d_real
   type(field1dreal), pointer :: field_1d_real
   type(field2dreal), pointer :: field_2d_real
   type(field3dreal), pointer :: field_3d_real
   type(field4dreal), pointer :: field_4d_real
   type(field5dreal), pointer :: field_5d_real

   if (debug) call mpas_log_write(subname // ' entered')

   nullify(field_0d_char)
   nullify(field_1d_char)
   nullify(field_0d_integer)
   nullify(field_1d_integer)
   nullify(field_2d_integer)
   nullify(field_3d_integer)
   nullify(field_0d_real)
   nullify(field_1d_real)
   nullify(field_2d_real)
   nullify(field_3d_real)
   nullify(field_4d_real)
   nullify(field_5d_real)

   ! Extract a list of variable names to check on the file.
   ! For an ordinary variable, this list just contains its name.
   ! For a variable array, this list contains the names of its constituent parts.
   select case (trim(adjustl(var_info % type)))
   case ('character')
      select case (var_info % rank)
      case (0)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_0d_char, timelevel=1)

         if (.not. associated(field_0d_char)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_0d_char % isvararray .and. associated(field_0d_char % constituentnames)) then
            allocate(var_name_list(size(field_0d_char % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_0d_char % constituentnames(:)
         end if

         nullify(field_0d_char)
      case (1)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_1d_char, timelevel=1)

         if (.not. associated(field_1d_char)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_1d_char % isvararray .and. associated(field_1d_char % constituentnames)) then
            allocate(var_name_list(size(field_1d_char % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_1d_char % constituentnames(:)
         end if

         nullify(field_1d_char)
      case default
         call mpas_log_write(subname // ' Unsupported variable rank ' //        &
                             stringify([var_info % rank]) //                    &
                             ' for "' // trim(adjustl(var_info % name)) // '"', &
                             messageType=MPAS_LOG_CRIT)
      end select
   case ('integer')
      select case (var_info % rank)
      case (0)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_0d_integer, timelevel=1)

         if (.not. associated(field_0d_integer)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_0d_integer % isvararray .and. associated(field_0d_integer % constituentnames)) then
            allocate(var_name_list(size(field_0d_integer % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_0d_integer % constituentnames(:)
         end if

         nullify(field_0d_integer)
      case (1)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_1d_integer, timelevel=1)

         if (.not. associated(field_1d_integer)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_1d_integer % isvararray .and. associated(field_1d_integer % constituentnames)) then
            allocate(var_name_list(size(field_1d_integer % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_1d_integer % constituentnames(:)
         end if

         nullify(field_1d_integer)
      case (2)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_2d_integer, timelevel=1)

         if (.not. associated(field_2d_integer)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_2d_integer % isvararray .and. associated(field_2d_integer % constituentnames)) then
            allocate(var_name_list(size(field_2d_integer % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_2d_integer % constituentnames(:)
         end if

         nullify(field_2d_integer)
      case (3)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_3d_integer, timelevel=1)

         if (.not. associated(field_3d_integer)) then
            call mpas_log_write(subname // ' Failed to find variable "' // &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_3d_integer % isvararray .and. associated(field_3d_integer % constituentnames)) then
            allocate(var_name_list(size(field_3d_integer % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_3d_integer % constituentnames(:)
         end if

         nullify(field_3d_integer)
      case default
         call mpas_log_write(subname // ' Unsupported variable rank ' // &
                             stringify([var_info % rank]) //                    &
                             ' for "' // trim(adjustl(var_info % name)) // '"', &
                             messageType=MPAS_LOG_CRIT)
      end select
   case ('real')
      select case (var_info % rank)
      case (0)

         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_0d_real, timelevel=1)

         if (.not. associated(field_0d_real)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_0d_real % isvararray .and. associated(field_0d_real % constituentnames)) then
            allocate(var_name_list(size(field_0d_real % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_0d_real % constituentnames(:)
         end if

         nullify(field_0d_real)
      case (1)

         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_1d_real, timelevel=1)

         if (.not. associated(field_1d_real)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_1d_real % isvararray .and. associated(field_1d_real % constituentnames)) then
            allocate(var_name_list(size(field_1d_real % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_1d_real % constituentnames(:)
         end if

         nullify(field_1d_real)
      case (2)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_2d_real, timelevel=1)

         if (.not. associated(field_2d_real)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_2d_real % isvararray .and. associated(field_2d_real % constituentnames)) then
            allocate(var_name_list(size(field_2d_real % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_2d_real % constituentnames(:)
         end if

         nullify(field_2d_real)
      case (3)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_3d_real, timelevel=1)
         if (.not. associated(field_3d_real)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if
         if (field_3d_real % isvararray .and. associated(field_3d_real % constituentnames)) then
            allocate(var_name_list(size(field_3d_real % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_3d_real % constituentnames(:)
         end if
         nullify(field_3d_real)
      case (4)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_4d_real, timelevel=1)

         if (.not. associated(field_4d_real)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_4d_real % isvararray .and. associated(field_4d_real % constituentnames)) then
            allocate(var_name_list(size(field_4d_real % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_4d_real % constituentnames(:)
         end if

         nullify(field_4d_real)
      case (5)
         call mpas_pool_get_field(domain_ptr % blocklist % allfields, &
              trim(adjustl(var_info % name)), field_5d_real, timelevel=1)

         if (.not. associated(field_5d_real)) then
            call mpas_log_write(subname // ' Failed to find variable "' //        &
                                trim(adjustl(var_info % name)) // '"',            &
                                messageType=MPAS_LOG_CRIT)
         end if

         if (field_5d_real % isvararray .and. associated(field_5d_real % constituentnames)) then
            allocate(var_name_list(size(field_5d_real % constituentnames)), stat=ierr)

            if (ierr /= 0) then
               call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                                   messageType=MPAS_LOG_CRIT)
            end if

            var_name_list(:) = field_5d_real % constituentnames(:)
         end if

         nullify(field_5d_real)
      case default
         call mpas_log_write(subname // ' Unsupported variable rank ' //        &
                             stringify([var_info % rank]) //                    &
                             ' for "' // trim(adjustl(var_info % name)) // '"', &
                             messageType=MPAS_LOG_CRIT)
      end select
   case default
      call mpas_log_write(subname // ' Unsupported variable type ' //        &
                          stringify([var_info % type]) //                    &
                          ' for "' // trim(adjustl(var_info % name)) // '"', &
                          messageType=MPAS_LOG_CRIT)
   end select

   if (.not. allocated(var_name_list)) then
      allocate(var_name_list(1), stat=ierr)

      if (ierr /= 0) then
         call mpas_log_write(subname // ' Failed to allocate var_name_list', &
                             messageType=MPAS_LOG_CRIT)
      end if

      var_name_list(1) = var_info % name
   end if

   allocate(var_is_present(size(var_name_list)), stat=ierr)

   if (ierr /= 0) then
      call mpas_log_write(subname // ' Failed to allocate var_is_present', &
                          messageType=MPAS_LOG_CRIT)
   end if

   var_is_present(:) = .false.
   allocate(var_is_tkr_compatible(size(var_name_list)), stat=ierr)
   if (ierr /= 0) then
      call mpas_log_write(subname // ' Failed to allocate var_is_tkr_compatible', &
                          messageType=MPAS_LOG_CRIT)
   end if

   var_is_tkr_compatible(:) = .false.
   if (.not. associated(pio_file)) then
      return
   end if

   if (.not. pio_file_is_open(pio_file)) then
      return
   end if

   if (debug) call mpas_log_write('Checking variable "' // trim(adjustl(var_info % name)) // &
                                   '" for presence and TKR compatibility')
   do i = 1, size(var_name_list)
      ! Check if the variable is present on the file.
      ierr = pio_inq_varid(pio_file, trim(adjustl(var_name_list(i))), varid)

      if (ierr /= pio_noerr) then
         cycle
      end if

      var_is_present(i) = .true.

      ! Check if the variable is "TK"R compatible between MPAS and the file.
      ierr = pio_inq_vartype(pio_file, varid, vartype)

      if (ierr /= pio_noerr) then
         cycle
      end if

      select case (trim(adjustl(var_info % type)))
      case ('character')
         if (vartype /= pio_char) then
            cycle
         end if
      case ('integer')
         if (vartype /= pio_int) then
            cycle
        end if
      case ('real')
         ! When MPAS dynamical core is compiled at single precision, pairing it with double precision input data
         ! is not allowed to prevent loss of precision.
         if (rkind == r4kind .and. vartype /= pio_real) then

            cycle
         end if

         ! When MPAS dynamical core is compiled at double precision, pairing it with single and double precision
         ! input data is allowed.
         if (rkind == r8kind .and. vartype /= pio_real .and. vartype /= pio_double) then

            cycle
         end if
      case default
         cycle
      end select

      ! Check if the variable is TK"R" compatible between MPAS and the file.
      ierr = pio_inq_varndims(pio_file, varid, varndims)
      if (ierr /= pio_noerr) then
         cycle
      end if

      if (varndims /= var_info % rank) then
         cycle
      end if

      var_is_tkr_compatible(i) = .true.
   end do

   if (debug) then
      call mpas_log_write('var_name_list = ' // stringify(var_name_list))
      call mpas_log_write('var_is_present = ' // stringify(var_is_present))
      call mpas_log_write('var_is_tkr_compatible = ' // stringify(var_is_tkr_compatible))
      call mpas_log_write(subname // ' completed')
   end if
   
 end subroutine dyn_mpas_check_variable_status

end module ufs_mpas_io
