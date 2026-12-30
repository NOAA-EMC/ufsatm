!> ###########################################################################################
!> \file ufs_mpas_io_phys_restart.F90
!>
!> Write and read the CCPP physics state of a UFS-MPAS restart (restart_phys.<t>.nc).
!>
!> The MPAS restart stream (restart.<t>.nc, ufs_mpas_io_restart) holds the dynamics. The
!> physics state that CCPP keeps from one time step to the next lives in the CCPP data
!> containers, not in the MPAS pools, so it goes to a second file, with the same fields
!> UFS-FV3 writes to its sfc_data and phy_data restart files:
!>
!>   1) GFS_restart_populate (ccpp/driver/GFS_restart.F90): phy_f2d/phy_f3d, cloud
!>      properties, and the scheme-dependent fields (RUC, MYNN surface layer and EDMF,
!>      TEMPO aerosols, ...) -> the FV3 phy_data fields.
!>   2) Sfc_io_data_type (io/fv3atm_sfc_io.F90): the surface properties (GFS_sfcprop_type)
!>      for the LSM in use, NSST, ... -> the FV3 sfc_data fields.
!>   3) The accumulated precipitation and runoff (GFS_diag_type) that UFS-MPAS writes as
!>      rainnc, snownc, prec_acc_*, sfcrunoff, ... (FV3 restarts these only through the
!>      diag_table "*_ave" fields).
!>
!> The physics columns are the MPAS cells 1..nCellsSolve, so each field is written on the
!> MPAS cell decomposition (indexToCellID), in double precision (kind_phys), with PIO:
!>   2-D fields: (nCells)        3-D fields: (nz<L>, nCells), L = number of levels
!>
!> Not included: stochastic physics patterns (SPPT, ...), and the Interstitial data, which
!> CCPP recomputes every time step.
!> ###########################################################################################
module ufs_mpas_io_phys_restart
  use ccpp_kinds,          only : kind_phys
  use ufs_mpas_io_mod,     only : domain_ptr
  use mpas_log,            only : mpas_log_write
  use mpas_derived_types,  only : MPAS_LOG_CRIT, MPAS_LOG_WARN
  use mpas_kind_types,     only : StrKIND
  use GFS_restart,         only : GFS_restart_type, GFS_restart_populate
  use GFS_diagnostics,     only : GFS_externaldiag_type
  use fv3atm_sfc_io,       only : Sfc_io_data_type
  use block_control_mod,   only : block_control_type
  use pio,                 only : file_desc_t, io_desc_t, var_desc_t, iosystem_desc_t
  use pio,                 only : PIO_OFFSET_KIND, PIO_DOUBLE, PIO_NOERR, PIO_GLOBAL
  implicit none
  private

  public :: ufs_mpas_write_phys_restart
  public :: ufs_mpas_read_phys_restart

  !> One field of the physics restart file: a pointer into the CCPP data (2-D) or the
  !> transfer arrays (3-D), with nlev levels (1 for 2-D fields).
  type :: phys_rst_field
     character(len=64)        :: name = ''
     integer                  :: nlev = 1
     real(kind_phys), pointer :: f2(:)   => null()   !< (im)
     real(kind_phys), pointer :: f3(:,:) => null()   !< (im, nlev)
  end type phys_rst_field

  !> Containers that the field pointers point into; kept between calls.
  type(GFS_restart_type), allocatable, target, save :: Restart(:)
  type(Sfc_io_data_type),               target, save :: sfc
  type(block_control_type),                     save :: Atm_block
  logical,                                      save :: atm_block_ready = .false.

  !> Limited area: boundary values (lbc_scalars, time level 2) of the scalars, (im, nVertLevels,
  !> num_scalars). Scalars without LBC data (e.g. o3mr, sgs_tke) are held at the state of the
  !> first LBC call, i.e. at the first dynamics step, after the first physics step (which
  !> fills o3mr from climatology when the IC has none). A restart reads them back into
  !> lbc_hold_scalars (ufs_mpas_boundaries) for its first LBC call.
  real(kind_phys), allocatable, target, save :: lbc_buf(:,:,:)

  !> FV3 writes the surface fields as a restart (warm start) file; so do we.
  logical, parameter :: sfc_warm_start = .true.

contains

  !> #########################################################################################
  !> Write restart_phys.<timestamp>.nc with the CCPP physics state.
  !>
  !> \param[in] timestamp  File time stamp, as for restart.<timestamp>.nc (YYYY-MM-DD_hh.mm.ss)
  !> #########################################################################################
  subroutine ufs_mpas_write_phys_restart(timestamp, debug)
    use pio,                only : pio_createfile, pio_closefile, pio_def_dim, pio_def_var,  &
                                   pio_enddef, pio_put_att, pio_write_darray, PIO_CLOBBER,    &
                                   PIO_IOTYPE_NETCDF, PIO_IOTYPE_PNETCDF
    use module_mpas_config, only : pio_subsystem_output, pio_iotype, pio_ioformat
    use CCPP_data,          only : surface => GFS_sfcprop, control => GFS_control
    character(len=*), intent(in) :: timestamp
    logical,          intent(in) :: debug
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_io_phys_restart::ufs_mpas_write_phys_restart'
    type(phys_rst_field), allocatable :: fields(:)
    type(file_desc_t) :: pfile
    type(var_desc_t), allocatable :: vdesc(:)
    integer, allocatable :: levs(:), dimid_lev(:)
    integer :: ierr, n, il, ncs, ncg, dimid_cells
    character(len=:), allocatable :: filename
    character(len=16) :: cl

    filename = 'restart_phys.'//trim(timestamp)//'.nc'
    call mpas_log_write('Writing CCPP physics restart file: '//filename)

    ! Copy the surface properties into the transfer arrays, then build the field list.
    call build_field_list(fields, ncs, ncg)
    call sfc%copy_from_grid(control, Atm_block, surface)
    call lbc_buf_exchange(.false.)

    ! Create the file (netCDF format as set by pio_netcdf_format in ufs.configure)
    if (pio_iotype == PIO_IOTYPE_NETCDF .or. pio_iotype == PIO_IOTYPE_PNETCDF) then
       ierr = pio_createfile(pio_subsystem_output, pfile, pio_iotype, filename, ior(PIO_CLOBBER, pio_ioformat))
    else
       ierr = pio_createfile(pio_subsystem_output, pfile, pio_iotype, filename)
    end if
    if (ierr /= PIO_NOERR) call mpas_log_write(subname//' pio_createfile failed for '//filename, &
                                               messageType=MPAS_LOG_CRIT)

    ! Dimensions: nCells, and one per distinct number of levels.
    call distinct_levels(fields, levs)
    allocate(dimid_lev(size(levs)))
    ierr = pio_def_dim(pfile, 'nCells', ncg, dimid_cells)
    do il = 1, size(levs)
       if (levs(il) == 1) cycle
       write(cl,'(i0)') levs(il)
       ierr = pio_def_dim(pfile, 'nz'//trim(cl), levs(il), dimid_lev(il))
    end do

    ! Variables
    allocate(vdesc(size(fields)))
    do n = 1, size(fields)
       il = findloc(levs, fields(n)%nlev, dim=1)
       if (fields(n)%nlev == 1) then
          ierr = pio_def_var(pfile, trim(fields(n)%name), PIO_DOUBLE, [dimid_cells], vdesc(n))
       else
          ierr = pio_def_var(pfile, trim(fields(n)%name), PIO_DOUBLE, [dimid_lev(il), dimid_cells], vdesc(n))
       end if
       if (ierr /= PIO_NOERR) call mpas_log_write(subname//' pio_def_var failed for '//trim(fields(n)%name), &
                                                  messageType=MPAS_LOG_CRIT)
    end do
    ierr = pio_put_att(pfile, PIO_GLOBAL, 'valid_time', trim(timestamp))
    ierr = pio_put_att(pfile, PIO_GLOBAL, 'description', 'UFS-MPAS CCPP physics restart')
    ierr = pio_enddef(pfile)

    ! Data, one decomposition per number of levels.
    call transfer_fields(.false., fields, levs, pfile, vdesc, ncs, ncg, debug)

    call pio_closefile(pfile)
    deallocate(fields, vdesc, levs, dimid_lev)

  end subroutine ufs_mpas_write_phys_restart

  !> #########################################################################################
  !> Read restart_phys.<t>.nc into the CCPP data containers. Call after the containers are
  !> allocated and filled from MPAS (MPAS_initialize, ufs_mpas_*_to_physics) and before the
  !> CCPP init steps, with control%restart = .true., as UFS-FV3 reads its restart files.
  !>
  !> \param[in]  filename   Physics restart file
  !> \param[out] valid_time File time stamp (YYYY-MM-DD_hh.mm.ss), for the caller to check
  !> #########################################################################################
  subroutine ufs_mpas_read_phys_restart(filename, valid_time, debug)
    use pio,                only : pio_openfile, pio_closefile, pio_get_att, PIO_NOWRITE,    &
                                   pio_seterrorhandling, PIO_BCAST_ERROR
    use module_mpas_config, only : pio_subsystem_ic, pio_iotype
    use CCPP_data,          only : surface => GFS_sfcprop, control => GFS_control
    character(len=*), intent(in)  :: filename
    character(len=*), intent(out) :: valid_time
    logical,          intent(in)  :: debug
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_io_phys_restart::ufs_mpas_read_phys_restart'
    type(phys_rst_field), allocatable :: fields(:)
    type(file_desc_t) :: pfile
    type(var_desc_t), allocatable :: vdesc(:)
    integer, allocatable :: levs(:)
    integer :: ierr, n, ncs, ncg
    logical :: file_exists

    call mpas_log_write('Reading CCPP physics restart file: '//trim(filename))
    inquire(file=trim(filename), exist=file_exists)
    if (.not. file_exists) call mpas_log_write(subname//' Cannot find '//trim(filename), &
                                               messageType=MPAS_LOG_CRIT)
    ierr = pio_openfile(pio_subsystem_ic, pfile, pio_iotype, trim(filename), PIO_NOWRITE)
    if (ierr /= PIO_NOERR) call mpas_log_write(subname//' pio_openfile failed for '//trim(filename), &
                                               messageType=MPAS_LOG_CRIT)
    call pio_seterrorhandling(pfile, PIO_BCAST_ERROR)

    valid_time = ''
    ierr = pio_get_att(pfile, PIO_GLOBAL, 'valid_time', valid_time)

    ! Same field list as when the file was written (same physics configuration).
    call build_field_list(fields, ncs, ncg)
    call distinct_levels(fields, levs)

    allocate(vdesc(size(fields)))
    call find_vars(pfile, fields, vdesc)
    call transfer_fields(.true., fields, levs, pfile, vdesc, ncs, ncg, debug)
    call pio_closefile(pfile)
    call lbc_buf_exchange(.true.)

    ! Surface properties: transfer arrays -> GFS_sfcprop. On reading, Sfc_io_transfer also
    ! rederives the land/lake/ocean fractions, slmsk and stype as UFS-FV3 does after reading
    ! its orography and sfc_data files (e.g. stype 14 -> 0, zorlwav = zorlw). UFS-MPAS sets
    ! the fractions once at initialization and never applies that logic in a continuous
    ! run, so keep them and take slmsk/stype as written.
    call sfc_keep(.true.)
    call sfc%copy_to_grid(control, Atm_block, surface, sfc_warm_start)
    call sfc_keep(.false.)

    deallocate(fields, vdesc, levs)

  contains

    subroutine sfc_keep(save)
      logical, intent(in) :: save
      real(kind_phys), allocatable, save :: landfrac(:), lakefrac(:), oceanfrac(:), zorlwav(:)
      integer :: i, k
      if (save) then
         landfrac = surface%landfrac ; lakefrac = surface%lakefrac
         oceanfrac = surface%oceanfrac
         if (associated(surface%zorlwav)) zorlwav = surface%zorlwav
         return
      end if
      surface%landfrac = landfrac ; surface%lakefrac = lakefrac ; surface%oceanfrac = oceanfrac
      if (associated(surface%zorlwav)) surface%zorlwav = zorlwav
      deallocate(landfrac, lakefrac, oceanfrac)
      if (allocated(zorlwav)) deallocate(zorlwav)
      do k = 1, size(sfc%name2)
         select case (trim(sfc%name2(k)))
         case ('slmsk')
            do i = 1, size(surface%slmsk)
               surface%slmsk(i) = sfc%var2(i,1,k)
            end do
         case ('stype')
            do i = 1, size(surface%stype)
               surface%stype(i) = nint(sfc%var2(i,1,k))
            end do
         end select
      end do
    end subroutine sfc_keep

  end subroutine ufs_mpas_read_phys_restart

  !> #########################################################################################
  !> Build the list of physics restart fields (pointers into the CCPP data and the surface
  !> transfer arrays). Also returns the local (ncs) and global (ncg) number of cells.
  !> #########################################################################################
  subroutine build_field_list(fields, ncs, ncg)
    use mpas_pool_routines, only : mpas_pool_get_dimension
    use mpas_dmpar,         only : mpas_dmpar_sum_int
    use GFS_typedefs,       only : GFS_init_type
    use CCPP_data,          only : control  => GFS_control,  statein   => GFS_statein,   &
                                   stateout => GFS_stateout, surface   => GFS_sfcprop,   &
                                   coupling => GFS_coupling, grid      => GFS_grid,      &
                                   tbd      => GFS_tbd,      cldprop   => GFS_cldprop,   &
                                   radtend  => GFS_radtend,  diag      => GFS_intdiag
    type(phys_rst_field), allocatable, intent(out) :: fields(:)
    integer, intent(out) :: ncs, ncg
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_io_phys_restart::build_field_list'
    type(GFS_init_type) :: Init_parm
    type(GFS_externaldiag_type), allocatable :: ExtDiag(:)
    type(phys_rst_field) :: list(1000)
    integer, pointer :: nCellsSolve
    integer :: nf, n, k, nb
    character(len=8) :: cb
    character(len=StrKIND), allocatable :: names(:)

    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'nCellsSolve', nCellsSolve)
    ncs = nCellsSolve
    call mpas_dmpar_sum_int(domain_ptr % dminfo, ncs, ncg)
    if (size(surface%slmsk) /= ncs) then
       call mpas_log_write(subname//' physics columns /= nCellsSolve', messageType=MPAS_LOG_CRIT)
    end if
    call setup_atm_block(control, ncs)

    nf = 0

    ! 1) GFS_restart_populate (FV3 phy_data). No external (diag_table) fields.
    allocate(ExtDiag(0))
    if (allocated(Restart)) deallocate(Restart)
    call GFS_restart_populate(Restart, control, statein, stateout, surface, coupling, grid, &
                              tbd, cldprop, radtend, diag, Init_parm, ExtDiag)
    do n = 1, size(Restart)
       if (Restart(n)%axes == 2) then
          if (associated(Restart(n)%data%var2)) call add2(Restart(n)%name, Restart(n)%data%var2)
       else if (Restart(n)%axes == 3) then
          if (associated(Restart(n)%data%var3)) call add3(Restart(n)%name, Restart(n)%data%var3)
       end if
    end do

    ! 2) Surface properties (FV3 sfc_data), through the fv3atm_sfc_io transfer arrays.
    if (sfc%allocate_arrays(control, Atm_block, .false., sfc_warm_start)) then
       call sfc%fill_2d_names(control, sfc_warm_start)
    end if
    call sfc%fill_3d_names(control, sfc_warm_start)
    do n = 1, size(sfc%name2)
       if (len_trim(sfc%name2(n)) == 0) cycle
       call add2(sfc%name2(n), sfc%var2(:,1,n))
    end do
    if (associated(sfc%var3ice)) call add3(sfc%name3(0), sfc%var3ice(:,1,:))
    do n = 1, sfc%nvar3
       call add3(sfc%name3(n), sfc%var3(:,1,:,n))
    end do
    if (control%lsm == control%lsm_noahmp) then
       do n = 4, 6
          call add3(sfc%name3(n), sfc%var3sn(:,1,:,n))
       end do
       call add3(sfc%name3(7), sfc%var3eq(:,1,:,7))
       call add3(sfc%name3(8), sfc%var3zn(:,1,:,8))
    end if

    ! 3) Accumulated precipitation and runoff (run totals and the fhzero buckets).
    if (associated(diag%totprcp)) call add2('diag_totprcp', diag%totprcp)
    if (associated(diag%cnvprcp)) call add2('diag_cnvprcp', diag%cnvprcp)
    if (associated(diag%totice))  call add2('diag_totice',  diag%totice)
    if (associated(diag%totsnw))  call add2('diag_totsnw',  diag%totsnw)
    if (associated(diag%totgrp))  call add2('diag_totgrp',  diag%totgrp)
    if (associated(diag%toticeb)) call add2('diag_toticeb', diag%toticeb)
    if (associated(diag%totsnwb)) call add2('diag_totsnwb', diag%totsnwb)
    if (associated(diag%totgrpb)) call add2('diag_totgrpb', diag%totgrpb)
    if (associated(diag%frzr))    call add2('diag_frzr',    diag%frzr)
    if (associated(diag%frzrb))   call add2('diag_frzrb',   diag%frzrb)
    ! RUC accumulators that the UFS-FV3 surface restart list does not carry: snowfall water
    ! equivalent (acsnow, written to mpasout) and snowmelt (snowmt). (snowfallac is in it.)
    if (control%lsm == control%lsm_ruc) then
       if (associated(surface%acsnow_land)) call add2('ruc_acsnow_land', surface%acsnow_land)
       if (associated(surface%acsnow_ice))  call add2('ruc_acsnow_ice',  surface%acsnow_ice)
       if (associated(diag%snowmt_land))    call add2('diag_snowmt_land', diag%snowmt_land)
       if (associated(diag%snowmt_ice))     call add2('diag_snowmt_ice',  diag%snowmt_ice)
    end if
    if (associated(diag%srunoff)) call add2('diag_srunoff', diag%srunoff)
    if (associated(diag%runoff))  call add2('diag_runoff',  diag%runoff)
    if (associated(diag%totprcpb) .and. associated(diag%cnvprcpb)) then
       do nb = 1, size(diag%totprcpb, 2)
          write(cb,'(i0)') nb
          call add2('diag_totprcpb_'//trim(cb), diag%totprcpb(:,nb))
          call add2('diag_cnvprcpb_'//trim(cb), diag%cnvprcpb(:,nb))
       end do
    end if

    ! 4) Limited area: boundary values of the scalars (see lbc_buf).
    call lbc_scalar_names(names)
    if (allocated(names)) then
       if (.not. allocated(lbc_buf)) allocate(lbc_buf(ncs, control%levs, size(names)))
       do n = 1, size(names)
          call add3('lbc_hold_'//trim(names(n)), lbc_buf(:,:,n))
       end do
    end if

    allocate(fields(nf))
    fields(:) = list(1:nf)

  contains

    ! The actual arguments are pointer arrays (or sections of them), so the pointers set
    ! here stay associated with the CCPP data after the call.
    subroutine add2(name, f)
      character(len=*),        intent(in) :: name
      real(kind_phys), target :: f(:)
      call check_new(name)
      nf = nf + 1
      list(nf)%name =  trim(name)
      list(nf)%nlev =  1
      list(nf)%f2   => f
    end subroutine add2

    subroutine add3(name, f)
      character(len=*),        intent(in) :: name
      real(kind_phys), target :: f(:,:)
      call check_new(name)
      nf = nf + 1
      list(nf)%name =  trim(name)
      list(nf)%nlev =  size(f, 2)
      list(nf)%f3   => f
    end subroutine add3

    subroutine check_new(name)
      character(len=*), intent(in) :: name
      integer :: i
      if (nf >= size(list)) call mpas_log_write(subname//' too many physics restart fields', &
                                                messageType=MPAS_LOG_CRIT)
      do i = 1, nf
         if (trim(list(i)%name) == trim(name)) then
            call mpas_log_write(subname//' duplicate physics restart field '//trim(name), &
                                messageType=MPAS_LOG_CRIT)
         end if
      end do
    end subroutine check_new

  end subroutine build_field_list

  !> #########################################################################################
  !> One physics block per CCPP chunk, on a 1 x im "grid" (the MPAS cells), so that the
  !> fv3atm_sfc_io transfer routines map physics column i to transfer-array element (i,1).
  !> #########################################################################################
  !> Names of the scalars in the limited-area boundary state (lbc_scalars); not allocated
  !> without lateral boundary conditions.
  subroutine lbc_scalar_names(names)
    use mpas_derived_types, only : mpas_pool_type, field3DReal
    use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_get_field, mpas_pool_get_config
    character(len=StrKIND), allocatable, intent(out) :: names(:)
    type(mpas_pool_type), pointer :: lbc
    type(field3DReal),    pointer :: lbc_scalars
    logical,              pointer :: apply_lbcs
    nullify(apply_lbcs)
    call mpas_pool_get_config(domain_ptr % blocklist % configs, 'config_apply_lbcs', apply_lbcs)
    if (.not. associated(apply_lbcs)) return
    if (.not. apply_lbcs) return
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'lbc', lbc)
    call mpas_pool_get_field(lbc, 'lbc_scalars', lbc_scalars, 2)
    allocate(names(size(lbc_scalars % constituentNames)))
    names(:) = lbc_scalars % constituentNames(:)
  end subroutine lbc_scalar_names

  !> Writing (reading = .false.): lbc_scalars (time level 2) -> lbc_buf.
  !> Reading: lbc_buf -> lbc_hold_scalars, including the halo cells (exchanged through the
  !> scalars_tend array, which ufs_physics_to_mpas resets before each use).
  subroutine lbc_buf_exchange(reading)
    use mpas_kind_types,     only : RKIND
    use mpas_derived_types,  only : mpas_pool_type
    use mpas_pool_routines,  only : mpas_pool_get_subpool, mpas_pool_get_array
    use ufs_mpas_io,         only : dyn_mpas_exchange_halo
    use ufs_mpas_boundaries, only : lbc_hold_scalars
    logical, intent(in) :: reading
    type(mpas_pool_type), pointer :: pool
    real(RKIND), pointer :: a(:,:,:)
    integer :: i, k, j, ncs, nlev, nscal
    if (.not. allocated(lbc_buf)) return
    ncs = size(lbc_buf, 1) ; nlev = size(lbc_buf, 2) ; nscal = size(lbc_buf, 3)
    if (.not. reading) then
       call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'lbc', pool)
       call mpas_pool_get_array(pool, 'lbc_scalars', a, 2)
       do j = 1, nscal ; do k = 1, nlev ; do i = 1, ncs
          lbc_buf(i,k,j) = real(a(j,k,i), kind_phys)
       end do ; end do ; end do
       return
    end if
    if (.not. allocated(lbc_hold_scalars)) then
       call mpas_log_write('ufs_mpas_io_phys_restart: lbc_hold_scalars not allocated', &
                           messageType=MPAS_LOG_CRIT)
    end if
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'tend', pool)
    call mpas_pool_get_array(pool, 'scalars_tend', a)
    a(:,:,:) = 0._RKIND
    do j = 1, nscal ; do k = 1, nlev ; do i = 1, ncs
       a(j,k,i) = real(lbc_buf(i,k,j), RKIND)
    end do ; end do ; end do
    call dyn_mpas_exchange_halo('scalars_tend', .false.)
    lbc_hold_scalars(:,:,:) = a(:,:,:)
    a(:,:,:) = 0._RKIND
    deallocate(lbc_buf)
  end subroutine lbc_buf_exchange

  subroutine setup_atm_block(control, im)
    use GFS_typedefs, only : GFS_control_type
    type(GFS_control_type), intent(in) :: control
    integer,                intent(in) :: im
    integer :: nb, n, ix

    if (atm_block_ready) return
    Atm_block%isc   = 1
    Atm_block%iec   = im
    Atm_block%jsc   = 1
    Atm_block%jec   = 1
    Atm_block%npz   = control%levs
    Atm_block%nblks = control%nchunks
    allocate(Atm_block%blksz(control%nchunks), Atm_block%index(control%nchunks))
    do nb = 1, control%nchunks
       n = control%chunk_end(nb) - control%chunk_begin(nb) + 1
       Atm_block%blksz(nb) = n
       allocate(Atm_block%index(nb)%ii(n), Atm_block%index(nb)%jj(n))
       do ix = 1, n
          Atm_block%index(nb)%ii(ix) = control%chunk_begin(nb) + ix - 1
          Atm_block%index(nb)%jj(ix) = 1
       end do
    end do
    atm_block_ready = .true.
  end subroutine setup_atm_block

  !> #########################################################################################
  !> Distinct numbers of levels in the field list.
  !> #########################################################################################
  subroutine distinct_levels(fields, levs)
    type(phys_rst_field), intent(in)  :: fields(:)
    integer, allocatable, intent(out) :: levs(:)
    integer :: tmp(size(fields)), nl, n
    nl = 0
    do n = 1, size(fields)
       if (nl > 0) then
          if (any(tmp(1:nl) == fields(n)%nlev)) cycle
       end if
       nl = nl + 1
       tmp(nl) = fields(n)%nlev
    end do
    allocate(levs(nl))
    levs = tmp(1:nl)
  end subroutine distinct_levels

  !> #########################################################################################
  !> Look up every field in the file; stop if one is missing or has other levels.
  !> #########################################################################################
  subroutine find_vars(pfile, fields, vdesc)
    use pio, only : pio_inq_varid, pio_inq_varndims, pio_inq_vardimid, pio_inq_dimlen
    type(file_desc_t),    intent(inout) :: pfile
    type(phys_rst_field), intent(in)    :: fields(:)
    type(var_desc_t),     intent(inout) :: vdesc(:)
    character(len=*), parameter :: subname = 'ufs_mpas_io_phys_restart::find_vars'
    integer :: n, ierr, ndims, dimids(2), nz

    do n = 1, size(fields)
       ierr = pio_inq_varid(pfile, trim(fields(n)%name), vdesc(n))
       if (ierr /= PIO_NOERR) then
          call mpas_log_write(subname//' '//trim(fields(n)%name)//' is not in the physics restart file'// &
                              ' (written with another physics configuration?)', messageType=MPAS_LOG_CRIT)
       end if
       ierr = pio_inq_varndims(pfile, vdesc(n), ndims)
       nz = 1
       if (ndims == 2) then
          ierr = pio_inq_vardimid(pfile, vdesc(n), dimids)
          ierr = pio_inq_dimlen(pfile, dimids(1), nz)
       end if
       if (nz /= fields(n)%nlev) then
          call mpas_log_write(subname//' '//trim(fields(n)%name)//': number of levels in the file'// &
                              ' differs from the model', messageType=MPAS_LOG_CRIT)
       end if
    end do
  end subroutine find_vars

  !> #########################################################################################
  !> Write (reading = .false.) or read (reading = .true.) the field data, one PIO
  !> decomposition per number of levels. Element (k, i) of a field is at file position
  !> (k, indexToCellID(i)) of its (nz, nCells) variable.
  !> #########################################################################################
  subroutine transfer_fields(reading, fields, levs, pfile, vdesc, ncs, ncg, debug)
    use pio,                only : pio_initdecomp, pio_freedecomp, pio_write_darray, pio_read_darray, &
                                   pio_syncfile
    use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_get_array
    use mpas_derived_types, only : mpas_pool_type
    use module_mpas_config, only : pio_subsystem_output, pio_subsystem_ic
    logical,              intent(in)    :: reading
    type(phys_rst_field), intent(inout) :: fields(:)
    integer,              intent(in)    :: levs(:)
    type(file_desc_t),    intent(inout) :: pfile
    type(var_desc_t),     intent(inout) :: vdesc(:)
    integer,              intent(in)    :: ncs, ncg
    logical,              intent(in)    :: debug
    ! Locals
    character(len=*), parameter :: subname = 'ufs_mpas_io_phys_restart::transfer_fields'
    type(mpas_pool_type), pointer :: mesh
    integer, pointer :: indexToCellID(:)
    type(iosystem_desc_t), pointer :: iosys
    type(io_desc_t) :: iodesc
    integer(PIO_OFFSET_KIND), allocatable :: compdof(:)
    real(kind_phys), allocatable :: buf(:)
    integer :: il, L, n, i, k, ierr

    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh', mesh)
    call mpas_pool_get_array(mesh, 'indexToCellID', indexToCellID)
    if (reading) then
       iosys => pio_subsystem_ic
    else
       iosys => pio_subsystem_output
    end if

    do il = 1, size(levs)
       L = levs(il)
       allocate(compdof(L*ncs), buf(L*ncs))
       do i = 1, ncs
          do k = 1, L
             compdof((i-1)*L + k) = int(indexToCellID(i) - 1, PIO_OFFSET_KIND) * L + k
          end do
       end do
       if (L == 1) then
          call pio_initdecomp(iosys, PIO_DOUBLE, [ncg], compdof, iodesc)
       else
          call pio_initdecomp(iosys, PIO_DOUBLE, [L, ncg], compdof, iodesc)
       end if

       do n = 1, size(fields)
          if (fields(n)%nlev /= L) cycle
          if (debug) call mpas_log_write(subname//' '//trim(fields(n)%name))
          if (reading) then
             call pio_read_darray(pfile, vdesc(n), iodesc, buf, ierr)
             if (ierr /= PIO_NOERR) call mpas_log_write(subname//' failed to read '//trim(fields(n)%name), &
                                                        messageType=MPAS_LOG_CRIT)
             if (associated(fields(n)%f2)) then
                fields(n)%f2(1:ncs) = buf(1:ncs)
             else
                do i = 1, ncs
                   fields(n)%f3(i,1:L) = buf((i-1)*L+1:i*L)
                end do
             end if
          else
             if (associated(fields(n)%f2)) then
                buf(1:ncs) = fields(n)%f2(1:ncs)
             else
                do i = 1, ncs
                   buf((i-1)*L+1:i*L) = fields(n)%f3(i,1:L)
                end do
             end if
             call pio_write_darray(pfile, vdesc(n), iodesc, buf, ierr)
             if (ierr /= PIO_NOERR) call mpas_log_write(subname//' failed to write '//trim(fields(n)%name), &
                                                        messageType=MPAS_LOG_CRIT)
          end if
       end do

       ! PIO buffers darray writes per decomposition and writes them out at sync/close;
       ! flush them before the decomposition is freed.
       if (.not. reading) call pio_syncfile(pfile)
       call pio_freedecomp(iosys, iodesc)
       deallocate(compdof, buf)
    end do

  end subroutine transfer_fields

end module ufs_mpas_io_phys_restart
