!> ###########################################################################################
!> \file ufs_mpas_io_diag.F90
!>
!> This (PUBLIC) module contains the UFS-MPAS I/O interface to the MPAS diagnostic state,
!> diag_phys.
!>
!> - diag_phys_var_info_list: Analogous to the diag_phys stream in the MPAS Registry.xml file
!> - ufs_mpas_phys_diag:      Procedure to populate MPAS data pool with CCPP physics data
!>
!> ###########################################################################################
module ufs_mpas_io_diag
  use mpas_kind_types, only : StrKIND, RKIND
  use ufs_mpas_io_mod, only : var_info_type, domain_ptr
  implicit none

  !> #########################################################################################
  !> This list contains physics diagnostics.
  !> It consists of variables that are members of the MPAS "diag_phys" structure.
  !> For the UWM, we include these diagnostics in the MPAS "output" stream.
  !> #########################################################################################
  type(var_info_type), parameter :: diag_phys_var_info_list(*) = [ &
       var_info_type('Time'                            , 'real'      , 0), &
       var_info_type('initial_time'                    , 'character' , 0), &
       var_info_type('xtime'                           , 'character' , 0), &
       var_info_type('u10'                             , 'real'      , 1), &
       var_info_type('v10'                             , 'real'      , 1), &
       var_info_type('th2m'                            , 'real'      , 1), &
       var_info_type('swdnb'                           , 'real'      , 1), & !RAD
       var_info_type('swddir'                          , 'real'      , 1), & !RAD
       var_info_type('swddni'                          , 'real'      , 1), & !RAD
       var_info_type('swddif'                          , 'real'      , 1), & !RAD
       var_info_type('swdnbc'                          , 'real'      , 1), & !RAD
       var_info_type('swdnt'                           , 'real'      , 1), & !RAD
       var_info_type('swdntc'                          , 'real'      , 1), & !RAD
       var_info_type('swupb'                           , 'real'      , 1), & !RAD
       var_info_type('swupbc'                          , 'real'      , 1), & !RAD
       var_info_type('swupt'                           , 'real'      , 1), & !RAD
       var_info_type('swuptc'                          , 'real'      , 1), & !RAD
       var_info_type('lwdnb'                           , 'real'      , 1), & !RAD
       var_info_type('lwdnbc'                          , 'real'      , 1), & !RAD
       var_info_type('lwdnt'                           , 'real'      , 1), & !RAD
       var_info_type('lwdntc'                          , 'real'      , 1), & !RAD
       var_info_type('lwupb'                           , 'real'      , 1), & !RAD
       var_info_type('lwupbc'                          , 'real'      , 1), & !RAD
       var_info_type('lwupt'                           , 'real'      , 1), & !RAD
       var_info_type('olrtoa'                          , 'real'      , 1), & !RAD
       var_info_type('lwuptc'                          , 'real'      , 1), & !RAD
       !
       var_info_type('refl10cm'                        , 'real'      , 2), & !MP
       var_info_type('refl10cm_max'                    , 'real'      , 1), & !MP
       var_info_type('refl10cm_1km'                    , 'real'      , 1), & !MP
       var_info_type('refl10cm_1km_max'                , 'real'      , 1), & !MP
       var_info_type('prec_acc_c'                      , 'real'      , 1), & !MP
       var_info_type('prec_acc_nc'                     , 'real'      , 1), & !MP
       var_info_type('snow_acc_nc'                     , 'real'      , 1), & !MP
       ! MPAS convective diagnostics
       var_info_type('updraft_helicity_max'            , 'real'      , 1), & !CONV
       var_info_type('w_velocity_max'                  , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_max_01'         , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_max_16'         , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_max0_15'        , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_max05_15'       , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_max_02'         , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_max_03'         , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_min_01'         , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_min_16'         , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_min0_15'        , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_min05_15'       , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_min_02'         , 'real'      , 1), & !CONV
       var_info_type('updraft_helicity_min_03'         , 'real'      , 1), & !CONV
       var_info_type('w_velocity_min'                  , 'real'      , 1), & !CONV
       var_info_type('w_velocity_mean'                 , 'real'      , 1), & !CONV
       var_info_type('wind02_max'                      , 'real'      , 1), & !CONV
       var_info_type('wind02_integral_max'             , 'real'      , 1), & !CONV
       var_info_type('wind_speed_10m_max'              , 'real'      , 1), & !CONV
       var_info_type('wind_speed_10m_mean'             , 'real'      , 1), & !CONV
       var_info_type('u10m_mean'                       , 'real'      , 1), & !CONV
       var_info_type('v10m_mean'                       , 'real'      , 1), & !CONV
       var_info_type('max_hail_diameter_sfc_acc'       , 'real'      , 1), & !MP
       var_info_type('max_hail_diameter_column_acc'    , 'real'      , 1), & !MP
       var_info_type('rainncv'                         , 'real'      , 1), & !MP
       var_info_type('raincv'                          , 'real'      , 1), & !MP
       var_info_type('snowncv'                         , 'real'      , 1), & !MP
       var_info_type('graupelncv'                      , 'real'      , 1), & !MP
       var_info_type('rainnc'                          , 'real'      , 1), & !MP
       var_info_type('rainc'                           , 'real'      , 1), & !MP
       var_info_type('frainnc'                         , 'real'      , 1), & !MP
       var_info_type('sr'                              , 'real'      , 1), & !MP
       var_info_type('snownc'                          , 'real'      , 1), & !MP
       var_info_type('graupelnc'                       , 'real'      , 1), & !MP
       var_info_type('re_cloud'                        , 'real'      , 2), & !MP
       var_info_type('re_ice'                          , 'real'      , 2), & !MP
       var_info_type('re_snow'                         , 'real'      , 2), & !MP
       !
       var_info_type('sfc_emibck'                      , 'real'      , 1), & !LSM
       var_info_type('mavail'                          , 'real'      , 1), & !LSM
       var_info_type('sfc_albedo'                      , 'real'      , 1), & !LSM/RAD
       var_info_type('sfc_emiss'                       , 'real'      , 1), & !LSM/RAD
       var_info_type('thc'                             , 'real'      , 1), & !LSM
       var_info_type('xicem'                           , 'real'      , 1), & !LSM
       var_info_type('z0'                              , 'real'      , 1), & !LSM
       var_info_type('znt'                             , 'real'      , 1), & !LSM
       !
       var_info_type('ust'                             , 'real'      , 1), & !SFC
       var_info_type('ustm'                            , 'real'      , 1), & !SFC
       var_info_type('qsfc'                            , 'real'      , 1), & !SFC
       var_info_type('hfx'                             , 'real'      , 1), & !SFC
       var_info_type('qfx'                             , 'real'      , 1), & !SFC
       var_info_type('fm'                              , 'real'      , 1), & !SFC
       var_info_type('fh'     	      	      	       , 'real'      , 1), & !SFC
       var_info_type('chs'                             , 'real'      , 1), & !SFC
       var_info_type('cqs'                             , 'real'      , 1), & !SFC
       var_info_type('chs2'                            , 'real'      , 1), & !SFC
       var_info_type('cqs2'                            , 'real'      , 1), & !SFC
       var_info_type('zol'                             , 'real'      , 1), & !SFC
       var_info_type('mol'                             , 'real'      , 1), & !SFC
       var_info_type('rmol'                            , 'real'      , 1), & !SFC
       var_info_type('lh'                              , 'real'      , 1), & !SFC
       var_info_type('t2m'                             , 'real'      , 1), & !SFC
       var_info_type('q2'                              , 'real'      , 1), & !SFC
       var_info_type('skintemp'                        , 'real'      , 1), & !SFC
       var_info_type('sst'                             , 'real'      , 1), & !SFC
       var_info_type('precipw'                         , 'real'      , 1), & !DIAG
       !
       var_info_type('hpbl'                            , 'real'      , 1), & !PBL
       var_info_type('kpbl'                            , 'integer'   , 1), & !PBL
       var_info_type('kzm'                             , 'real'      , 2), & !PBL
       var_info_type('kzh'                             , 'real'      , 2), & !PBL
       var_info_type('kzq'                             , 'real'      , 2), & !PBL
       var_info_type('cldfrac_bl'                      , 'real'      , 2), & !PBL (MYNN)
       var_info_type('qc_bl'                           , 'real'      , 2), & !PBL (MYNN)
       var_info_type('qi_bl'                           , 'real'      , 2), & !PBL (MYNN)
       var_info_type('el_pbl'                          , 'real'      , 2), & !PBL (MYNN)
       var_info_type('sh3d'                            , 'real'      , 2), & !PBL (MYNN)
       var_info_type('sm3d'                            , 'real'      , 2), & !PBL (MYNN)
       var_info_type('qke'                             , 'real'      , 2), & !PBL (MYNN)
       var_info_type('tsq'                             , 'real'      , 2), & !PBL (MYNN)
       var_info_type('qsq'                             , 'real'      , 2), & !PBL (MYNN)
       var_info_type('cov'                             , 'real'      , 2), & !PBL (MYNN)
       !
       var_info_type('dusfcg'                          , 'real'      , 1), & !GWD
       var_info_type('dvsfcg'                          , 'real'      , 1), & !GWD
       var_info_type('dusfc_ls'                        , 'real'      , 1), & !GWD
       var_info_type('dvsfc_ls'                        , 'real'      , 1), & !GWD
       var_info_type('dusfc_bl'                        , 'real'      , 1), & !GWD
       var_info_type('dvsfc_bl'                        , 'real'      , 1), & !GWD
       var_info_type('dusfc_ss'                        , 'real'      , 1), & !GWD
       var_info_type('dvsfc_ss'                        , 'real'      , 1), & !GWD
       var_info_type('dusfc_fd'                        , 'real'      , 1), & !GWD
       var_info_type('dvsfc_fd'                        , 'real'      , 1), & !GWD
       var_info_type('dtaux3d'                         , 'real'      , 2), & !GWD
       var_info_type('dtauy3d'                         , 'real'      , 2), & !GWD
       var_info_type('dtaux3d_ls'                      , 'real'      , 2), & !GWD
       var_info_type('dtauy3d_ls'                      , 'real'      , 2), & !GWD
       var_info_type('dtauy3d_bl'                      , 'real'      , 2), & !GWD
       var_info_type('dtaux3d_bl'                      , 'real'      , 2), & !GWD
       var_info_type('dtaux3d_ss'                      , 'real'      , 2), & !GWD
       var_info_type('dtauy3d_ss'                      , 'real'      , 2), & !GWD
       var_info_type('dtaux3d_fd'                      , 'real'      , 2), & !GWD
       var_info_type('dtauy3d_fd'                      , 'real'      , 2)  & !GWD
       ]

  !> Floor for the reflectivity diagnostics (dBZ), as standalone MPAS uses for TEMPO.
  real(RKIND), parameter :: refl_min = -35._RKIND
  !> Height above ground (m) of the refl10cm_1km diagnostic.
  real(RKIND), parameter :: refl_height_agl = 1000._RKIND
  !> .true. once refl10cm_1km_max has been initialized.
  logical :: refl_1km_max_initialized = .false.

  public :: ufs_mpas_reset_diag_max

contains
  !> #########################################################################################
  !> Procedure to reset the diagnostics that hold a maximum since the last diag_phys output
  !> (refl10cm_1km_max). Call after the diag_phys stream is written.
  !>
  !> #########################################################################################
  subroutine ufs_mpas_reset_diag_max()
    use mpas_derived_types,   only : mpas_pool_type
    use mpas_pool_routines,   only : mpas_pool_get_subpool, mpas_pool_get_array
    type(mpas_pool_type), pointer :: diag_phys
    real(RKIND), pointer :: refl10cm_1km_max(:)

    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'diag_physics', diag_phys)
    call mpas_pool_get_array(diag_phys, 'refl10cm_1km_max', refl10cm_1km_max)
    refl10cm_1km_max(:) = refl_min
    refl_1km_max_initialized = .true.
  end subroutine ufs_mpas_reset_diag_max

  !> #########################################################################################
  !> Procedure to populate MPAS diag_phys pool with CCPP data.
  !>
  !> The fields from diag_phys are allocated by MPAS, populated with CCPP Physics data, and
  !> written to output. So essentially we copy physics arrays back into MPAS memory to use
  !> MPAS's native output functionality.
  !>
  !> CAN BE REMOVED/NOT-CALLED WHEN ESMF WRITE GRID COMPONENT IMPLEMENTED.
  !> #########################################################################################
  subroutine ufs_mpas_phys_diag(statein, control, radiation, diagnostics, tbd, surface, coupling)
    use GFS_typedefs,         only : GFS_statein_type
    use GFS_typedefs,         only : GFS_control_type
    use GFS_typedefs,         only : GFS_radtend_type
    use GFS_typedefs,         only : GFS_diag_type
    use GFS_typedefs,         only : GFS_tbd_type
    use GFS_typedefs,         only : GFS_sfcprop_type
    use GFS_typedefs,         only : GFS_coupling_type
    use module_mpas_config,   only : restart_run
    use mpas_derived_types,   only : mpas_pool_type
    use mpas_pool_routines,   only : mpas_pool_get_subpool, mpas_pool_get_dimension
    use mpas_pool_routines,   only : mpas_pool_get_array, mpas_pool_get_config

    ! Arguments
    type(GFS_statein_type), intent(in) :: statein
    type(GFS_control_type), intent(in) :: control
    type(GFS_radtend_type), intent(in) :: radiation
    type(GFS_diag_type),    intent(in) :: diagnostics
    type(GFS_tbd_type),     intent(in) :: tbd
    type(GFS_sfcprop_type), intent(in) :: surface
    type(GFS_coupling_type),intent(in) :: coupling
    ! Locals
    type(mpas_pool_type), pointer :: diag_phys, sfc_input, diag, mesh
    real(RKIND), pointer :: swddir(:), swddni(:), swddif(:), olrtoa(:)
    real(RKIND), pointer :: zgrid(:,:)
    real(RKIND), pointer :: refl10cm_max(:), refl10cm_1km(:), refl10cm_1km_max(:)
    real(RKIND), pointer :: prec_acc_c(:), prec_acc_nc(:), snow_acc_nc(:)
    real(RKIND), pointer :: t2m(:), q2(:), skintemp(:), sst(:), precipw(:)
    real(RKIND), pointer :: swdnb(:),swdnbc(:),swupb(:),swupbc(:)
    real(RKIND), pointer :: lwdnb(:),lwdnbc(:),lwupb(:),lwupbc(:)
    real(RKIND), pointer :: swdnt(:),swdntc(:),swupt(:),swuptc(:)
    real(RKIND), pointer :: lwdnt(:),lwdntc(:),lwupt(:),lwuptc(:)
    real(RKIND), pointer :: re_cloud(:,:),re_ice(:,:),re_snow(:,:)
    real(RKIND), pointer :: sr(:),hfx(:),qfx(:),ust(:),znt(:),qsfc(:), ustm(:)
    real(RKIND), pointer :: fm(:),fh(:),chs(:),cqs(:),chs2(:),cqs2(:),lh(:)
    real(RKIND), pointer :: mol(:), rmol(:),zol(:),hpbl(:),kzm(:,:),kzh(:,:),kzq(:,:)
    real(RKIND), pointer :: sh3d(:,:),sm3d(:,:),cldfrac_bl(:,:),qc_bl(:,:),qi_bl(:,:),el_pbl(:,:),qke(:,:),tsq(:,:),qsq(:,:),cov(:,:)
    real(RKIND), pointer :: refl10cm(:,:),mavail(:)
    real(RKIND), pointer :: rainc(:),rainnc(:),frainnc(:),snownc(:),graupelnc(:)
    real(RKIND), pointer :: raincv(:),rainncv(:),snowncv(:),graupelncv(:)
    real(RKIND), pointer :: dusfcg(:),dvsfcg(:),dusfc_ls(:),dvsfc_ls(:)
    real(RKIND), pointer :: dusfc_bl(:),dvsfc_bl(:),dusfc_ss(:),dvsfc_ss(:)
    real(RKIND), pointer :: dusfc_fd(:),dvsfc_fd(:)
    real(RKIND), pointer :: dtaux3d(:,:), dtauy3d(:,:)
    real(RKIND), pointer :: dtaux3d_ls(:,:), dtauy3d_ls(:,:), dtaux3d_ss(:,:), dtauy3d_ss(:,:)
    real(RKIND), pointer :: dtaux3d_fd(:,:), dtauy3d_fd(:,:), dtaux3d_bl(:,:), dtauy3d_bl(:,:)
    integer,     pointer :: nThreads, cellSolveThreadStart(:), cellSolveThreadEnd(:), kpbl(:)
    integer :: iCol, ithread, k, kp, nlev
    real(RKIND) :: zagl_k, zagl_kp1, w1
    real(RKIND), parameter :: m2mm = 1000._RKIND, um2m = 1.e-6_RKIND
    real(RKIND), parameter :: cp = 1004.5_RKIND, rd = 287.05_RKIND, rv = 461.5_RKIND, hvap = 2.5e6_RKIND
    real(RKIND), parameter :: coszen_min = 1.e-4_RKIND ! Min angle for adj. (dcyc2t3.F90)
    real(RKIND) :: rho_sfc
    character(len=*), parameter :: subname = 'ufs_mpas_io::ufs_mpas_phys_diag'

    ! Get openMP information
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions,  'nThreads',             nThreads)
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions,  'cellSolveThreadStart', cellSolveThreadStart)
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions,  'cellSolveThreadEnd',   cellSolveThreadEnd)

    ! Access MPAS data pools.
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'diag_physics',  diag_phys)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'sfc_input', sfc_input)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'diag',      diag)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh',      mesh)

    ! Grab fields from MPAS pools
    call mpas_pool_get_array(diag_phys,'t2m'       , t2m       )
    call mpas_pool_get_array(diag_phys,'q2'        , q2        )
    call mpas_pool_get_array(diag_phys,'precipw'   , precipw   )
    call mpas_pool_get_array(sfc_input,'skintemp'  , skintemp  )
    call mpas_pool_get_array(sfc_input,'sst'       , sst       )
    call mpas_pool_get_array(diag_phys,'swdnb'     , swdnb     )
    call mpas_pool_get_array(diag_phys,'swddir'    , swddir    )
    call mpas_pool_get_array(diag_phys,'swddni'    , swddni    )
    call mpas_pool_get_array(diag_phys,'swddif'    , swddif    )
    call mpas_pool_get_array(diag_phys,'olrtoa'    , olrtoa    )
    call mpas_pool_get_array(diag_phys,'swdnbc'    , swdnbc    )
    call mpas_pool_get_array(diag_phys,'swupb'     , swupb     )
    call mpas_pool_get_array(diag_phys,'swupbc'    , swupbc    )
    call mpas_pool_get_array(diag_phys,'lwdnb'     , lwdnb     )
    call mpas_pool_get_array(diag_phys,'lwdnbc'    , lwdnbc    )
    call mpas_pool_get_array(diag_phys,'lwupb'     , lwupb     )
    call mpas_pool_get_array(diag_phys,'lwupbc'    , lwupbc    )
    call mpas_pool_get_array(diag_phys,'swdnt'     , swdnt     )
    call mpas_pool_get_array(diag_phys,'swdntc'    , swdntc    )
    call mpas_pool_get_array(diag_phys,'swupt'     , swupt     )
    call mpas_pool_get_array(diag_phys,'swuptc'    , swuptc    )
    call mpas_pool_get_array(diag_phys,'lwdnt'     , lwdnt     )
    call mpas_pool_get_array(diag_phys,'lwdntc'    , lwdntc    )
    call mpas_pool_get_array(diag_phys,'lwupt'     , lwupt     )
    call mpas_pool_get_array(diag_phys,'lwuptc'    , lwuptc    )
    
    call mpas_pool_get_array(diag_phys,'refl10cm'  , refl10cm  )
    call mpas_pool_get_array(diag_phys,'refl10cm_max'    , refl10cm_max    )
    call mpas_pool_get_array(diag_phys,'refl10cm_1km'    , refl10cm_1km    )
    call mpas_pool_get_array(diag_phys,'refl10cm_1km_max', refl10cm_1km_max)
    call mpas_pool_get_array(diag,     'prec_acc_c'      , prec_acc_c      )
    call mpas_pool_get_array(diag,     'prec_acc_nc'     , prec_acc_nc     )
    call mpas_pool_get_array(diag,     'snow_acc_nc'     , snow_acc_nc     )
    call mpas_pool_get_array(mesh,     'zgrid'           , zgrid           )
    nlev = size(refl10cm, 1)

    ! refl10cm_1km_max starts at the floor (a restart has it from the restart file);
    ! afterwards it is reset after each diag_phys write.
    if (.not. refl_1km_max_initialized) then
       if (.not. restart_run) refl10cm_1km_max(:) = refl_min
       refl_1km_max_initialized = .true.
    end if
    call mpas_pool_get_array(diag_phys,'rainc'     , rainc     )
    call mpas_pool_get_array(diag_phys,'rainnc'    , rainnc    )
    call mpas_pool_get_array(diag_phys,'frainnc'   , frainnc   )
    call mpas_pool_get_array(diag_phys,'snownc'    , snownc    )
    call mpas_pool_get_array(diag_phys,'graupelnc' , graupelnc )
    call mpas_pool_get_array(diag_phys,'sr'        , sr        )
    call mpas_pool_get_array(diag_phys,'raincv'    , raincv    )
    call mpas_pool_get_array(diag_phys,'rainncv'   , rainncv   )
    call mpas_pool_get_array(diag_phys,'snowncv'   , snowncv   )
    call mpas_pool_get_array(diag_phys,'graupelncv', graupelncv)
    call mpas_pool_get_array(diag_phys,'re_cloud'  , re_cloud  )
    call mpas_pool_get_array(diag_phys,'re_ice'    , re_ice    )
    call mpas_pool_get_array(diag_phys,'re_snow'   , re_snow   )
    call mpas_pool_get_array(diag_phys,'hfx'       , hfx       )
    call mpas_pool_get_array(diag_phys,'qfx'       , qfx       )
    call mpas_pool_get_array(diag_phys,'ust'       , ust       )
    call mpas_pool_get_array(diag_phys,'ustm'      , ustm      )
    call mpas_pool_get_array(diag_phys,'znt'       , znt       )
    call mpas_pool_get_array(diag_phys,'qsfc'      , qsfc      )
    call mpas_pool_get_array(diag_phys,'mavail'    , mavail    )
    call mpas_pool_get_array(diag_phys,'fm'        , fm        )
    call mpas_pool_get_array(diag_phys,'fh'        , fh        )
    if (control % do_mynnedmf) then
       call mpas_pool_get_array(diag_phys,'sh3d'      , sh3d      )
       call mpas_pool_get_array(diag_phys,'sm3d'      , sm3d      )
       call mpas_pool_get_array(diag_phys,'cldfrac_bl', cldfrac_bl)
       call mpas_pool_get_array(diag_phys,'qc_bl'     , qc_bl     )
       call mpas_pool_get_array(diag_phys,'qi_bl'     , qi_bl     )
       call mpas_pool_get_array(diag_phys,'el_pbl'    , el_pbl    )
       call mpas_pool_get_array(diag_phys,'qke'       , qke       )
       call mpas_pool_get_array(diag_phys,'tsq'       , tsq       )
       call mpas_pool_get_array(diag_phys,'qsq'       , qsq       )
       call mpas_pool_get_array(diag_phys,'cov'       , cov       )
    endif
    call mpas_pool_get_array(diag_phys,'chs'       , chs       )
    call mpas_pool_get_array(diag_phys,'cqs'       , cqs       )
    call mpas_pool_get_array(diag_phys,'chs2'      , chs2      )
    call mpas_pool_get_array(diag_phys,'cqs2'      , cqs2      )
    call mpas_pool_get_array(diag_phys,'zol'       , zol       )
    call mpas_pool_get_array(diag_phys,'mol'       , mol       )
    call mpas_pool_get_array(diag_phys,'rmol'      , rmol      )
    call mpas_pool_get_array(diag_phys,'lh'        , lh        )
    call mpas_pool_get_array(diag_phys,'hpbl'      , hpbl      )
    call mpas_pool_get_array(diag_phys,'kpbl'      , kpbl      )
    call mpas_pool_get_array(diag_phys,'kzm'       , kzm       )
    call mpas_pool_get_array(diag_phys,'kzh'       , kzh       )
    call mpas_pool_get_array(diag_phys,'kzq'       , kzq       )
    ! UFS GWD diagnostics are conditionally allocated.
    if (control % ldiag_ugwp .or. control % do_ugwp_v1) then
       call mpas_pool_get_array(diag_phys,'dusfcg'    , dusfcg    )
       call mpas_pool_get_array(diag_phys,'dvsfcg'    , dvsfcg    )
       call mpas_pool_get_array(diag_phys,'dusfc_ls'  , dusfc_ls  )
       call mpas_pool_get_array(diag_phys,'dvsfc_ls'  , dvsfc_ls  )
       call mpas_pool_get_array(diag_phys,'dusfc_bl'  , dusfc_bl  )
       call mpas_pool_get_array(diag_phys,'dvsfc_bl'  , dvsfc_bl  )
       call mpas_pool_get_array(diag_phys,'dusfc_ss'  , dusfc_ss  )
       call mpas_pool_get_array(diag_phys,'dvsfc_ss'  , dvsfc_ss  )
       call mpas_pool_get_array(diag_phys,'dusfc_fd'  , dusfc_fd  )
       call mpas_pool_get_array(diag_phys,'dvsfc_fd'  , dvsfc_fd  )
       call mpas_pool_get_array(diag_phys,'dtaux3d'   , dtaux3d   )
       call mpas_pool_get_array(diag_phys,'dtauy3d'   , dtauy3d   )
       call mpas_pool_get_array(diag_phys,'dtaux3d_ls', dtaux3d_ls)
       call mpas_pool_get_array(diag_phys,'dtauy3d_ls', dtauy3d_ls)
       call mpas_pool_get_array(diag_phys,'dtaux3d_ss', dtaux3d_ss)
       call mpas_pool_get_array(diag_phys,'dtauy3d_ss', dtauy3d_ss)
       call mpas_pool_get_array(diag_phys,'dtaux3d_bl', dtaux3d_bl)
       call mpas_pool_get_array(diag_phys,'dtauy3d_bl', dtauy3d_bl)
       call mpas_pool_get_array(diag_phys,'dtaux3d_fd', dtaux3d_fd)
       call mpas_pool_get_array(diag_phys,'dtauy3d_fd', dtauy3d_fd)
    end if

    do ithread = 1,nThreads
       do iCol = cellSolveThreadStart(ithread),cellSolveThreadEnd(ithread)
          ! --- Radiation fluxes at surface
          swdnb(iCol)  = radiation%sfcfsw(iCol)%dnfxc
          swdnbc(iCol) = radiation%sfcfsw(iCol)%dnfx0
          swupb(iCol)  = radiation%sfcfsw(iCol)%upfxc
          swupbc(iCol) = radiation%sfcfsw(iCol)%upfx0
          lwdnb(iCol)  = radiation%sfcflw(iCol)%dnfxc
          lwdnbc(iCol) = radiation%sfcflw(iCol)%dnfx0
          lwupb(iCol)  = radiation%sfcflw(iCol)%upfxc
          lwupbc(iCol) = radiation%sfcflw(iCol)%upfx0

          ! --- Surface downward direct (beam) and diffuse shortwave
          !     (sum vis and nir componenets from radiation)
          swddir(iCol) = coupling%visbmdi(iCol) + coupling%nirbmdi(iCol)
          swddif(iCol) = coupling%visdfdi(iCol) + coupling%nirdfdi(iCol)
          if (radiation%coszen(iCol) > coszen_min) then
             swddni(iCol) = swddir(iCol) / radiation%coszen(iCol)
          else
             swddni(iCol) = 0._RKIND
          end if
          ! --- TOA fluxes (RRTMG: no clear-sky SW-down at TOA separate from all-sky; no LW-down at TOA)
          swdnt(iCol)  = diagnostics%topfsw(iCol)%dnfxc
          swdntc(iCol) = diagnostics%topfsw(iCol)%dnfxc
          swupt(iCol)  = diagnostics%topfsw(iCol)%upfxc
          swuptc(iCol) = diagnostics%topfsw(iCol)%upfx0
          lwdnt(iCol)  = 0._RKIND
          lwdntc(iCol) = 0._RKIND
          lwupt(iCol)  = diagnostics%topflw(iCol)%upfxc
          olrtoa(iCol) = lwupt(iCol)
          lwuptc(iCol) = diagnostics%topflw(iCol)%upfx0

          ! --- Other
          refl10cm(:,iCol) = diagnostics%refl_10cm(iCol,:)
          sr(iCol)         = diagnostics%sr(iCol)

          ! --- Reflectivity diagnostics, as standalone MPAS computes them for TEMPO
          !     (mpas_atmphys_driver_microphysics: compute_radar_reflectivity):
          !     refl10cm_max     column maximum (composite reflectivity)
          !     refl10cm_1km     interpolated linearly to 1 km above ground, using the
          !                      layer mid-point heights above ground
          !     refl10cm_1km_max maximum of refl10cm_1km since the last diag_phys output,
          !                      over the steps' microphysics results
          !     (CCPP computes refl_10cm only with lradar = .true.)
          refl10cm_max(iCol) = max(refl_min, maxval(refl10cm(1:nlev,iCol)))
          kp = 1
          do k = 1, nlev
             if (layer_agl(k) < refl_height_agl) kp = k
          end do
          kp       = min(kp, nlev - 1)
          zagl_k   = layer_agl(kp)
          zagl_kp1 = layer_agl(kp + 1)
          w1 = (zagl_kp1 - refl_height_agl) / (zagl_kp1 - zagl_k)
          w1 = min(1._RKIND, max(0._RKIND, w1))
          refl10cm_1km(iCol)     = w1             * max(refl_min, refl10cm(kp,  iCol)) + &
                                   (1._RKIND - w1) * max(refl_min, refl10cm(kp+1,iCol))
          ! Not at the initial-time call (before the first microphysics step), whose
          ! refl_10cm is not a microphysics result yet.
          if (.not. control % first_time_step) then
             refl10cm_1km_max(iCol) = max(refl10cm_1km_max(iCol), refl10cm_1km(iCol))
          end if

          ! --- Precipitation: UFS m (lwe) -> MPAS mm
          !     (totsnw/totgrp are declared kg m-2 in GFS_typedefs.meta, but GFS_MP_generic_post
          !      accumulates Diag%snow/graupel, which are m -> same factor)
          raincv(iCol)     = m2mm * diagnostics%rainc(iCol)
          rainncv(iCol)    = m2mm * max(0._RKIND, diagnostics%rain(iCol) - diagnostics%rainc(iCol))
          snowncv(iCol)    = m2mm * diagnostics%snow(iCol)
          graupelncv(iCol) = m2mm * diagnostics%graupel(iCol)
          rainc(iCol)      = m2mm * diagnostics%cnvprcp(iCol)
          rainnc(iCol)     = m2mm * max(0._RKIND, diagnostics%totprcp(iCol) - diagnostics%cnvprcp(iCol))
          frainnc(iCol)    = m2mm * diagnostics%frzr(iCol)
          snownc(iCol)     = m2mm * diagnostics%totsnw(iCol)
          graupelnc(iCol)  = m2mm * diagnostics%totgrp(iCol)

          ! --- Precipitation since the last bucket reset (every fhzero hours), as MPAS
          !     accumulates prec_acc_* over the diag output interval: set fhzero to the
          !     diag_phys output interval for the two to match. Bucket 1 is the current one.
          prec_acc_c(iCol)  = m2mm * diagnostics%cnvprcpb(iCol,1)
          prec_acc_nc(iCol) = m2mm * max(0._RKIND, diagnostics%totprcpb(iCol,1) - diagnostics%cnvprcpb(iCol,1))
          snow_acc_nc(iCol) = m2mm * diagnostics%totsnwb(iCol)

          ! --- Effective radii: UFS micron -> MPAS m
          re_cloud(:,iCol) = um2m * tbd%phy_f3d(iCol,:,control%nleffr)
          re_ice(:,iCol)   = um2m * tbd%phy_f3d(iCol,:,control%nieffr)
          re_snow(:,iCol)  = um2m * tbd%phy_f3d(iCol,:,control%nseffr)

          ! Gravity-wave physics diagnostics (conditionally allocated)
          if (control % ldiag_ugwp .or. control % do_ugwp_v1) then
             dusfcg(iCol)       = diagnostics%dusfcg(iCol)
             dvsfcg(iCol)       = diagnostics%dvsfcg(iCol)
             dusfc_ls(iCol)     = diagnostics%du_ogwcol(iCol)
             dvsfc_ls(iCol)     = diagnostics%dv_ogwcol(iCol)
             dusfc_bl(iCol)     = diagnostics%du_oblcol(iCol)
             dvsfc_bl(iCol)     = diagnostics%dv_oblcol(iCol)
             dusfc_ss(iCol)     = diagnostics%du_osscol(iCol)
             dvsfc_ss(iCol)     = diagnostics%dv_osscol(iCol)
             dusfc_fd(iCol)     = diagnostics%du_ofdcol(iCol)
             dvsfc_fd(iCol)     = diagnostics%dv_ofdcol(iCol)
             dtaux3d(:,iCol)    = diagnostics%dudt_gw(iCol,:)
             dtauy3d(:,iCol)    = diagnostics%dvdt_gw(iCol,:)
             dtaux3d_ls(:,iCol) = diagnostics%dudt_ogw(iCol,:)
             dtauy3d_ls(:,iCol) = diagnostics%dvdt_ogw(iCol,:)
             dtaux3d_ss(:,iCol) = diagnostics%dudt_oss(iCol,:)
             dtauy3d_ss(:,iCol) = diagnostics%dvdt_oss(iCol,:)
             dtaux3d_bl(:,iCol) = diagnostics%dudt_obl(iCol,:)
             dtauy3d_bl(:,iCol) = diagnostics%dvdt_obl(iCol,:)
             dtaux3d_fd(:,iCol) = diagnostics%dudt_ofd(iCol,:)
             dtauy3d_fd(:,iCol) = diagnostics%dvdt_ofd(iCol,:)
          end if
          ! --- Surface layer: convert kinematic / rho-weighted UFS fields to MPAS units
          rho_sfc = statein%prsl(iCol,1) / (rd * statein%tgrs(iCol,1) * &
                    (1._RKIND + (rv/rd - 1._RKIND) * statein%qgrs(iCol,1,control%ntqv)))
          hfx(iCol)      = rho_sfc * cp * surface%hflx(iCol)       ! K m s-1        -> W m-2
          qfx(iCol)      = rho_sfc * surface%evap(iCol)            ! kg kg-1 m s-1  -> kg m-2 s-1
          znt(iCol)      = 0.01_RKIND * surface%zorl(iCol)         ! cm             -> m
          chs(iCol)      = surface%flhc(iCol) / (rho_sfc * cp)     ! W m-2 K-1      -> m s-1
          cqs(iCol)      = surface%flqc(iCol) / rho_sfc            ! kg m-2 s-1     -> m s-1
          rmol(iCol)     = surface%rmol(iCol)
          ust(iCol)      = surface%uustar(iCol)
          qsfc(iCol)     = surface%qss(iCol)
          t2m(iCol)      = surface%t2m(iCol)
          q2(iCol)       = surface%q2m(iCol)
          skintemp(iCol) = surface%tsfc(iCol)
          sst(iCol)      = surface%tsfco(iCol)
          precipw(iCol)  = diagnostics%pwat(iCol)
          ! LSM (RUC)
          if (control % lsm == control % lsm_ruc) then
             if (nint(surface%slmsk(iCol)) == 1) mavail(iCol) = surface%wetness(iCol)
          end if
          ! MONIN-OBUKHOV
          fm(iCol)     = surface%ffmm(iCol)
          fh(iCol)     = surface%ffhh(iCol)
          ! MYNN (surface-layer model)
          if (control % do_mynnsfclay) then
             ustm(iCol)   = surface%ustm(iCol)
             chs2(iCol)   = surface%chs2(iCol)
             cqs2(iCol)   = surface%cqs2(iCol)
             zol(iCol)    = surface%zol(iCol)
             mol(iCol)    = surface%mol(iCol)
             lh(iCol)     = 2.5e6_RKIND * qfx(iCol)
          endif
          ! MYNN (PBL)
          if (control % do_mynnedmf) then
             sh3d(:,iCol)       = tbd%sh3d(iCol,:)
             sm3d(:,iCol)       = tbd%sm3d(iCol,:)
             cldfrac_bl(:,iCol) = tbd%cldfra_bl(iCol,:)
             qc_bl(:,iCol)      = tbd%qc_bl(iCol,:)
             qi_bl(:,iCol)      = tbd%qi_bl(iCol,:)
             el_pbl(:,iCol)     = tbd%el_pbl(iCol,:)
             qke(:,iCol)        = tbd%qke(iCol,:)
             tsq(:,iCol)        = tbd%tsq(iCol,:)
             qsq(:,iCol)        = tbd%qsq(iCol,:)
             cov(:,iCol)        = tbd%cov(iCol,:)
          endif
          hpbl(iCol) = tbd%hpbl(iCol)
          kpbl(iCol) = tbd%kpbl(iCol)
          !kzm(:,iCol)  =
          !kzh(:,iCol)  =
          !kzq(:,iCol)  =
       end do
    end do

  contains

    !> Height (m) above ground of the mid-point of layer k in column iCol (host variable).
    real(RKIND) function layer_agl(k)
      integer, intent(in) :: k
      layer_agl = 0.5_RKIND * (zgrid(k,iCol) + zgrid(k+1,iCol)) - zgrid(1,iCol)
    end function layer_agl

  end subroutine ufs_mpas_phys_diag

end module ufs_mpas_io_diag
