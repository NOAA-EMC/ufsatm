!> ###########################################################################################
!> \file ufs_mpas_io_mpasout.F90
!>
!> This (PUBLIC) module contains the UFS-MPAS I/O interface to the MPAS DA State (da_state)
!> needed for "warm-start", or "cycled",  forecasts.
!>
!> - mpasout_var_info_list:     Analogous to the da_state stream in the MPAS Registry.xml file
!> - ufs_mpas_init_mpasout:     Initialialize field needed by da-state
!> - ufs_mpas_fill_mpasout:     Write the mpasout.nc for cycled simulations
!>
!> ###########################################################################################
module ufs_mpas_io_mpasout
  use mpas_kind_types, only : StrKIND, RKIND
  use ufs_mpas_io_mod, only : var_info_type, domain_ptr, clock
  implicit none

  !> #########################################################################################
  !> This list corresponds to the "da_state" stream in the MPAS registry.
  !> Standalone MPAS writes this stream as mpasout.$Y-$M-$D_$h.$m.$s.nc.
  !> The stream_list.atmosphere.da_state file selects which of these are written.
  !> #########################################################################################
  type(var_info_type), parameter :: mpasout_var_info_list(*) = [ &
       var_info_type('scalars'                         , 'real'      , 3), &
       var_info_type('initial_time'                    , 'character' , 0), &
       var_info_type('xtime'                           , 'character' , 0), &
       var_info_type('Time'                            , 'real'      , 0), &
       var_info_type('u'                               , 'real'      , 2), &
       var_info_type('w'                               , 'real'      , 2), &
       var_info_type('rho_zz'                          , 'real'      , 2), &
       var_info_type('theta_m'                         , 'real'      , 2), &
       var_info_type('rho'                             , 'real'      , 2), &
       var_info_type('pressure_p'                      , 'real'      , 2), &
       var_info_type('pressure_base'                   , 'real'      , 2), &
       var_info_type('theta'                           , 'real'      , 2), &
       var_info_type('relhum'                          , 'real'      , 2), &
       var_info_type('rho_base'                        , 'real'      , 2), &
       var_info_type('theta_base'                      , 'real'      , 2), &
       var_info_type('uReconstructZonal'               , 'real'      , 2), &
       var_info_type('uReconstructMeridional'          , 'real'      , 2), &
       var_info_type('circulation'                     , 'real'      , 2), &
       var_info_type('exner'                           , 'real'      , 2), &
       var_info_type('exner_base'                      , 'real'      , 2), &
       var_info_type('rtheta_base'                     , 'real'      , 2), &
       var_info_type('ru'                              , 'real'      , 2), &
       var_info_type('ru_p'                            , 'real'      , 2), &
       var_info_type('rw'                              , 'real'      , 2), &
       var_info_type('rw_p'                            , 'real'      , 2), &
       var_info_type('rtheta_p'                        , 'real'      , 2), &
       var_info_type('rho_p'                           , 'real'      , 2), &
       var_info_type('surface_pressure'                , 'real'      , 1), &
       var_info_type('rainprod'                        , 'real'      , 2), &
       var_info_type('evapprod'                        , 'real'      , 2), &
       var_info_type('isltyp'                          , 'integer'   , 1), &
       var_info_type('soilf'                           , 'real'      , 2), &
       var_info_type('ivgtyp'                          , 'integer'   , 1), &
       var_info_type('landusef'                        , 'real'      , 2), &
       var_info_type('mminlu'                          , 'character' , 0), &
       var_info_type('landmask'                        , 'integer'   , 1), &
       var_info_type('shdmin'                          , 'real'      , 1), &
       var_info_type('shdmax'                          , 'real'      , 1), &
       var_info_type('snoalb'                          , 'real'      , 1), &
       var_info_type('albedo12m'                       , 'real'      , 2), &
       var_info_type('greenfrac'                       , 'real'      , 2), &
       var_info_type('lai12m'                          , 'real'      , 2), &
       var_info_type('cldfrac'                         , 'real'      , 2), &
       var_info_type('re_cloud'                        , 'real'      , 2), &
       var_info_type('re_ice'                          , 'real'      , 2), &
       var_info_type('re_snow'                         , 'real'      , 2), &
       var_info_type('nwfa2d'                          , 'real'      , 1), &
       var_info_type('nifa2d'                          , 'real'      , 1), &
       var_info_type('nt_c'                            , 'real'      , 1), &
       var_info_type('mu_c'                            , 'real'      , 1), &
       var_info_type('tend_sfc_pressure'               , 'real'      , 1), &
       var_info_type('rt_diabatic_tend'                , 'real'      , 2), &
       var_info_type('nsteps_accum'                    , 'real'      , 1), &
       var_info_type('ndays_accum'                     , 'real'      , 1), &
       var_info_type('tlag'                            , 'real'      , 2), &
       var_info_type('tday_accum'                      , 'real'      , 1), &
       var_info_type('tyear_mean'                      , 'real'      , 1), &
       var_info_type('tyear_accum'                     , 'real'      , 1), &
       var_info_type('refl10cm'                        , 'real'      , 2), &
       var_info_type('refl10cm_max'                    , 'real'      , 1), &
       var_info_type('rainc'                           , 'real'      , 1), &
       var_info_type('rainnc'                          , 'real'      , 1), &
       var_info_type('i_rainnc'                        , 'integer'   , 1), &
       var_info_type('rainncv'                         , 'real'      , 1), &
       var_info_type('snowncv'                         , 'real'      , 1), &
       var_info_type('snownc'                          , 'real'      , 1), &
       var_info_type('graupelncv'                      , 'real'      , 1), &
       var_info_type('graupelnc'                       , 'real'      , 1), &
       var_info_type('sr'                              , 'real'      , 1), &
       var_info_type('i_rainc'                         , 'integer'   , 1), &
       var_info_type('cuprec'                          , 'real'      , 1), &
       var_info_type('raincv'                          , 'real'      , 1), &
       var_info_type('nca'                             , 'real'      , 1), &
       var_info_type('cubot'                           , 'real'      , 1), &
       var_info_type('cutop'                           , 'real'      , 1), &
       var_info_type('w0avg'                           , 'real'      , 2), &
       var_info_type('qcg'                             , 'real'      , 1), &
       var_info_type('sh3d'                            , 'real'      , 2), &
       var_info_type('sm3d'                            , 'real'      , 2), &
       var_info_type('qke'                             , 'real'      , 2), &
       var_info_type('qke_adv'                         , 'real'      , 2), &
       var_info_type('cov'                             , 'real'      , 2), &
       var_info_type('qsq'                             , 'real'      , 2), &
       var_info_type('tsq'                             , 'real'      , 2), &
       var_info_type('tke_pbl'                         , 'real'      , 2), &
       var_info_type('wstar'                           , 'real'      , 1), &
       var_info_type('delta'                           , 'real'      , 1), &
       var_info_type('el_pbl'                          , 'real'      , 2), &
       var_info_type('edmf_a'                          , 'real'      , 2), &
       var_info_type('edmf_w'                          , 'real'      , 2), &
       var_info_type('edmf_qt'                         , 'real'      , 2), &
       var_info_type('edmf_qc'                         , 'real'      , 2), &
       var_info_type('edmf_thl'                        , 'real'      , 2), &
       var_info_type('edmf_ent'                        , 'real'      , 2), &
       var_info_type('sub_thl'                         , 'real'      , 2), &
       var_info_type('sub_qv'                          , 'real'      , 2), &
       var_info_type('det_thl'                         , 'real'      , 2), &
       var_info_type('det_qv'                          , 'real'      , 2), &
       var_info_type('cldfrac_bl'                      , 'real'      , 2), &
       var_info_type('qc_bl'                           , 'real'      , 2), &
       var_info_type('qi_bl'                           , 'real'      , 2), &
       var_info_type('ch'                              , 'real'      , 1), &
       var_info_type('kpbl'                            , 'integer'   , 1), &
       var_info_type('hpbl'                            , 'real'      , 1), &
       var_info_type('hfx'                             , 'real'      , 1), &
       var_info_type('cldfrac_cu'                      , 'real'      , 2), &
       var_info_type('refl10cm_cu'                     , 'real'      , 2), &
       var_info_type('mol'                             , 'real'      , 1), &
       var_info_type('qfx'                             , 'real'      , 1), &
       var_info_type('qsfc'                            , 'real'      , 1), &
       var_info_type('ustm'                            , 'real'      , 1), &
       var_info_type('zol'                             , 'real'      , 1), &
       var_info_type('br'                              , 'real'      , 1), &
       var_info_type('cd'                              , 'real'      , 1), &
       var_info_type('cda'                             , 'real'      , 1), &
       var_info_type('chs'                             , 'real'      , 1), &
       var_info_type('chs2'                            , 'real'      , 1), &
       var_info_type('cqs2'                            , 'real'      , 1), &
       var_info_type('cqs'                             , 'real'      , 1), &
       var_info_type('ck'                              , 'real'      , 1), &
       var_info_type('cka'                             , 'real'      , 1), &
       var_info_type('cpm'                             , 'real'      , 1), &
       var_info_type('flhc'                            , 'real'      , 1), &
       var_info_type('flqc'                            , 'real'      , 1), &
       var_info_type('gz1oz0'                          , 'real'      , 1), &
       var_info_type('lh'                              , 'real'      , 1), &
       var_info_type('psim'                            , 'real'      , 1), &
       var_info_type('psih'                            , 'real'      , 1), &
       var_info_type('qgh'                             , 'real'      , 1), &
       var_info_type('regime'                          , 'real'      , 1), &
       var_info_type('rmol'                            , 'real'      , 1), &
       var_info_type('wspd'                            , 'real'      , 1), &
       var_info_type('fh'                              , 'real'      , 1), &
       var_info_type('fm'                              , 'real'      , 1), &
       var_info_type('th2m'                            , 'real'      , 1), &
       var_info_type('dusfcg'                          , 'real'      , 1), &
       var_info_type('dvsfcg'                          , 'real'      , 1), &
       var_info_type('dtaux3d'                         , 'real'      , 2), &
       var_info_type('dtauy3d'                         , 'real'      , 2), &
       var_info_type('rubldiff'                        , 'real'      , 2), &
       var_info_type('rvbldiff'                        , 'real'      , 2), &
       var_info_type('i_acswdnb'                       , 'integer'   , 1), &
       var_info_type('i_acswdnbc'                      , 'integer'   , 1), &
       var_info_type('i_acswdnt'                       , 'integer'   , 1), &
       var_info_type('i_acswdntc'                      , 'integer'   , 1), &
       var_info_type('i_acswupb'                       , 'integer'   , 1), &
       var_info_type('i_acswupbc'                      , 'integer'   , 1), &
       var_info_type('i_acswupt'                       , 'integer'   , 1), &
       var_info_type('i_acswuptc'                      , 'integer'   , 1), &
       var_info_type('acswdnb'                         , 'real'      , 1), &
       var_info_type('acswdnbc'                        , 'real'      , 1), &
       var_info_type('acswdnt'                         , 'real'      , 1), &
       var_info_type('acswdntc'                        , 'real'      , 1), &
       var_info_type('acswupb'                         , 'real'      , 1), &
       var_info_type('acswupbc'                        , 'real'      , 1), &
       var_info_type('acswupt'                         , 'real'      , 1), &
       var_info_type('acswuptc'                        , 'real'      , 1), &
       var_info_type('gsw'                             , 'real'      , 1), &
       var_info_type('i_aclwdnb'                       , 'integer'   , 1), &
       var_info_type('i_aclwdnbc'                      , 'integer'   , 1), &
       var_info_type('i_aclwdnt'                       , 'integer'   , 1), &
       var_info_type('i_aclwdntc'                      , 'integer'   , 1), &
       var_info_type('i_aclwupb'                       , 'integer'   , 1), &
       var_info_type('i_aclwupbc'                      , 'integer'   , 1), &
       var_info_type('i_aclwupt'                       , 'integer'   , 1), &
       var_info_type('i_aclwuptc'                      , 'integer'   , 1), &
       var_info_type('aclwdnb'                         , 'real'      , 1), &
       var_info_type('aclwdnbc'                        , 'real'      , 1), &
       var_info_type('aclwdnt'                         , 'real'      , 1), &
       var_info_type('aclwdntc'                        , 'real'      , 1), &
       var_info_type('aclwupb'                         , 'real'      , 1), &
       var_info_type('aclwupbc'                        , 'real'      , 1), &
       var_info_type('aclwupt'                         , 'real'      , 1), &
       var_info_type('aclwuptc'                        , 'real'      , 1), &
       var_info_type('glw'                             , 'real'      , 1), &
       var_info_type('o3clim'                          , 'real'      , 2), &
       var_info_type('o3vmr'                           , 'real'      , 2), &
       var_info_type('acsnom'                          , 'real'      , 1), &
       var_info_type('acsnow'                          , 'real'      , 1), &
       var_info_type('canwat'                          , 'real'      , 1), &
       var_info_type('chklowq'                         , 'real'      , 1), &
       var_info_type('grdflx'                          , 'real'      , 1), &
       var_info_type('noahres'                         , 'real'      , 1), &
       var_info_type('potevp'                          , 'real'      , 1), &
       var_info_type('sfcrunoff'                       , 'real'      , 1), &
       var_info_type('smstav'                          , 'real'      , 1), &
       var_info_type('smstot'                          , 'real'      , 1), &
       var_info_type('snopcx'                          , 'real'      , 1), &
       var_info_type('snotime'                         , 'real'      , 1), &
       var_info_type('sstsk'                           , 'real'      , 1), &
       var_info_type('sstsk_dtc'                       , 'real'      , 1), &
       var_info_type('sstsk_dtw'                       , 'real'      , 1), &
       var_info_type('udrunoff'                        , 'real'      , 1), &
       var_info_type('rhosnf'                          , 'real'      , 1), &
       var_info_type('precipfr'                        , 'real'      , 1), &
       var_info_type('qsg'                             , 'real'      , 1), &
       var_info_type('qvg'                             , 'real'      , 1), &
       var_info_type('dew'                             , 'real'      , 1), &
       var_info_type('soilt1'                          , 'real'      , 1), &
       var_info_type('tsnav'                           , 'real'      , 1), &
       var_info_type('acrunoff'                        , 'real'      , 1), &
       var_info_type('snowfallac'                      , 'real'      , 1), &
       var_info_type('smfr3d'                          , 'real'      , 2), &
       var_info_type('k22_shallow'                     , 'integer'   , 1), &
       var_info_type('kbcon_shallow'                   , 'integer'   , 1), &
       var_info_type('ktop_shallow'                    , 'integer'   , 1), &
       var_info_type('ktop_deep'                       , 'integer'   , 1), &
       var_info_type('xmb_total'                       , 'real'      , 1), &
       var_info_type('xmb_shallow'                     , 'real'      , 1), &
       var_info_type('qc_cu'                           , 'real'      , 2), &
       var_info_type('qi_cu'                           , 'real'      , 2), &
       var_info_type('rthmpten'                        , 'real'      , 2), &
       var_info_type('rqvmpten'                        , 'real'      , 2), &
       var_info_type('rqcmpten'                        , 'real'      , 2), &
       var_info_type('rqrmpten'                        , 'real'      , 2), &
       var_info_type('rqimpten'                        , 'real'      , 2), &
       var_info_type('rqsmpten'                        , 'real'      , 2), &
       var_info_type('rqgmpten'                        , 'real'      , 2), &
       var_info_type('rncmpten'                        , 'real'      , 2), &
       var_info_type('rnimpten'                        , 'real'      , 2), &
       var_info_type('rnrmpten'                        , 'real'      , 2), &
       var_info_type('rnifampten'                      , 'real'      , 2), &
       var_info_type('rnwfampten'                      , 'real'      , 2), &
       var_info_type('rthcuten'                        , 'real'      , 2), &
       var_info_type('rqvcuten'                        , 'real'      , 2), &
       var_info_type('rqccuten'                        , 'real'      , 2), &
       var_info_type('rqicuten'                        , 'real'      , 2), &
       var_info_type('rqrcuten'                        , 'real'      , 2), &
       var_info_type('rqscuten'                        , 'real'      , 2), &
       var_info_type('rqvdynten'                       , 'real'      , 2), &
       var_info_type('rthdynten'                       , 'real'      , 2), &
       var_info_type('rucuten'                         , 'real'      , 2), &
       var_info_type('rvcuten'                         , 'real'      , 2), &
       var_info_type('rublten'                         , 'real'      , 2), &
       var_info_type('rvblten'                         , 'real'      , 2), &
       var_info_type('rthblten'                        , 'real'      , 2), &
       var_info_type('rqvblten'                        , 'real'      , 2), &
       var_info_type('rqcblten'                        , 'real'      , 2), &
       var_info_type('rqiblten'                        , 'real'      , 2), &
       var_info_type('rqsblten'                        , 'real'      , 2), &
       var_info_type('rncblten'                        , 'real'      , 2), &
       var_info_type('rniblten'                        , 'real'      , 2), &
       var_info_type('rnifablten'                      , 'real'      , 2), &
       var_info_type('rnwfablten'                      , 'real'      , 2), &
       var_info_type('rthratensw'                      , 'real'      , 2), &
       var_info_type('rthratenlw'                      , 'real'      , 2), &
       var_info_type('vcpool'                          , 'real'      , 1), &
       var_info_type('sub3d_rthcuten'                  , 'real'      , 2), &
       var_info_type('sub3d_rqvcuten'                  , 'real'      , 2), &
       var_info_type('sub3d_rucuten'                   , 'real'      , 2), &
       var_info_type('sub3d_rvcuten'                   , 'real'      , 2), &
       var_info_type('sigma_deep'                      , 'real'      , 1), &
       var_info_type('smcrel'                          , 'real'      , 2), &
       var_info_type('t_oml'                           , 'real'      , 1), &
       var_info_type('t_oml_initial'                   , 'real'      , 1), &
       var_info_type('t_oml_200m_initial'              , 'real'      , 1), &
       var_info_type('h_oml'                           , 'real'      , 1), &
       var_info_type('hu_oml'                          , 'real'      , 1), &
       var_info_type('hv_oml'                          , 'real'      , 1), &
       var_info_type('lai'                             , 'real'      , 1), &
       var_info_type('isice_lu'                        , 'integer'   , 0), &
       var_info_type('iswater_lu'                      , 'integer'   , 0), &
       var_info_type('sfc_albbck'                      , 'real'      , 1), &
       var_info_type('sfc_albedo'                      , 'real'      , 1), &
       var_info_type('sfc_emibck'                      , 'real'      , 1), &
       var_info_type('mavail'                          , 'real'      , 1), &
       var_info_type('sfc_emiss'                       , 'real'      , 1), &
       var_info_type('thc'                             , 'real'      , 1), &
       var_info_type('ust'                             , 'real'      , 1), &
       var_info_type('xicem'                           , 'real'      , 1), &
       var_info_type('z0'                              , 'real'      , 1), &
       var_info_type('znt'                             , 'real'      , 1), &
       var_info_type('skintemp'                        , 'real'      , 1), &
       var_info_type('snow'                            , 'real'      , 1), &
       var_info_type('snowc'                           , 'real'      , 1), &
       var_info_type('snowh'                           , 'real'      , 1), &
       var_info_type('sst'                             , 'real'      , 1), &
       var_info_type('tmn'                             , 'real'      , 1), &
       var_info_type('vegfra'                          , 'real'      , 1), &
       var_info_type('seaice'                          , 'real'      , 1), &
       var_info_type('xice'                            , 'real'      , 1), &
       var_info_type('xland'                           , 'real'      , 1), &
       var_info_type('u10'                             , 'real'      , 1), &
       var_info_type('v10'                             , 'real'      , 1), &
       var_info_type('q2'                              , 'real'      , 1), &
       var_info_type('t2m'                             , 'real'      , 1), &
       var_info_type('precipw'                         , 'real'      , 1), &
       var_info_type('dzs'                             , 'real'      , 2), &
       var_info_type('zs'                              , 'real'      , 2), &
       var_info_type('ter'                             , 'real'      , 1), &
       var_info_type('sh2o'                            , 'real'      , 2), &
       var_info_type('smois'                           , 'real'      , 2), &
       var_info_type('tslb'                            , 'real'      , 2), &
       var_info_type('h_oml_initial'                   , 'real'      , 1)  &
    ]
contains
  !> #########################################################################################
  !> Procedure to set the da_state (mpasout) fields that standalone MPAS sets once at
  !> initialization.
  !>
  !> #########################################################################################
  subroutine ufs_mpas_init_mpasout(warm_start)
    use mpas_derived_types, only : mpas_pool_type
    use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_get_dimension, mpas_pool_get_array
    ! Arguments
    logical, intent(in) :: warm_start   ! .true. when sstsk and mavail were read from mpasout
    ! Locals
    type(mpas_pool_type), pointer :: diag_phys, sfc_input
    real(RKIND), pointer :: tmn(:), sst(:), tlag(:,:), tyear_mean(:), sstsk(:), chklowq(:), mavail(:)
    integer,     pointer :: nCellsSolve, nLags
    integer :: iCol

    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'nCellsSolve', nCellsSolve)
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'nLags',       nLags)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'diag_physics', diag_phys)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'sfc_input',    sfc_input)

    call mpas_pool_get_array(sfc_input, 'tmn',        tmn)
    call mpas_pool_get_array(sfc_input, 'sst',        sst)
    call mpas_pool_get_array(diag_phys, 'tlag',       tlag)
    call mpas_pool_get_array(diag_phys, 'tyear_mean', tyear_mean)
    call mpas_pool_get_array(diag_phys, 'sstsk',      sstsk)
    call mpas_pool_get_array(diag_phys, 'chklowq',    chklowq)
    call mpas_pool_get_array(diag_phys, 'mavail',     mavail)

    do iCol = 1, nCellsSolve
       ! Standalone mpas_atmphys_init resets these unless config_do_restart, i.e. also when cycling.
       tlag(1:nLags,iCol) = tmn(iCol)
       tyear_mean(iCol)   = tmn(iCol)
       chklowq(iCol)      = 1._RKIND     ! RUC sets chklowq = 1
       ! Standalone skips these when cycling (config_do_DAcycling); a warm start keeps the file values.
       if (.not. warm_start) then
          sstsk(iCol)  = sst(iCol)
          mavail(iCol) = 1._RKIND        ! water value; ufs_mpas_phys_diag overwrites land
       end if
    end do
    ! All other mpasout-only fields keep their registry default (0)

  end subroutine ufs_mpas_init_mpasout

  !> #########################################################################################
  !> Procedure to fill the da_state (mpasout) fields that are not otherwise kept current in
  !> the MPAS pools, from the CCPP data containers. Call after ufs_mpas_phys_diag and before
  !> the mpasout or history (output) stream is written; the history stream also carries the
  !> land-surface fields set here (xland, vegfra, canwat, snow*, snowfallac, sfcrunoff, br,
  !> tslb, smois, sh2o).
  !>
  !> Fields that CCPP only keeps as interstitials (bulk Richardson number, drag coefficients,
  !> similarity functions at 10 m/2 m, ...) are rebuilt from persistent fields, following
  !> module_sf_mynnsfc, because each thread's interstitial only holds its last block.
  !> DJS: We could update mynnsfc to output these fields?
  !>
  !> #########################################################################################
  subroutine ufs_mpas_fill_mpasout(statein, control, diagnostics, surface, coupling)
    use GFS_typedefs,       only : GFS_statein_type, GFS_control_type, GFS_diag_type
    use GFS_typedefs,       only : GFS_sfcprop_type, GFS_coupling_type
    use mpas_derived_types, only : mpas_pool_type
    use mpas_pool_routines, only : mpas_pool_get_subpool, mpas_pool_get_dimension
    use mpas_pool_routines, only : mpas_pool_get_array, mpas_pool_get_config

    ! Arguments
    type(GFS_statein_type),  intent(in) :: statein
    type(GFS_control_type),  intent(in) :: control
    type(GFS_diag_type),     intent(in) :: diagnostics
    type(GFS_sfcprop_type),  intent(in) :: surface
    type(GFS_coupling_type), intent(in) :: coupling

    ! Locals
    type(mpas_pool_type), pointer :: diag_phys, sfc_input, mesh
    integer,     pointer :: nThreads, cellSolveThreadStart(:), cellSolveThreadEnd(:)
    integer,     pointer :: nSoilLevels, nVertLevels, landmask(:)
    logical,     pointer :: config_frac_seaice
    real(RKIND), pointer :: zgrid(:,:)
    ! sfc_input
    real(RKIND), pointer :: tslb(:,:), smois(:,:), sh2o(:,:)
    real(RKIND), pointer :: canwat(:), snow(:), snowh(:), snowc(:), vegfra(:)
    real(RKIND), pointer :: xice(:), seaice(:), xland(:)
    ! diag_physics
    real(RKIND), pointer :: smfr3d(:,:), cldfrac(:,:), qke_adv(:,:), o3vmr(:,:)
    real(RKIND), pointer :: soilt1(:), tsnav(:), qvg(:), qcg(:), qsg(:), rhosnf(:)
    real(RKIND), pointer :: acsnow(:), snowfallac(:), lai(:), precipfr(:)
    real(RKIND), pointer :: sfcrunoff(:), udrunoff(:), acrunoff(:), grdflx(:)
    real(RKIND), pointer :: th2m(:), flhc(:), flqc(:), u10(:), v10(:), nwfa2d(:), nifa2d(:)
    real(RKIND), pointer :: gsw(:), glw(:), xicem(:)
    real(RKIND), pointer :: ch(:), cd(:), cda(:), ck(:), cka(:), cpm(:), qgh(:)
    real(RKIND), pointer :: gz1oz0(:), psim(:), psih(:), wspd(:), br(:)
    ! Locals
    integer :: iCol, ithread, nsoil, nlev, isfc
    real(RKIND) :: xice_threshold, karman, fm, fh, ust, wspd10, za, z0, t1, p1, q1, qv1
    real(RKIND) :: rho1, thv1, thvs, psfc, tsk
    real(RKIND), parameter :: cp = 1004.5_RKIND, rd = 287.05_RKIND, grav = 9.81_RKIND
    real(RKIND), parameter :: rcp = rd/cp, p00 = 1.e5_RKIND, t0c = 273.15_RKIND
    real(RKIND), parameter :: m2mm = 1000._RKIND, mm2m = 1.e-3_RKIND
    real(RKIND), parameter :: mw_air = 28.966_RKIND, mw_o3 = 47.998_RKIND
    character(len=*), parameter :: subname = 'ufs_mpas_io::ufs_mpas_fill_mpasout'

    karman = 0.4_RKIND

    ! Dimensions, openMP information, configuration
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'nThreads',             nThreads)
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'cellSolveThreadEnd',   cellSolveThreadEnd)
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'nSoilLevels',          nSoilLevels)
    call mpas_pool_get_dimension(domain_ptr % blocklist % dimensions, 'nVertLevels',          nVertLevels)
    call mpas_pool_get_config(domain_ptr % blocklist % configs, 'config_frac_seaice', config_frac_seaice)
    xice_threshold = 0.5_RKIND
    if (config_frac_seaice) xice_threshold = 0.02_RKIND

    ! MPAS pools
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'diag_physics', diag_phys)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'sfc_input',    sfc_input)
    call mpas_pool_get_subpool(domain_ptr % blocklist % structs, 'mesh',         mesh)
    call mpas_pool_get_array(mesh,      'zgrid',        zgrid)

    call mpas_pool_get_array(sfc_input, 'landmask',     landmask)
    call mpas_pool_get_array(sfc_input, 'tslb',         tslb)
    call mpas_pool_get_array(sfc_input, 'smois',        smois)
    call mpas_pool_get_array(sfc_input, 'sh2o',         sh2o)
    call mpas_pool_get_array(sfc_input, 'canwat',       canwat)
    call mpas_pool_get_array(sfc_input, 'snow',         snow)
    call mpas_pool_get_array(sfc_input, 'snowh',        snowh)
    call mpas_pool_get_array(sfc_input, 'snowc',        snowc)
    call mpas_pool_get_array(sfc_input, 'vegfra',       vegfra)
    call mpas_pool_get_array(sfc_input, 'xice',         xice)
    call mpas_pool_get_array(sfc_input, 'seaice',       seaice)
    call mpas_pool_get_array(sfc_input, 'xland',        xland)

    call mpas_pool_get_array(diag_phys, 'smfr3d',       smfr3d)
    call mpas_pool_get_array(diag_phys, 'cldfrac',      cldfrac)
    call mpas_pool_get_array(diag_phys, 'qke_adv',      qke_adv)
    call mpas_pool_get_array(diag_phys, 'o3vmr',        o3vmr)
    call mpas_pool_get_array(diag_phys, 'soilt1',       soilt1)
    call mpas_pool_get_array(diag_phys, 'tsnav',        tsnav)
    call mpas_pool_get_array(diag_phys, 'qvg',          qvg)
    call mpas_pool_get_array(diag_phys, 'qcg',          qcg)
    call mpas_pool_get_array(diag_phys, 'qsg',          qsg)
    call mpas_pool_get_array(diag_phys, 'rhosnf',       rhosnf)
    call mpas_pool_get_array(diag_phys, 'acsnow',       acsnow)
    call mpas_pool_get_array(diag_phys, 'snowfallac',   snowfallac)
    call mpas_pool_get_array(diag_phys, 'lai',          lai)
    call mpas_pool_get_array(diag_phys, 'precipfr',     precipfr)
    call mpas_pool_get_array(diag_phys, 'sfcrunoff',    sfcrunoff)
    call mpas_pool_get_array(diag_phys, 'udrunoff',     udrunoff)
    call mpas_pool_get_array(diag_phys, 'acrunoff',     acrunoff)
    call mpas_pool_get_array(diag_phys, 'grdflx',       grdflx)
    call mpas_pool_get_array(diag_phys, 'th2m',         th2m)
    call mpas_pool_get_array(diag_phys, 'flhc',         flhc)
    call mpas_pool_get_array(diag_phys, 'flqc',         flqc)
    call mpas_pool_get_array(diag_phys, 'u10',          u10)
    call mpas_pool_get_array(diag_phys, 'v10',          v10)
    call mpas_pool_get_array(diag_phys, 'nwfa2d',       nwfa2d)
    call mpas_pool_get_array(diag_phys, 'nifa2d',       nifa2d)
    call mpas_pool_get_array(diag_phys, 'gsw',          gsw)
    call mpas_pool_get_array(diag_phys, 'glw',          glw)
    call mpas_pool_get_array(diag_phys, 'xicem',        xicem)
    call mpas_pool_get_array(diag_phys, 'ch',           ch)
    call mpas_pool_get_array(diag_phys, 'cd',           cd)
    call mpas_pool_get_array(diag_phys, 'cda',          cda)
    call mpas_pool_get_array(diag_phys, 'ck',           ck)
    call mpas_pool_get_array(diag_phys, 'cka',          cka)
    call mpas_pool_get_array(diag_phys, 'cpm',          cpm)
    call mpas_pool_get_array(diag_phys, 'qgh',          qgh)
    call mpas_pool_get_array(diag_phys, 'gz1oz0',       gz1oz0)
    call mpas_pool_get_array(diag_phys, 'psim',         psim)
    call mpas_pool_get_array(diag_phys, 'psih',         psih)
    call mpas_pool_get_array(diag_phys, 'wspd',         wspd)
    call mpas_pool_get_array(diag_phys, 'br',           br)

    nlev = min(nVertLevels, control % levs)

    do ithread = 1, nThreads
       do iCol = cellSolveThreadStart(ithread), cellSolveThreadEnd(ithread)

          ! Surface type: 1 = land, 2 = sea ice, 0 = open water (as ufs_mpas_sfc_rad_update).
          isfc = nint(surface % slmsk(iCol))

          ! ------------------------------------------------------------------------------
          ! Sea ice and land/water masks
          ! ------------------------------------------------------------------------------
          xicem(iCol) = xice(iCol)
          if (xice(iCol) >= xice_threshold) then
             seaice(iCol) = 1._RKIND
          else
             seaice(iCol) = 0._RKIND
          end if
          if (landmask(iCol) == 1 .or. seaice(iCol) > 0.5_RKIND) then
             xland(iCol) = 1._RKIND
          else
             xland(iCol) = 2._RKIND
          end if

          ! ------------------------------------------------------------------------------
          ! Land-surface state (CCPP sfc. composites)
          ! ------------------------------------------------------------------------------
          canwat(iCol) = surface % canopy(iCol)
          snow(iCol)   = surface % weasd(iCol)
          snowh(iCol)  = mm2m * surface % snowd(iCol)
          vegfra(iCol) = 100._RKIND * surface % vfrac(iCol)
          if (isfc == 2) then
             snowc(iCol) = surface % sncovr_ice(iCol)
          else
             snowc(iCol) = surface % sncovr(iCol)
          end if

          ! ------------------------------------------------------------------------------
          ! Land-surface model state: RUC
          ! ------------------------------------------------------------------------------
          if (control % lsm == control % lsm_ruc) then
             nsoil = min(nSoilLevels, control % lsoil_lsm)
             tslb(1:nsoil,iCol)   = surface % tslb(iCol,1:nsoil)
             smois(1:nsoil,iCol)  = surface % smois(iCol,1:nsoil)
             sh2o(1:nsoil,iCol)   = surface % sh2o(iCol,1:nsoil)
             smfr3d(1:nsoil,iCol) = surface % keepsmfr(iCol,1:nsoil)

             rhosnf(iCol) = surface % rhofr(iCol)
             lai(iCol)    = surface % xlaixy(iCol)

             select case (isfc)
             case (1)
                soilt1(iCol)     = surface % tsnow_land(iCol)
                qvg(iCol)        = surface % qwv_surf_land(iCol)
                qcg(iCol)        = surface % clw_surf_land(iCol)
                acsnow(iCol)     = surface % acsnow_land(iCol)
                snowfallac(iCol) = surface % snowfallac_land(iCol)
                tsnav(iCol)      = min(0._RKIND, 0.5_RKIND*real(surface % tsfcl(iCol) + &
                                       surface % tsnow_land(iCol), RKIND) - t0c)
             case (2)
                soilt1(iCol)     = surface % tsnow_ice(iCol)
                qvg(iCol)        = surface % qwv_surf_ice(iCol)
                qcg(iCol)        = surface % clw_surf_ice(iCol)
                acsnow(iCol)     = surface % acsnow_ice(iCol)
                snowfallac(iCol) = surface % snowfallac_ice(iCol)
                tsnav(iCol)      = min(0._RKIND, 0.5_RKIND*real(surface % tisfc(iCol) + &
                                       surface % tsnow_ice(iCol), RKIND) - t0c)
             end select

          ! ------------------------------------------------------------------------------
          ! Noah / Noah-MP soil state (smc/stc/slc, control%lsoil levels; the reverse of
          ! the mapping from the MPAS soil fields in ufs_mpas_sfc_to_physics)
          ! ------------------------------------------------------------------------------
          else if (control % lsm == control % lsm_noah .or. control % lsm == control % lsm_noahmp) then
             nsoil = min(nSoilLevels, control % lsoil)
             tslb(1:nsoil,iCol)  = surface % stc(iCol,1:nsoil)
             smois(1:nsoil,iCol) = surface % smc(iCol,1:nsoil)
             if (associated(surface % slc)) sh2o(1:nsoil,iCol) = surface % slc(iCol,1:nsoil)
          end if

          ! Saturation mixing ratio at the skin temperature (RUC keeps it internal)
          tsk       = real(surface % tsfc(iCol), RKIND)
          psfc      = real(statein % pgr(iCol),  RKIND)
          qsg(iCol) = qsat_mr(tsk, psfc)

          ! Runoff (GFS accumulators: zeroed every fhzero hours; standalone is a run total)
          sfcrunoff(iCol) = diagnostics % srunoff(iCol)
          acrunoff(iCol)  = diagnostics % runoff(iCol)
          udrunoff(iCol)  = diagnostics % runoff(iCol) - diagnostics % srunoff(iCol)
          grdflx(iCol)    = diagnostics % gfluxi(iCol)

          ! Frozen precipitation on the last time step (m -> mm)
          precipfr(iCol) = m2mm * (diagnostics % snow(iCol) + diagnostics % graupel(iCol) + &
                                   diagnostics % ice(iCol))

          ! ------------------------------------------------------------------------------
          ! Radiation (values from the last radiation call, as in standalone)
          ! ------------------------------------------------------------------------------
          gsw(iCol) = coupling % sfcnsw(iCol)
          glw(iCol) = coupling % sfcdlw(iCol)
          if (associated(diagnostics % cldfra)) then
             cldfrac(1:nlev,iCol) = diagnostics % cldfra(iCol,1:nlev)
          end if

          ! ------------------------------------------------------------------------------
          ! Microphysics, aerosols and tracers
          ! ------------------------------------------------------------------------------
          if (associated(coupling % nwfa2d)) nwfa2d(iCol) = coupling % nwfa2d(iCol)
          if (associated(coupling % nifa2d)) nifa2d(iCol) = coupling % nifa2d(iCol)
          if (control % ntke > 0) then
             qke_adv(1:nlev,iCol) = statein % qgrs(iCol,1:nlev,control % ntke)
          end if
          if (control % ntoz > 0) then
             o3vmr(1:nlev,iCol) = (mw_air/mw_o3) * statein % qgrs(iCol,1:nlev,control % ntoz)
          end if

          ! ------------------------------------------------------------------------------
          ! MYNN surface layer
          ! ------------------------------------------------------------------------------
          th2m(iCol) = surface % th2m(iCol)
          flhc(iCol) = surface % flhc(iCol)
          flqc(iCol) = surface % flqc(iCol)
          u10(iCol)  = diagnostics % u10m(iCol)
          v10(iCol)  = diagnostics % v10m(iCol)

          ! Lowest model level
          t1   = real(statein % tgrs(iCol,1), RKIND)
          p1   = real(statein % prsl(iCol,1), RKIND)
          q1   = real(statein % qgrs(iCol,1,control % ntqv), RKIND)
          qv1  = q1 / max(1.e-12_RKIND, 1._RKIND - q1)
          za   = 0.5_RKIND * (zgrid(2,iCol) - zgrid(1,iCol))
          z0   = max(1.e-6_RKIND, 0.01_RKIND * real(surface % zorl(iCol), RKIND))

          cpm(iCol)  = cp * (1._RKIND + 0.84_RKIND*qv1)
          qgh(iCol)  = qsat_mr(t1, p1)
          rho1       = p1 / (rd * t1 * (1._RKIND + 0.608_RKIND*q1))
          ch(iCol)   = flhc(iCol) / (cpm(iCol) * rho1)
          wspd(iCol) = max(0.1_RKIND, sqrt(real(statein % ugrs(iCol,1)**2 + &
                                                statein % vgrs(iCol,1)**2, RKIND)))

          ! Bulk Richardson number at the lowest level
          thv1     = t1  * (p00/p1)**rcp   * (1._RKIND + 0.608_RKIND*q1)
          thvs     = tsk * (p00/psfc)**rcp * (1._RKIND + 0.608_RKIND*real(surface % qss(iCol), RKIND))
          br(iCol) = grav / thv1 * za * (thv1 - thvs) / (wspd(iCol)*wspd(iCol))

          ! Similarity functions and drag/exchange coefficients
          fm = max(1.e-2_RKIND, real(surface % ffmm(iCol), RKIND))
          fh = max(1.e-2_RKIND, real(surface % ffhh(iCol), RKIND))
          gz1oz0(iCol) = log(za / z0)
          psim(iCol)   = gz1oz0(iCol) - fm
          psih(iCol)   = gz1oz0(iCol) - fh      ! approximation: Standalopne uses log(za/zt)
          cda(iCol)    = (karman/fm)**2
          cka(iCol)    = (karman/fm) * (karman/fh)
          ust    = max(1.e-4_RKIND, real(surface % uustar(iCol), RKIND))
          wspd10 = max(0.1_RKIND, sqrt(u10(iCol)**2 + v10(iCol)**2))
          cd(iCol) = (ust/wspd10)**2
          ! chs2 (2-m heat exchange coefficient) exists only with the MYNN surface layer
          ! (allocated when do_mynnsfclay). Otherwise (e.g. GFS suites) use the exchange
          ! coefficient at the lowest model level instead.
          if (control % do_mynnsfclay) then
             ck(iCol) = sqrt(cd(iCol)) * real(surface % chs2(iCol), RKIND) / ust
          else
             ck(iCol) = cka(iCol)
          end if

       end do
    end do

  contains

    !> Saturation mixing ratio (kg kg-1) as in module_sf_mynnsfc (ice below 0C, Bolton above)
    real(RKIND) function qsat_mr(t, p)
      real(RKIND), intent(in) :: t, p
      real(RKIND), parameter :: svp1 = 0.6112_RKIND, svp2 = 17.67_RKIND, svp3 = 29.65_RKIND
      real(RKIND), parameter :: svpt0 = 273.15_RKIND, ep2 = 0.622_RKIND
      real(RKIND) :: e1, pl
      if (t < 273.15_RKIND) then
         e1 = svp1*exp(4648._RKIND*(1._RKIND/273.15_RKIND - 1._RKIND/t) - &
              11.64_RKIND*log(273.15_RKIND/t) + 0.02265_RKIND*(273.15_RKIND - t))
      else
         e1 = svp1*exp(svp2*(t - svpt0)/(t - svp3))
      end if
      pl = p / 1000._RKIND
      qsat_mr = ep2*e1 / max(1.e-3_RKIND, pl - e1)
    end function qsat_mr

  end subroutine ufs_mpas_fill_mpasout

end module ufs_mpas_io_mpasout
