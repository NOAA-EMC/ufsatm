!> ###########################################################################################
!> \file ufs_mpas_io_history.F90
!>
!> This (PUBLIC) module contains the UFS-MPAS I/O interface to the MPAS history stream
!>
!> history_var_info_list: Analogous to the history stream in the MPAS Registry.xml file
!>
!> ###########################################################################################
module ufs_mpas_io_history
  use ufs_mpas_io_mod,  only : var_info_type  
  implicit none
  !> #########################################################################################
  !> This list corresponds to the "output" stream in MPAS registry.
  !> Standalone MPAS writes this stream as history.$Y-$M-$D_$h.$m.$s.nc.
  !> The stream_list.atmosphere.output file selects which of these are written.
  !>
  !> Besides the dynamics fields, the list holds the surface, soil and PBL fields that
  !> standalone MPAS (hrrrv5) writes in this stream and that MPASSIT reads from the history
  !> file (fix/mpassit/histlist_* in rrfs-workflow), plus xtime, zs and dzs, which MPASSIT
  !> always reads. The physics fields are copied from CCPP into the MPAS pools before the
  !> stream is written (ufs_mpas_phys_diag and ufs_mpas_fill_mpasout).
  !> #########################################################################################
  type(var_info_type), parameter :: history_var_info_list(*) = [ &
       var_info_type('stoch_pattern_sppt'              , 'real',       2), &
       var_info_type('Time'                            , 'real'      , 0), &
       var_info_type('initial_time'                    , 'character' , 0), &
       var_info_type('divergence'                      , 'real'      , 2), &
       var_info_type('pressure'                        , 'real'      , 2), &
       var_info_type('relhum'                          , 'real'      , 2), &
       var_info_type('rho'                             , 'real'      , 2), &
       var_info_type('scalars'                         , 'real'      , 3), &
       var_info_type('surface_pressure'                , 'real'      , 1), &
       var_info_type('theta'                           , 'real'      , 2), &
       var_info_type('u'                               , 'real'      , 2), &
       var_info_type('uReconstructMeridional'          , 'real'      , 2), &
       var_info_type('uReconstructZonal'               , 'real'      , 2), &
       var_info_type('vorticity'                       , 'real'      , 2), &
       var_info_type('w'                               , 'real'      , 2), &
       var_info_type('zz'                              , 'real'      , 2), &
       var_info_type('xtime'                           , 'character' , 0), &
       ! Mesh and soil-layer geometry
       var_info_type('zgrid'                           , 'real'      , 2), &
       var_info_type('zs'                              , 'real'      , 2), &
       var_info_type('dzs'                             , 'real'      , 2), &
       ! Static surface fields (from the initial-condition file)
       var_info_type('ivgtyp'                          , 'integer'   , 1), &
       var_info_type('isltyp'                          , 'integer'   , 1), &
       var_info_type('shdmin'                          , 'real'      , 1), &
       var_info_type('shdmax'                          , 'real'      , 1), &
       ! Land-surface state (filled from CCPP by ufs_mpas_fill_mpasout)
       var_info_type('xland'                           , 'real'      , 1), &
       var_info_type('vegfra'                          , 'real'      , 1), &
       var_info_type('canwat'                          , 'real'      , 1), &
       var_info_type('snow'                            , 'real'      , 1), &
       var_info_type('snowh'                           , 'real'      , 1), &
       var_info_type('snowc'                           , 'real'      , 1), &
       var_info_type('snowfallac'                      , 'real'      , 1), &
       var_info_type('sfcrunoff'                       , 'real'      , 1), &
       var_info_type('br'                              , 'real'      , 1), &
       var_info_type('tslb'                            , 'real'      , 2), &
       var_info_type('smois'                           , 'real'      , 2), &
       var_info_type('sh2o'                            , 'real'      , 2), &
       ! Physics diagnostics (filled from CCPP by ufs_mpas_phys_diag; also in diag_phys)
       var_info_type('skintemp'                        , 'real'      , 1), &
       var_info_type('sst'                             , 'real'      , 1), &
       var_info_type('sfc_albedo'                      , 'real'      , 1), &
       var_info_type('mavail'                          , 'real'      , 1), &
       var_info_type('znt'                             , 'real'      , 1), &
       var_info_type('ust'                             , 'real'      , 1), &
       var_info_type('hfx'                             , 'real'      , 1), &
       var_info_type('lh'                              , 'real'      , 1), &
       var_info_type('rmol'                            , 'real'      , 1), &
       var_info_type('hpbl'                            , 'real'      , 1), &
       var_info_type('snownc'                          , 'real'      , 1), &
       var_info_type('graupelnc'                       , 'real'      , 1), &
       var_info_type('cldfrac_bl'                      , 'real'      , 2), &
       var_info_type('qke'                             , 'real'      , 2), &
       var_info_type('el_pbl'                          , 'real'      , 2)  &
    ]
  
contains
  
end module ufs_mpas_io_history
