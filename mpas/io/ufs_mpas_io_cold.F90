!> ###########################################################################################
!> \file ufs_mpas_io_cold.F90
!>
!> This (PUBLIC) module contains the UFS-MPAS I/O interface to the MPAS initial conditions.
!> A cold start reads all of these streams from ic_filename (init.nc). A warm start reads only
!> the invariant stream, from invariant_filename, and the mpasout stream from ic_filename.
!>
!> - invariant_var_info_list:     Analogous to the invariant stream in the MPAS Registry.xml file
!> - input_var_info_list:         Analogous to the input stream ...
!> - ugwp_oro_data_var_info_list: Analogous to the ugwp_oro_data_in streamm ...
!> - sfc_input_var_info_list:     Analogous to the sfc_input stream ...
!> - ufs_mpas_open_oro:           Procedure to open orography data file
!> - ufs_mpas_open_init:          Procedure to open IC data file
!> - ufs_mpas_open_invariant:     Procedure to open the invariant data file
!>
!> ###########################################################################################
module ufs_mpas_io_cold
  use ufs_mpas_io_mod, only : var_info_type, corelist, domain_ptr, clock
  !> #########################################################################################
  !> This list corresponds to the "invariant" stream in MPAS registry.
  !> It consists of the mesh (horizontal and vertical grid) and the static surface fields:
  !> land use and soil fractions, monthly climatologies, and the GWD orography statistics.
  !> Static fields that can be updated by cycling (ivgtyp, isltyp, landmask, ter) are kept
  !> in sfc_input, so a warm start reads them from the mpasout file.
  !> #########################################################################################
  type(var_info_type), parameter :: invariant_var_info_list(*) = [ &
       var_info_type('angleEdge'                       , 'real'      , 1), &
       var_info_type('areaCell'                        , 'real'      , 1), &
       var_info_type('areaTriangle'                    , 'real'      , 1), &
       var_info_type('bdyMaskCell'                     , 'integer'   , 1), &
       var_info_type('bdyMaskEdge'                     , 'integer'   , 1), &
       var_info_type('bdyMaskVertex'                   , 'integer'   , 1), &
       var_info_type('cellTangentPlane'                , 'real'      , 3), &
       var_info_type('cellsOnCell'                     , 'integer'   , 2), &
       var_info_type('cellsOnEdge'                     , 'integer'   , 2), &
       var_info_type('cellsOnVertex'                   , 'integer'   , 2), &
       var_info_type('cf1'                             , 'real'      , 0), &
       var_info_type('cf2'                             , 'real'      , 0), &
       var_info_type('cf3'                             , 'real'      , 0), &
       var_info_type('coeffs_reconstruct'              , 'real'      , 3), &
       var_info_type('dcEdge'                          , 'real'      , 1), &
       var_info_type('deriv_two'                       , 'real'      , 3), &
       var_info_type('dss'                             , 'real'      , 2), &
       var_info_type('dvEdge'                          , 'real'      , 1), &
       var_info_type('dzu'                             , 'real'      , 1), &
       var_info_type('edgeNormalVectors'               , 'real'      , 2), &
       var_info_type('edgesOnCell'                     , 'integer'   , 2), &
       var_info_type('edgesOnEdge'                     , 'integer'   , 2), &
       var_info_type('edgesOnVertex'                   , 'integer'   , 2), &
       var_info_type('fEdge'                           , 'real'      , 1), &
       var_info_type('fVertex'                         , 'real'      , 1), &
       var_info_type('fzm'                             , 'real'      , 1), &
       var_info_type('fzp'                             , 'real'      , 1), &
       var_info_type('indexToCellID'                   , 'integer'   , 1), &
       var_info_type('indexToEdgeID'                   , 'integer'   , 1), &
       var_info_type('indexToVertexID'                 , 'integer'   , 1), &
       var_info_type('kiteAreasOnVertex'               , 'real'      , 2), &
       var_info_type('latCell'                         , 'real'      , 1), &
       var_info_type('latEdge'                         , 'real'      , 1), &
       var_info_type('latVertex'                       , 'real'      , 1), &
       var_info_type('localVerticalUnitVectors'        , 'real'      , 2), &
       var_info_type('lonCell'                         , 'real'      , 1), &
       var_info_type('lonEdge'                         , 'real'      , 1), &
       var_info_type('lonVertex'                       , 'real'      , 1), &
       var_info_type('meshDensity'                     , 'real'      , 1), &
       var_info_type('nEdgesOnCell'                    , 'integer'   , 1), &
       var_info_type('nEdgesOnEdge'                    , 'integer'   , 1), &
       var_info_type('nominalMinDc'                    , 'real'      , 0), &
       var_info_type('qv_init'                         , 'real'      , 1), &
       var_info_type('rdzu'                            , 'real'      , 1), &
       var_info_type('rdzw'                            , 'real'      , 1), &
       var_info_type('soiltemp'                        , 'real'      , 1), &
       var_info_type('t_init'                          , 'real'      , 2), &
       var_info_type('u_init'                          , 'real'      , 1), &
       var_info_type('v_init'                          , 'real'      , 1), &
       var_info_type('verticesOnCell'                  , 'integer'   , 2), &
       var_info_type('verticesOnEdge'                  , 'integer'   , 2), &
       var_info_type('weightsOnEdge'                   , 'real'      , 2), &
       var_info_type('xCell'                           , 'real'      , 1), &
       var_info_type('xEdge'                           , 'real'      , 1), &
       var_info_type('xVertex'                         , 'real'      , 1), &
       var_info_type('yCell'                           , 'real'      , 1), &
       var_info_type('yEdge'                           , 'real'      , 1), &
       var_info_type('yVertex'                         , 'real'      , 1), &
       var_info_type('zCell'                           , 'real'      , 1), &
       var_info_type('zEdge'                           , 'real'      , 1), &
       var_info_type('zVertex'                         , 'real'      , 1), &
       var_info_type('zb'                              , 'real'      , 3), &
       var_info_type('zb3'                             , 'real'      , 3), &
       var_info_type('zgrid'                           , 'real'      , 2), &
       var_info_type('zxu'                             , 'real'      , 2), &
       var_info_type('zz'                              , 'real'      , 2), &
       var_info_type('mminlu'                          , 'character' , 0), &
       var_info_type('isice_lu'                        , 'integer'   , 0), &
       var_info_type('iswater_lu'                      , 'integer'   , 0), &
       var_info_type('shdmin'                          , 'real'      , 1), &
       var_info_type('shdmax'                          , 'real'      , 1), &
       var_info_type('snoalb'                          , 'real'      , 1), &
       var_info_type('greenfrac'                       , 'real'      , 2), &
       var_info_type('albedo12m'                       , 'real'      , 2), &
       var_info_type('landusef'                        , 'real'      , 2), &
       var_info_type('soilf'                           , 'real'      , 2), &
       var_info_type('lai12m'                          , 'real'      , 2), &
       var_info_type('soilcl1'                         , 'real'      , 1), &
       var_info_type('soilcl2'                         , 'real'      , 1), &
       var_info_type('soilcl3'                         , 'real'      , 1), &
       var_info_type('soilcl4'                         , 'real'      , 1), &
       var_info_type('var2d'                           , 'real'      , 1), &
       var_info_type('con'                             , 'real'      , 1), &
       var_info_type('oa1'                             , 'real'      , 1), &
       var_info_type('oa2'                             , 'real'      , 1), &
       var_info_type('oa3'                             , 'real'      , 1), &
       var_info_type('oa4'                             , 'real'      , 1), &
       var_info_type('ol1'                             , 'real'      , 1), &
       var_info_type('ol2'                             , 'real'      , 1), &
       var_info_type('ol3'                             , 'real'      , 1), &
       var_info_type('ol4'                             , 'real'      , 1)  &
       ]

  !> #########################################################################################
  !> This list corresponds to the "input" stream in MPAS registry.
  !> It consists of variables that are members of the "diag" and "state" structure.
  !> Only variables that are specific to the "input" stream are included.
  !> #########################################################################################
  type(var_info_type), parameter :: input_var_info_list(*) = [ &
       var_info_type('Time'                            , 'real'      , 0), &
       var_info_type('initial_time'                    , 'character' , 0), &
       var_info_type('relhum'                          , 'real'      , 2), &
       var_info_type('rho'                             , 'real'      , 2), &
       var_info_type('rho_base'                        , 'real'      , 2), &
       var_info_type('scalars'                         , 'real'      , 3), &
       var_info_type('surface_pressure'                , 'real'      , 1), &
       var_info_type('theta'                           , 'real'      , 2), &
       var_info_type('theta_base'                      , 'real'      , 2), &
       var_info_type('u'                               , 'real'      , 2), &
       var_info_type('w'                               , 'real'      , 2), &
       var_info_type('xtime'                           , 'character' , 0)  &
       ]

  !> #########################################################################################
  !> This list corresponds to the "ugwp_oro_data_in" stream in MPAS registry.
  !> It consists of variables that are members of the "sfc_input" structure.
  !> #########################################################################################
  type(var_info_type), parameter :: ugwp_oro_data_var_info_list(*) = [ &
       var_info_type('var2dls'                         , 'real'      , 1), &
       var_info_type('conls'                           , 'real'      , 1), &
       var_info_type('oa1ls'                           , 'real'      , 1), &
       var_info_type('oa2ls'                           , 'real'      , 1), &
       var_info_type('oa3ls'                           , 'real'      , 1), &
       var_info_type('oa4ls'                           , 'real'      , 1), &
       var_info_type('ol1ls'                           , 'real'      , 1), &
       var_info_type('ol2ls'                           , 'real'      , 1), &
       var_info_type('ol3ls'                           , 'real'      , 1), &
       var_info_type('ol4ls'                           , 'real'      , 1), &
       var_info_type('var2dss'                         , 'real'      , 1), &
       var_info_type('conss'                           , 'real'      , 1), &
       var_info_type('oa1ss'                           , 'real'      , 1), &
       var_info_type('oa2ss'                           , 'real'      , 1), &
       var_info_type('oa3ss'                           , 'real'      , 1), &
       var_info_type('oa4ss'                           , 'real'      , 1), &
       var_info_type('ol1ss'                           , 'real'      , 1), &
       var_info_type('ol2ss'                           , 'real'      , 1), &
       var_info_type('ol3ss'                           , 'real'      , 1), &
       var_info_type('ol4ss'                           , 'real'      , 1)  &
       ]

  !> #########################################################################################
  !> This list corresponds to the "sfc_input" stream in MPAS registry.
  !> It consists of variables that are members of the "sfc_input" structure.
  !> Only variables needed to initialize the CCPP physics surface schemes are included.
  !> #########################################################################################
  type(var_info_type), parameter :: sfc_input_var_info_list(*) = [ &
       var_info_type('isltyp'                          , 'integer'   , 1), &
       var_info_type('ivgtyp'                          , 'integer'   , 1), &
       var_info_type('sfc_albbck'                      , 'real'      , 1), &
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
       var_info_type('dzs'                             , 'real'      , 2), &
       var_info_type('zs'                              , 'real'      , 2), &
       var_info_type('sh2o'                            , 'real'      , 2), &
       var_info_type('smois'                           , 'real'      , 2), &
       var_info_type('tslb'                            , 'real'      , 2), &
       var_info_type('ter'                             , 'real'      , 1), &
       var_info_type('landmask'                        , 'integer'   , 1), &
       var_info_type('canwat'                          , 'real'      , 1)  &
       ]
contains
  !> #########################################################################################
  !> Procedure to open MPAS GWD data file
  !>
  !> #########################################################################################
  subroutine ufs_mpas_open_oro(ierr)
    use module_mpas_config,  only : oro_filename, pioid_oro, pio_subsystem_oro, pio_iotype
    use pio, only : pio_openfile, pio_nowrite
    integer, intent(out) :: ierr
    logical :: file_exists

    ! Open MPAS orography GWD file.
    ierr = 0
    INQUIRE(FILE=oro_filename, EXIST=file_exists)
    if (file_exists) then
       ierr = pio_openfile(pio_subsystem_oro, pioid_oro, pio_iotype, oro_filename, pio_nowrite)
    else
       ierr = -1
    end if
  end subroutine ufs_mpas_open_oro

  !> #########################################################################################
  !> Procedure to open MPAS IC file
  !>
  !> #########################################################################################
  subroutine ufs_mpas_open_init(ierr)
    use module_mpas_config,  only : ic_filename, pioid_ic, pio_subsystem_ic, pio_iotype
    use pio, only : pio_openfile, pio_nowrite
    integer, intent(out) :: ierr
    logical :: file_exists

    ! Open MPAS Initial Condition file
    ierr = 0
    INQUIRE(FILE=ic_filename, EXIST=file_exists)
    if (file_exists) then
       ierr = pio_openfile(pio_subsystem_ic, pioid_ic, pio_iotype, ic_filename, pio_nowrite)
    else
       ierr = -1
    end if
  end subroutine ufs_mpas_open_init

  !> #########################################################################################
  !> Procedure to open MPAS invariant (static) file, for a warm start only.
  !> A cold start reads the mesh and the static fields from the IC file (init.nc).
  !> #########################################################################################
  subroutine ufs_mpas_open_invariant(ierr)
    use module_mpas_config,  only : invariant_filename, pioid_invariant, pio_subsystem_ic, pio_iotype
    use pio, only : pio_openfile, pio_nowrite
    integer, intent(out) :: ierr
    logical :: file_exists

    ierr = 0
    INQUIRE(FILE=invariant_filename, EXIST=file_exists)
    if (file_exists) then
       ierr = pio_openfile(pio_subsystem_ic, pioid_invariant, pio_iotype, invariant_filename, pio_nowrite)
    else
       ierr = -1
    end if
  end subroutine ufs_mpas_open_invariant

end module ufs_mpas_io_cold
