! #########################################################################################
!
! MPAS configuration information
!
! #########################################################################################
module module_mpas_config
  use MPAS_typedefs, only: r8 => kind_dbl_prec, r4 => kind_sngl_prec
  use physcons, only: pi => con_pi
  use mpi_f08
  use pio, only : iosystem_desc_t, file_desc_t, io_desc_t
  use esmf
  use mpas_derived_types,  only : MPAS_Time_Type

  implicit none

  !> Atmosphere time step in seconds
  integer                  :: dt_atmos

  !> Number of MPAS dycore calls per ATMosphere time step.
  integer                  :: n_atmos

  !> MPI communicator for the forecast grid component
  type(MPI_Comm)           :: fcst_mpi_comm

  !> Total number of mpi tasks for the forecast grid components
  integer                  :: fcst_ntasks

  !> The first integration step
  integer                  :: first_kdt

  !> ID number for the coupled grids
  integer                  :: cpl_grid_id

  !> Flag to decide if model writes out coupled diagnostic fields
  logical                  :: cplprint_flag = .false.

  !> Flag to decide if write grid components is used
  logical                  :: quilting = .false.

  !> Flag to decide if write grid component writes out restart files
  logical                  :: quilting_restart = .false.

  !> Output frequency if this array has only two elements and the value of
  !! the second eletment is -1. Otherwise, it is the specific output forecast
  !! hours
  real,dimension(:),allocatable :: output_fh

  !> Restart frequency
  real,dimension(:),allocatable :: restart_fh

  !>
  integer :: out_file_index     = 1
  integer :: restart_file_index = 1
  integer :: mpasout_file_index = 1
  type (MPAS_Time_Type), allocatable :: mpas_output_times(:)
  type (MPAS_Time_Type), allocatable :: mpas_restart_times(:)
  type (MPAS_Time_Type), allocatable :: mpas_mpasout_times(:)

  !> Calendar type
  character(17)            :: calendar='                 '

  !> MPAS Initial Condition file (via UFSATM NML)
  character(len=256) :: ic_filename=""

  !> MPAS invariant (static) file (via UFSATM NML), for a warm start only. It provides the mesh
  !> and the static fields, which an mpasout file does not have. It must be set, and differ from
  !> ic_filename. A cold start ignores it and reads everything from ic_filename (init.nc).
  character(len=256) :: invariant_filename=""

  !> Warm start (cycling) from an mpasout (da_state) file given as ic_filename (via UFSATM NML)
  logical            :: warm_start = .false.

  !> Restart (continue a forecast) from the restart files written at restart_fh (via UFSATM
  !> NML): the dynamics (restart.<t>.nc) and the CCPP physics (restart_phys.<t>.nc). The
  !> model clock must start at the restart time (fhrot in model_configure).
  logical            :: restart_run = .false.
  character(len=256) :: restart_filename = "restart.nc"
  character(len=256) :: restart_phys_filename = "restart_phys.nc"

  !> MPAS Lateral Boundary Condition file(s) (via UFSATM NML)
  integer, parameter :: max_lbc_files = 1000
  character(len=256) :: lbc_filename(max_lbc_files) = ""
  character(len=256), allocatable :: lbc_filenames(:)
  logical :: lbc_file_is_open = .false.
  !> LBC record keeping
  integer :: lbc_file_index  = 0
  integer :: lbc_file_nrec   = 0
  integer :: lbc_file_record = 0

  !> MPAS GWD file
  character(len=256) :: oro_filename="none"

  !> MPAS stream_list files (i.e. runtime contol over which fields to write)
  character(len=256) :: stream_list_history=""
  character(len=256) :: stream_list_restart=""
  character(len=256) :: stream_list_diag=""
  character(len=256) :: stream_list_mpasout=""
  integer :: stream_list_history_funit
  integer :: stream_list_restart_funit
  integer :: stream_list_diag_funit
  integer :: stream_list_mpasout_funit
  integer, allocatable :: stream_list_history_indices(:)
  integer, allocatable :: stream_list_restart_indices(:)
  integer, allocatable :: stream_list_diag_indices(:)
  integer, allocatable :: stream_list_mpasout_indices(:)
  
  !> MPAS tracer file (via UFSATM NML)
  character(len=256) :: tracer_filename="tracer_table"
  integer :: tracer_funit

  !> UFSATM namelist filename
  character(len=256) :: nml_filename = "input.nml"
  integer :: nml_funit
  character(len=256) :: mpas_errfilename = "mpas_err.log"
  integer :: mpas_errfile_funit
  character(len=256) :: mpas_logfilename = "mpas_out.log"
  integer :: mpas_logfile_funit
  !>
  character(len=256) :: mpas_landuse_file = "LANDUSE.TBL"
  integer :: mpas_land_funit
  !>
  character(len=256) :: constituents_file = "constituents.xml"

  !> PIO
  type(iosystem_desc_t), pointer :: pio_subsystem_ic
  type(iosystem_desc_t), pointer :: pio_subsystem_lbc
  type(iosystem_desc_t), pointer :: pio_subsystem_oro
  type(iosystem_desc_t), pointer :: pio_subsystem_output
  type(iosystem_desc_t), pointer :: pio_subsystem_restart
  type(file_desc_t), target :: pioid_ic
  type(file_desc_t), target :: pioid_invariant
  type(file_desc_t), target :: pioid_lbc
  type(file_desc_t), target :: pioid_oro
  type(file_desc_t), target :: pioid_output
  type(file_desc_t), target :: pioid_restart
  type(io_desc_t) :: pio_iodesc
  integer :: pio_iotype
  integer :: pio_ioformat
  integer :: pio_stride
  integer :: pio_numiotasks
  integer :: pio_rearranger
  integer :: pio_root
  logical :: pio_subsystem_output_file_created = .false.
  integer :: pio_subsystem_output_record = 1
  integer, parameter :: TIMELEVEL_NOW = 1 ! current time
  integer, parameter :: TIMELEVEL_NEXT = 2 ! updated/next time

  !> MPAS Grid information
  real(r8), target, allocatable :: zref(:)
  real(r8), target, allocatable :: zref_edge(:)
  real(r8), target, allocatable :: pref(:)
  real(r8), target, allocatable :: pref_edge(:)

  !> sphere_radius is a global attribute in the MPAS initial file.  It is needed to
  !> normalize the cell areas to a unit sphere.
  real(r8) :: sphere_radius

  integer :: maxNCells     ! maximum number of cells for any task (nCellsSolve <= maxNCells)
  integer :: maxEdges      ! maximum number of edges per cell
  integer :: nVertLevels   ! number of vertical layers (midpoints)

  integer, pointer :: &
       nCells,          & ! number of cells in task
       nCellsSolve,     & ! number of cells that a task solves
       nEdgesSolve,     & ! number of edges (velocity) that a task solves
       nVerticesSolve,  & ! number of vertices (vorticity) that a task solves
       nVertLevelsSolve

  real(r4), pointer :: latCell(:), lonCell(:)

  !> Global gridded data
  integer :: nCellsGlobal     ! global number of cells/columns
  integer :: nEdgesGlobal     ! global number of edges
  integer :: nVerticesGlobal  ! global number of vertices

  !> GridCell Longitue/Latitue/Area
  real(r4), allocatable :: latCellGlobal(:)
  real(r4), allocatable :: lonCellGlobal(:)
  real(r4), allocatable :: areaCellGlobal(:)

end module module_mpas_config
