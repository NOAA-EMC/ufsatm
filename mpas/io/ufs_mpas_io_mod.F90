module ufs_mpas_io_mod
  use mpas_derived_types, only : core_type, domain_type, mpas_Clock_type
  implicit none
  type(core_type),       pointer :: corelist   => null()
  type(domain_type),     pointer :: domain_ptr => null()
  type(mpas_Clock_type), pointer :: clock      => null()
  type :: var_info_type
     character(64) :: name = ''
     character(10) :: type = ''
     integer :: rank = 0
  end type var_info_type
end module ufs_mpas_io_mod
