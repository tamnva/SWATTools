module swat_sumhyd_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: hydrology_data, topology_data
  implicit none
  private
  public :: sumhyd
contains

  subroutine sumhyd

    !> @brief Routine purpose.
    !!
    !! @param[in] hydrology_data%shyd(1,:)
    !!     water (units: m^3 H2O)
    !! @param[in] hydrology_data%shyd(2,:)
    !!     sediment or suspended solid load (units: metric tons)
    !! @param[in] hydrology_data%shyd(3,:)
    !!     organic nitrogen (units: kg N)
    !! @par Local definitions
    !! - idum: counter
    !!

    ! Local variables
    integer(int64) :: ivar

    do ivar = 1, 6
      hydrology_data%shyd(ivar, topology_data%ihout) = hydrology_data%shyd(ivar, topology_data%ihout) + hydrology_data%varoute(ivar+1, topology_data%ihout)
    end do
    hydrology_data%shyd(7, topology_data%ihout) = hydrology_data%shyd(7, topology_data%ihout) + hydrology_data%varoute(11, topology_data%ihout)
    hydrology_data%shyd(8, topology_data%ihout) = hydrology_data%shyd(8, topology_data%ihout) + hydrology_data%varoute(12, topology_data%ihout)

    return
  end subroutine sumhyd
end module swat_sumhyd_kernel
