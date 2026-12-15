module swat_h2omgt_init_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: hydrology_data, management_data, soil_data, topology_data
  implicit none
  private
  public :: h2omgt_init
contains

  subroutine h2omgt_init

    !> @brief This subroutine initializes variables related to water management
    !!
    !! @details
    !! (irrigation, consumptive water use, etc.)
    !! @param[in,out] management_data%divmax(:)
    !!     maximum daily irrigation diversion from the 10**4 m H2O|reach (when IRR=3): when value is
    !!     positive, the units are mm H2O; when the value is negative, the units are (10**4 m H2O)
    !!     (units: mm H2O or)
    !! @param[in] topology_data%hru_fr(:)
    !!     fraction of subbasin area contained in HRU (units: km2/km2)
    !! @param[in] topology_data%nhru
    !!     number of HRUs in watershed
    !! @param[in] soil_data%sol_sumfc(:)
    !!     amount of water held in soil profile at field capacity (units: mm H2O)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of total watershed area contained in subbasin (units: km2/km2)
    !! @param[in,out] hydrology_data%wudeep(:,:)
    !!     average daily water removal from the deep aquifer for the month (units: 10^4 m^3/day)
    !! @param[in,out] hydrology_data%wupnd(:,:)
    !!     average daily water removal from the pond for the month (units: 10^4 m^3/day)
    !! @param[in,out] hydrology_data%wushal(:,:)
    !!     average daily water removal from the shallow aquifer for the month (units: 10^4 m^3/day)
    !! @par Local definitions
    !! - j: counter
    !! - mon: counter
    !!


    ! Local variables
    integer(int64) :: j, mon

    ! Partition subbasin consumptive water use between HRUs within subbasin
    do j = 1, topology_data%nhru
      do mon = 1, 12
        hydrology_data%wupnd(mon, j) = hydrology_data%wupnd(mon, j) * topology_data%hru_fr(j)
        hydrology_data%wushal(mon, j) = hydrology_data%wushal(mon, j) * topology_data%hru_fr(j)
        hydrology_data%wudeep(mon, j) = hydrology_data%wudeep(mon, j) * topology_data%hru_fr(j)
      end do
    end do

    ! Initialize maximum irrigation diversion if user did not enter
    do j = 1, topology_data%nhru
      if (management_data%divmax(j) < 1.e-6 .and. management_data%divmax(j) > -1.e-6) then
        management_data%divmax(j) = soil_data%sol_sumfc(j)
      end if
    end do

    return
  end subroutine h2omgt_init
end module swat_h2omgt_init_kernel
