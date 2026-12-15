module swat_buffer_kernel
use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, indices_data, nitrogen_data
  implicit none
  private
  public :: buffer
contains

  subroutine buffer

    !> @brief This subroutine calculates the reduction of nitrates through a riparian
    !!
    !! @details
    !! Buffer system - developed for Sushama at NC State
    !! @param[in,out] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in,out] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: #
    !!     colonies/ha)
    !! @param[in,out] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: #
    !!     colonies/ha)
    !! @param[in,out] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # colonies/ha)
    !! @param[in] indices_data%curyr
    !!     current year of simulation
    !! @param[in] bacteria_data%fsred(:)
    !!     reduction in bacteria loading from filter strip
    !! @param[in] topology_data%hru_fr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] pesticide_data%hrupest(:)
    !!     pesticide use flag: 0: no pesticides used in HRU 1: pesticides used in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%npmx
    !!     number of different pesticides used in the simulation
    !! @param[in] control_data%nyskip
    !!     number of years to skip output summarization and printing
    !! @param[in,out] pesticide_data%pst_sed(:,:)
    !!     pesticide loading from HRU sorbed onto sediment (units: kg/ha)
    !! @param[in,out] pesticide_data%pst_surq(:,:)
    !!     amount of pesticide type lost in surface runoff on current day in HRU (units: kg/ha)
    !! @param[in,out] bacteria_data%sbactrolp
    !!     average annual number of less persistent bacteria transported to main channel with
    !!     surface runoff in solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%sbactrop
    !!     average annual number of persistent bacteria transported to main channel with surface
    !!     runoff in solution (units: # colonies/ha)
    !! @param[in,out] bacteria_data%sbactsedlp
    !!     average annual number of less persistent bacteria transported with sediment in surface
    !!     runoff (units: # colonies/ha)
    !! @param[in,out] bacteria_data%sbactsedp
    !!     average annual number of persistent bacteria transported with sediment in surface runoff
    !!     (units: # colonies/ha)
    !! @param[in,out] phosphorus_data%sedminpa
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sedminps
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sedorgn
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sedorgp
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] sediment_data%sedyld
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in,out] nitrogen_data%surqno3
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%surqsolp
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] sediment_data%trapeff(:)
    !!     filter strip trapping efficiency (used for everything but bacteria)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter
    !!

    ! Local variables
    real(real64) :: reduc

    integer(int64) :: j

    j = indices_data%ihru

    ! Compute nitrate reduction as a function of distance to stream
    reduc = 2.1661 * conservation_data%filterw(j) - 5.1302
    if (reduc < 0.) reduc = 0.
    nitrogen_data%latno3(j) = nitrogen_data%latno3(j) * (1. - reduc / 100.)
    nitrogen_data%no3gw(j) = nitrogen_data%no3gw(j) * (1. - reduc / 100.)

    return
  end subroutine buffer
end module swat_buffer_kernel
