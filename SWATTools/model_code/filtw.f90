module swat_filtw_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, control_data, indices_data, nitrogen_data, pesticide_data, &
    & phosphorus_data, sediment_data, topology_data
  implicit none
  private
  public :: filtw
contains

  subroutine filtw
    !> @brief This subroutine calculates the reduction of pollutants in surface runoff
    !!
    !! @details
    !! Due to an edge of field filter or buffer strip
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
    !! @param[in] topology_data%hru_dafr(:)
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
    !! @param[in,out] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in] sediment_data%trapeff(:)
    !!     filter strip trapping efficiency (used for everything but bacteria)
    !! @par Local definitions
    !! - j: HRU number
    !! - k: counter
    !!


    ! Local variables
    integer(int64) :: j, k

    j = indices_data%ihru

    ! Compute filter strip reduction
    bacteria_data%bactrop = bacteria_data%bactrop * bacteria_data%fsred(j)
    bacteria_data%bactrolp = bacteria_data%bactrolp * bacteria_data%fsred(j)
    bacteria_data%bactsedp = bacteria_data%bactsedp * bacteria_data%fsred(j)
    bacteria_data%bactsedlp = bacteria_data%bactsedlp * bacteria_data%fsred(j)
    nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * (1. - sediment_data%trapeff(j))
    nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * (1. - sediment_data%trapeff(j))
    phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * (1. - sediment_data%trapeff(j))
    phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) * (1. - sediment_data%trapeff(j))
    phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) * (1. - sediment_data%trapeff(j))
    phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) * (1. - sediment_data%trapeff(j))
    sediment_data%sedyld(j) = sediment_data%sedyld(j) * (1. - sediment_data%trapeff(j))
    sediment_data%sanyld(j) = sediment_data%sanyld(j) * (1. - sediment_data%trapeff(j))
    sediment_data%silyld(j) = sediment_data%silyld(j) * (1. - sediment_data%trapeff(j))
    sediment_data%clayld(j) = sediment_data%clayld(j) * (1. - sediment_data%trapeff(j))
    sediment_data%sagyld(j) = sediment_data%sagyld(j) * (1. - sediment_data%trapeff(j))
    sediment_data%lagyld(j) = sediment_data%lagyld(j) * (1. - sediment_data%trapeff(j))
    if (pesticide_data%hrupest(j) == 1) then
      do k = 1, topology_data%npmx
        pesticide_data%pst_surq(k, j) = pesticide_data%pst_surq(k, j) * (1. - sediment_data%trapeff(j))
        pesticide_data%pst_sed(k, j) = pesticide_data%pst_sed(k, j) * (1. - sediment_data%trapeff(j))
      end do
    end if

    ! Summary calculations
    if (indices_data%curyr > control_data%nyskip) then
      bacteria_data%sbactrop = bacteria_data%sbactrop + bacteria_data%bactrop * topology_data%hru_dafr(j)
      bacteria_data%sbactrolp = bacteria_data%sbactrolp + bacteria_data%bactrolp * topology_data%hru_dafr(j)
      bacteria_data%sbactsedp = bacteria_data%sbactsedp + bacteria_data%bactsedp * topology_data%hru_dafr(j)
      bacteria_data%sbactsedlp = bacteria_data%sbactsedlp + bacteria_data%bactsedlp * topology_data%hru_dafr(j)
    end if

    return
  end subroutine filtw
end module swat_filtw_kernel
