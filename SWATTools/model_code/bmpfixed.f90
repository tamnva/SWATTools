module swat_bmpfixed_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: bacteria_data, conservation_data, indices_data, nitrogen_data, phosphorus_data, &
    & sediment_data
  implicit none
  private
  public :: bmpfixed
contains

  subroutine bmpfixed

    !> @brief This subroutine applies fixed removal eff. from the .ops to upland loads
    !!
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] conservation_data%bmp_sed(:)
    !!     Sediment removal by BMP (units: %)
    !! @param[in] conservation_data%bmp_pp(:)
    !!     Particulate P removal by BMP (units: %)
    !! @param[in] conservation_data%bmp_sp(:)
    !!     Soluble P removal by BMP (units: %)
    !! @param[in] conservation_data%bmp_pn(:)
    !!     Particulate N removal by BMP (units: %)
    !! @param[in] conservation_data%bmp_sn(:)
    !!     Soluble N removal by BMP (units: %)
    !! @param[in] conservation_data%bmp_bac(:)
    !!     Bacteria removal by BMP (units: %)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion (units: metric tons)
    !! @param[in,out] phosphorus_data%minpgw(:)
    !!     soluble P loading to reach in groundwater (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] phosphorus_data%surqsolp(:)
    !!     amount of soluble phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @param[in,out] nitrogen_data%latno3(:)
    !!     amount of NO3-N in lateral flow in HRU for (units: kg N/ha)
    !! @param[in,out] nitrogen_data%surqno3(:)
    !!     amount of NO3-N in surface runoff in HRU for the day (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff (units: kg N/ha)
    !! @param[in,out] nitrogen_data%no3gw(:)
    !!     nitrate loading to reach in groundwater in HRU for the day (units: kg N/ha)
    !! @param[in,out] bacteria_data%bactrolp
    !!     less persistent bacteria transported to main channel with surface runoff (units: #
    !!     cfu/m^2)
    !! @param[in,out] bacteria_data%bactrop
    !!     persistent bacteria transported to main channel with surface runoff (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactsedlp
    !!     less persistent bacteria transported with sediment in surface runoff (units: # cfu/m^2)
    !! @param[in,out] bacteria_data%bactsedp
    !!     persistent bacteria transported with sediment in surface runoff (units: # cfu/m^2)
    !!

    ! Local variables
    integer(int64) :: j

    ! Set variables
    j = indices_data%ihru

    ! Subtract reductions from sediment, nutrients, bacteria, NOT SURFACE RUNOFF to protect water balance
    ! Sediment
    sediment_data%sedyld(j) = sediment_data%sedyld(j) * conservation_data%bmp_sed(j)

    ! Phosphorus
    ! Particulate
    phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) * conservation_data%bmp_pp(j)
    phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) * conservation_data%bmp_pp(j)
    phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * conservation_data%bmp_pp(j)
    ! Soluble
    phosphorus_data%surqsolp(j) = phosphorus_data%surqsolp(j) * conservation_data%bmp_sp(j)
    phosphorus_data%minpgw(j)= phosphorus_data%minpgw(j) * conservation_data%bmp_sps(j)

    ! Nitrogen
    ! Particulate
    nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * conservation_data%bmp_pn(j)
    ! Soluble
    nitrogen_data%surqno3(j) = nitrogen_data%surqno3(j) * conservation_data%bmp_sn(j)
    nitrogen_data%latno3(j) = nitrogen_data%latno3(j) * conservation_data%bmp_sns(j)
    nitrogen_data%no3gw(j) = nitrogen_data%no3gw(j) * conservation_data%bmp_sns(j)

    ! Bacteria
    bacteria_data%bactrop = bacteria_data%bactrop * conservation_data%bmp_bac(j)
    bacteria_data%bactrolp = bacteria_data%bactrolp * conservation_data%bmp_bac(j)
    bacteria_data%bactsedp = bacteria_data%bactsedp * conservation_data%bmp_bac(j)
    bacteria_data%bactsedlp = bacteria_data%bactsedlp * conservation_data%bmp_bac(j)

    return
  end subroutine bmpfixed
end module swat_bmpfixed_kernel
