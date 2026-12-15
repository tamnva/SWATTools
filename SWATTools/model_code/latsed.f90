module swat_latsed_kernel
use, intrinsic :: iso_fortran_env, only: int64
  use parm, only: conservation_data, indices_data, nitrogen_data, phosphorus_data, sediment_data, &
    & topology_data, water_flux_data
  implicit none
  private
  public :: latsed
contains

  subroutine latsed

    !> @brief This subroutine calculates the sediment load contributed in lateral flow
    !!
    !! @param[in] topology_data%hru_km(:)
    !!     area of HRU in square kilometers (units: km^2)
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] sediment_data%lat_sed(:)
    !!     sediment concentration in lateral flow (units: g/L)
    !! @param[in] water_flux_data%latq(:)
    !!     total lateral flow in soil profile for the day in HRU (units: mm H2O)
    !! @param[in,out] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @par Local definitions
    !! - j: HRU number
    !!


    ! Local variables
    integer(int64) :: j

    j = indices_data%ihru

    ! Update sediment yield for sediment in lateral flow
    sediment_data%sedyld(j) = sediment_data%sedyld(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * topology_data%hru_km(j) * sediment_data%lat_sed(j)
    sediment_data%sanyld(j) = sediment_data%sanyld(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * topology_data%hru_km(j) * sediment_data%lat_sed(j) * sediment_data%det_san(j)
    sediment_data%silyld(j) = sediment_data%silyld(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * topology_data%hru_km(j) * sediment_data%lat_sed(j) * sediment_data%det_sil(j)
    sediment_data%clayld(j) = sediment_data%clayld(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * topology_data%hru_km(j) * sediment_data%lat_sed(j) * sediment_data%det_cla(j)
    sediment_data%sagyld(j) = sediment_data%sagyld(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * topology_data%hru_km(j) * sediment_data%lat_sed(j) * sediment_data%det_sag(j)
    sediment_data%lagyld(j) = sediment_data%lagyld(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * topology_data%hru_km(j) * sediment_data%lat_sed(j) * sediment_data%det_lag(j)

    ! Organic n and p in the lateral flow     - by J.Jeong BREC 2011 revised 2014
    ! 1mm*mg/L*1000L/m3*kg/1000000mg*10m3/(ha-mm)=0.01kg/ha
    nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * nitrogen_data%lat_orgn(j) / 100.
    phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + &
      (water_flux_data%latq(j) + water_flux_data%gw_q(j)) * phosphorus_data%lat_orgp(j) / 100.

    ! Bmp adjustments
    sediment_data%sedyld(j) = sediment_data%sedyld(j) * conservation_data%bmp_seds(j)
    phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) * conservation_data%bmp_pps(j)
    nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * conservation_data%bmp_pns(j)

    if (sediment_data%sedyld(j) < 0.) sediment_data%sedyld(j) = 0.
    if (sediment_data%sanyld(j) < 0.) sediment_data%sanyld(j) = 0.0
    if (sediment_data%silyld(j) < 0.) sediment_data%silyld(j) = 0.0
    if (sediment_data%clayld(j) < 0.) sediment_data%clayld(j) = 0.0
    if (sediment_data%sagyld(j) < 0.) sediment_data%sagyld(j) = 0.0
    if (sediment_data%lagyld(j) < 0.) sediment_data%lagyld(j) = 0.0
    if (nitrogen_data%sedorgn(j) < 0.) nitrogen_data%sedorgn(j) = 0.0
    if (phosphorus_data%sedorgp(j) < 0.) phosphorus_data%sedorgp(j) = 0.0

    return
  end subroutine latsed
end module swat_latsed_kernel
