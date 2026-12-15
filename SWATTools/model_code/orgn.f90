module swat_orgn_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: conservation_data, indices_data, nitrogen_data, sediment_data, soil_data, &
    & topology_data
  implicit none
  private
  public :: orgn
contains

  subroutine orgn(iwave)

    !> @brief This subroutine calculates the amount of organic nitrogen removed in Surface runoff
    !!
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] sediment_data%enratio
    !!     enrichment ratio calculated for day in HRU
    !! @param[in] nitrogen_data%erorgn(:)
    !!     organic N enrichment ratio, if left blank the model will calculate for every event
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU iwave = subbasin # for subbasin
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in,out] nitrogen_data%sol_aorgn(:,:)
    !!     amount of nitrogen stored in the active organic (humic) nitrogen pool (units: kg N/ha)
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in,out] nitrogen_data%sol_fon(:,:)
    !!     amount of nitrogen stored in the fresh organic (residue) pool (units: kg N/ha)
    !! @param[in,out] nitrogen_data%sol_orgn(:,:)
    !!     amount of nitrogen stored in the stable organic N pool (units: kg N/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] soil_data%sub_bd(:)
    !!     bulk density in subbasin first soil layer (units: Mg/m^3)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] nitrogen_data%sub_orgn(:)
    !!     amount of nitrogen stored in all organic pools (units: kg N/ha)
    !! @param[out] nitrogen_data%sedorgn(:)
    !!     amount of organic nitrogen in surface runoff in HRU for the day (units: kg N/ha)
    !! @par Local definitions
    !! - conc: concentration of organic N in soil
    !! - er: enrichment ratio
    !! - j: HRU number
    !! - wt1: conversion factor (mg/kg => kg/ha)
    !! - xx: amount of organic N in first soil layer (units: kg N/ha)
    !!


    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    integer(int64) :: j
    real(real64) :: xx, wt1, er, conc

    j = indices_data%ihru

    xx = 0.
    wt1 = 0.  ! Conversion factor
    er = 0.  ! Enrichment ratio
    if (iwave <= 0) then
      ! HRU calculations
      xx = nitrogen_data%sol_orgn(1, j) + nitrogen_data%sol_aorgn(1, j) + nitrogen_data%sol_fon(1, j)
      wt1 = soil_data%sol_bd(1, j) * soil_data%sol_z(1, j) / 100.

      if (nitrogen_data%erorgn(j) > .001) then
        er = nitrogen_data%erorgn(j)
      else
        er = sediment_data%enratio
      end if

    else
      ! Subbasin calculations
      xx = nitrogen_data%sub_orgn(iwave)
      wt1 = soil_data%sub_bd(iwave) * soil_data%sol_z(1, j) / 100.
      er = sediment_data%enratio
    end if

    conc = xx * er / wt1

    if (iwave <= 0) then
      ! HRU calculations
      nitrogen_data%sedorgn(j) = .001 * conc * sediment_data%sedyld(j) / topology_data%hru_ha(j)
    else
      ! Subbasin calculations
      nitrogen_data%sedorgn(j) = .001 * conc * sediment_data%sedyld(j) / (topology_data%da_ha * topology_data%sub_fr(iwave))
    end if

    ! Bmp adjustment
    nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) * conservation_data%bmp_pn(j)

    ! Update soil nitrogen pools only for HRU calculations
    if (iwave <= 0 .and. xx > 1.e-6) then
      nitrogen_data%sol_aorgn(1, j) = nitrogen_data%sol_aorgn(1, j) - nitrogen_data%sedorgn(j) * &
        (nitrogen_data%sol_aorgn(1, j) / xx)
      nitrogen_data%sol_orgn(1, j) = nitrogen_data%sol_orgn(1, j) - nitrogen_data%sedorgn(j) * (nitrogen_data%sol_orgn(1, j) / xx)
      nitrogen_data%sol_fon(1, j) = nitrogen_data%sol_fon(1, j) - nitrogen_data%sedorgn(j) * (nitrogen_data%sol_fon(1, j) / xx)

      if (nitrogen_data%sol_aorgn(1, j) < 0.) then
        nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + nitrogen_data%sol_aorgn(1, j)
        nitrogen_data%sol_aorgn(1, j) = 0.
      end if

      if (nitrogen_data%sol_orgn(1, j) < 0.) then
        nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + nitrogen_data%sol_orgn(1, j)
        nitrogen_data%sol_orgn(1, j) = 0.
      end if

      if (nitrogen_data%sol_fon(1, j) < 0.) then
        nitrogen_data%sedorgn(j) = nitrogen_data%sedorgn(j) + nitrogen_data%sol_fon(1, j)
        nitrogen_data%sol_fon(1, j) = 0.
      end if
    end if

    return
  end subroutine orgn
end module swat_orgn_kernel
