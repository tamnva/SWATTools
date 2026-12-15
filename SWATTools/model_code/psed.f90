module swat_psed_kernel
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use parm, only: carbon_data, indices_data, phosphorus_data, sediment_data, soil_data, &
    & topology_data
  implicit none
  private
  public :: psed
contains

  subroutine psed(iwave)

    !> @brief This subroutine calculates the amount of organic and mineral phosphorus
    !!
    !! @details
    !! Attached to sediment in surface runoff
    !! @param[in] topology_data%da_ha
    !!     area of watershed in hectares (units: ha)
    !! @param[in] sediment_data%enratio
    !!     enrichment ratio calculated for day in HRU
    !! @param[in] phosphorus_data%erorgp(:)
    !!     organic P enrichment ratio, if left blank the model will calculate for every event
    !! @param[in] topology_data%hru_dafr(:)
    !!     fraction of watershed area in HRU
    !! @param[in] indices_data%ihru
    !!     HRU number
    !! @param[in] topology_data%inum1
    !!     subbasin number
    !! @param[in] iwave
    !!     flag to differentiate calculation of HRU and subbasin sediment calculation iwave = 0 for
    !!     HRU iwave = subbasin # for subbasin
    !! @param[in] sediment_data%sedyld(:)
    !!     daily soil loss caused by water erosion in HRU (units: metric tons)
    !! @param[in,out] phosphorus_data%sol_actp(:,:)
    !!     amount of phosphorus stored in the active mineral phosphorus pool (units: kg P/ha)
    !! @param[in] soil_data%sol_bd(:,:)
    !!     bulk density of the soil (units: Mg/m**3)
    !! @param[in,out] phosphorus_data%sol_fop(:,:)
    !!     amount of phosphorus stored in the fresh organic (residue) pool (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sol_orgp(:,:)
    !!     amount of phosphorus stored in the organic P pool (units: kg P/ha)
    !! @param[in,out] phosphorus_data%sol_stap(:,:)
    !!     amount of phosphorus in the soil layer stored in the stable mineral phosphorus pool
    !!     (units: kg P/ha)
    !! @param[in] soil_data%sol_z(:,:)
    !!     depth to bottom of soil layer (units: mm)
    !! @param[in] topology_data%sub_fr(:)
    !!     fraction of watershed area in subbasin
    !! @param[in] phosphorus_data%sub_orgp(:)
    !!     amount of phosphorus stored in all organic pools (units: kg P/ha)
    !! @param[in] phosphorus_data%sub_minpa(:)
    !!     amount of phosphorus stored in active mineral pools sorbed to sediment (units: kg P/ha)
    !! @param[in] phosphorus_data%sub_minps(:)
    !!     amount of phosphorus stored in stable mineral pools sorbed to sediment (units: kg P/ha)
    !! @param[out] phosphorus_data%sedminpa(:)
    !!     amount of active mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[out] phosphorus_data%sedminps(:)
    !!     amount of stable mineral phosphorus sorbed to sediment in surface runoff in HRU for day
    !!     (units: kg P/ha)
    !! @param[out] phosphorus_data%sedorgp(:)
    !!     amount of organic phosphorus in surface runoff in HRU for the day (units: kg P/ha)
    !! @par Local definitions
    !! - conc: concentration of P in soil
    !! - er: enrichment ratio
    !! - j: HRU number
    !! - porgg: total amount of P in organic pools prior to sediment removal (units: kg P/ha)
    !! - psedd: total amount of P in mineral sediment pools prior to sediment removal (units: kg
    !! - psedd: P/ha)
    !! - sedp: total amount of P removed in sediment erosion (units: kg P/ha)
    !! - sb: subbasin number
    !! - wt1: conversion factor (mg/kg => kg/ha)
    !! - xx: amount of phosphorus attached to sediment in soil (units: kg P/ha)
    !! - xxa: fraction of active mineral phosphorus in soil (units: kg P/ha)
    !! - xxo: fraction of organic phosphorus in soil (units: kg P/ha)
    !! - xxs: fraction of stable mineral phosphorus in soil (units: kg P/ha)
    !!


    ! Input variables
    integer(int64), intent (in) :: iwave

    ! Local variables
    integer(int64) :: j, sb
    real(real64) :: xx, wt1, er, conc, xxo, sedp, psedd, porgg, xxa, xxs

    j = indices_data%ihru

    sb = topology_data%inum1

    xx = 0.
    xxo = 0.
    xxa = 0.
    xxs = 0.
    if (iwave <= 0) then
      ! HRU sediment calculations
      xx = phosphorus_data%sol_orgp(1, j) + phosphorus_data%sol_fop(1, j) + carbon_data%sol_mp(1, j) + &
        phosphorus_data%sol_actp(1, j) + phosphorus_data%sol_stap(1, j)
      if (xx > 1.e-3) then
        xxo = (phosphorus_data%sol_orgp(1, j) + phosphorus_data%sol_fop(1, j)+ carbon_data%sol_mp(1, j)) / xx
        xxa = phosphorus_data%sol_actp(1, j) / xx
        xxs = phosphorus_data%sol_stap(1, j) / xx
      end if
      ! Sum for subbasin sediment calculations
      phosphorus_data%sub_orgp(sb) = phosphorus_data%sub_orgp(sb) + (phosphorus_data%sol_orgp(1, j) + phosphorus_data%sol_fop(1, j) &
        + carbon_data%sol_mp(1, j)) * topology_data%hru_dafr(j)
      phosphorus_data%sub_minpa(sb) = phosphorus_data%sub_minpa(sb) + phosphorus_data%sol_actp(1, j) * topology_data%hru_fr(j)
      phosphorus_data%sub_minps(sb) = phosphorus_data%sub_minps(sb) + phosphorus_data%sol_stap(1, j) * topology_data%hru_fr(j)
    else
      ! Subbasin sediment calculations
      xx = phosphorus_data%sub_orgp(iwave) + phosphorus_data%sub_minpa(iwave) + phosphorus_data%sub_minps(iwave)
      if (xx > 1.e-3) then
        ! Notice no soil_fop or soil_mp calculations here Armen March 2009
        xxo = phosphorus_data%sub_orgp(iwave) / xx
        xxa = phosphorus_data%sub_minpa(iwave) / xx
        xxs = phosphorus_data%sub_minps(iwave) / xx
      end if
    end if

    wt1 = 0.
    if (iwave <= 0) then
      ! HRU sediment calculations
      wt1 = soil_data%sol_bd(1, j) * soil_data%sol_z(1, j) / 100.
    else
      ! Subbasin sediment calculations
      wt1 = soil_data%sub_bd(iwave) * soil_data%sol_z(1, j) / 100.
    end if

    er = 0.
    if (iwave <= 0) then
      ! HRU sediment calculations
      if (phosphorus_data%erorgp(j) > .001) then
        er = phosphorus_data%erorgp(j)
      else
        er = sediment_data%enratio
      end if
    else
      ! Subbasin sediment calculations
      er = sediment_data%enratio
    end if

    conc = xx * er / wt1

    sedp = 0.
    if (iwave <= 0) then
      ! HRU sediment calculations
      sedp = .001 * conc * sediment_data%sedyld(j) / topology_data%hru_ha(j)
      phosphorus_data%sedorgp(j) = sedp * xxo
      phosphorus_data%sedminpa(j) = sedp * xxa
      phosphorus_data%sedminps(j) = sedp * xxs
    else
      ! Subbasin sediment calculations
      sedp = .001 * conc * sediment_data%sedyld(j) / (topology_data%da_ha * topology_data%sub_fr(iwave))
      phosphorus_data%sedorgp(j) = sedp * xxo
      phosphorus_data%sedminpa(j) = sedp * xxa
      phosphorus_data%sedminps(j) = sedp * xxs
    end if

    ! Modify phosphorus pools only for HRU calculations
    if (iwave <= 0) then
      psedd = 0.
      porgg = 0.
      psedd = phosphorus_data%sol_actp(1, j) + phosphorus_data%sol_stap(1, j)
      porgg = phosphorus_data%sol_orgp(1, j) + phosphorus_data%sol_fop(1, j)
      if (porgg > 1.e-3) then
        phosphorus_data%sol_orgp(1, j) = phosphorus_data%sol_orgp(1, j) - phosphorus_data%sedorgp(j) * (phosphorus_data%sol_orgp(1, j) / &
          porgg)
        phosphorus_data%sol_fop(1, j) = phosphorus_data%sol_fop(1, j) - phosphorus_data%sedorgp(j) * (phosphorus_data%sol_fop(1, j) / &
          porgg)
        carbon_data%sol_mp(1, j) = carbon_data%sol_mp(1, j) - phosphorus_data%sedorgp(j) * (carbon_data%sol_mp(1, j) / &
          porgg)
      end if
      phosphorus_data%sol_actp(1, j) = phosphorus_data%sol_actp(1, j) - phosphorus_data%sedminpa(j)
      phosphorus_data%sol_stap(1, j) = phosphorus_data%sol_stap(1, j) - phosphorus_data%sedminps(j)

      ! Not sure how can this happen but I reapeated
      ! The check for sol_mp(1,j) - Armen March 2009
      if (phosphorus_data%sol_orgp(1, j) < 0.) then
        phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + phosphorus_data%sol_orgp(1, j)
        phosphorus_data%sol_orgp(1, j) = 0.
      end if

      if (phosphorus_data%sol_fop(1, j) < 0.) then
        phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + phosphorus_data%sol_fop(1, j)
        phosphorus_data%sol_fop(1, j) = 0.
      end if

      if (carbon_data%sol_mp(1, j) < 0.) then
        phosphorus_data%sedorgp(j) = phosphorus_data%sedorgp(j) + carbon_data%sol_mp(1, j)
        carbon_data%sol_mp(1, j) = 0.
      end if

      if (phosphorus_data%sol_actp(1, j) < 0.) then
        phosphorus_data%sedminpa(j) = phosphorus_data%sedminpa(j) + phosphorus_data%sol_actp(1, j)
        phosphorus_data%sol_actp(1, j) = 0.
      end if

      if (phosphorus_data%sol_stap(1, j) < 0.) then
        phosphorus_data%sedminps(j) = phosphorus_data%sedminps(j) + phosphorus_data%sol_stap(1, j)
        phosphorus_data%sol_stap(1, j) = 0.
      end if
    end if

    return
  end subroutine psed
end module swat_psed_kernel
